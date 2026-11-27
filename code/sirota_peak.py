"""Soviet review, 'Near-critical isobars' paragraph: position of the c_p maxima of Sirota & Mal'tsev 1962a on the
supercritical isobars against IAPWS-95, with the step means compared as enthalpy steps over the printed T_step_K.

  python sirota_peak.py [db_dir] [out_dir]

For each isobar above p_c (rows above 30 % of the isobar's maximum): peak temperature and the density there (data and IAPWS-95),
the rms of ln(C-bar_p / C-bar_p,IAPWS) before and after the temperature shift d added to the data's T that minimizes it, the slope
dT_peak/dP of the IAPWS-95 c_p ridge, and the pressure change that moves the IAPWS-95 peak by the same amount (-d / (dT_peak/dP))."""
import sys, os, numpy as np, pandas as pd
from scipy.optimize import brentq, minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__))
DB = sys.argv[1] if len(sys.argv) > 1 else os.path.normpath(os.path.join(HERE, '..', 'data'))
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.normpath(os.path.join(HERE, '..', 'outputs'))
sys.path[:0] = [HERE]
import soviet_data as h, iapws95 as I
os.makedirs(OUT, exist_ok=True)
db = h.load(DB); adj, st = h.load_corrections(DB), {}
M = db['measurements']; M = M[M.dataset_id == 'SirotaMaltsev1962a:cp']
M = h.apply_adjustments(M, adj, st)
def rho(P, T):
    f = lambda r: float(I.props(r, T)['P']) - P
    if T > I.Tc or P > I.pc: return brentq(f, 1, 1200, xtol=1e-10)
    Ts = brentq(lambda t: float(I.psat(t)) - P, 500, I.Tc)
    return brentq(f, float(I.rhosat_liq(T)) * 0.999, 1200) if T < Ts else brentq(f, 0.01, float(I.rhosat_vap(T)) * 1.001)
H = lambda P, T: float(I.props(rho(P, T), T)['H'])
cbar = lambda P, T, dt: (H(P, T + dt / 2) - H(P, T - dt / 2)) / dt
def tpk(PP): return minimize_scalar(lambda t: -float(I.props(rho(PP, t), t)['cp']), bounds=(I.Tc - 1, I.Tc + 40), method='bounded', options={'xatol': 1e-4}).x
rows = []
for P, g in M.groupby('P_MPa'):
    if P < I.pc: continue
    g = g.sort_values('T_K'); g = g[g['value'] > 0.3 * g['value'].max()]
    T = g.T_K.values; dt = g.T_step_K.values; y = g['value'].values
    cost = lambda d: np.sqrt(np.mean([np.log(yy / cbar(P, t + d, s))**2 for t, s, yy in zip(T, dt, y)]))
    r0 = cost(0); res = minimize_scalar(cost, bounds=(-1.5, 1.5), method='bounded', options={'xatol': 2e-3}); d = res.x
    t1 = tpk(P); t2 = tpk(P + 0.05); dTdP = (t2 - t1) / 0.05; ipk = int(np.argmax(y))
    rows.append(dict(P_MPa=round(P, 4), P_kgf=round(P / 0.0980665, 2), n=len(g), T_peak_data=round(T[ipk], 3), T_peak_IAPWS=round(t1, 3),
                     rho_data_peak=round(rho(P, T[ipk]), 1), rho_IAPWS_peak=round(rho(P, t1), 1), rms_log_unshifted=round(r0, 3),
                     T_shift_added_to_data_K=round(d, 3), rms_log_shifted=round(res.fun, 3), dTpeak_dP_K_per_MPa=round(dTdP, 2),
                     equivalent_P_change_MPa=round(-d / dTdP, 4), equivalent_P_change_pct=round(-d / dTdP / P * 100, 3)))
R = pd.DataFrame(rows); R.to_csv(f'{OUT}/sirota_peak.csv', index=False)
pd.set_option('display.width', 250); print(R.to_string(index=False))
