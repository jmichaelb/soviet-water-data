"""Soviet review: the comparisons with IAPWS-95 quoted in the paper, recomputed from h2o_db.

  python review_comparisons.py [db_dir] [out_dir]        (needs numpy, scipy, pandas; IAPWS-95 from code/iapws95.py)

For every data set in review_assessments.csv (layer 2 applied: errata, misprints, re-reductions) each row is compared with IAPWS-95
by the observation model of its method:
  rho      relative density deviation at (P, T) and the pressure deviation P - P(rho, T) (well conditioned near the critical point);
  w, cv    relative deviation at (P, T), or at (rho, T) where the row carries rho (Dagestan isochores);
  cp       flow-calorimeter step means as enthalpy steps over the printed T_step_K, (h(T+dT/2) - h(T-dT/2))/dT; point value otherwise;
  H        h(P, T); deviations in J/kg also given after removing the data set's median offset (each set on its own zero);
  psat     IAPWS-95 auxiliary vapour-pressure equation (W&P eq. 2.5; within 0.025 % of the Maxwell solution);
  w_sat_v  sound speed at the auxiliary saturated-vapour density;  dTdP_S  T alpha / (rho cp);
  two-phase rows, saturation c_p/c_v tables, virial coefficients and shock states are listed as not evaluated.
Writes <out_dir>/review_rows.csv (one line per row), review_series.csv (per data set and series: n, mean, rms, min, max),
review_claims.txt (each figure the paper quotes beside the recomputed value). The near-critical Sirota-Mal'tsev peak analysis is
sirota_peak.py in this folder."""
import sys, os, numpy as np, pandas as pd
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
DB = sys.argv[1] if len(sys.argv) > 1 else os.path.normpath(os.path.join(HERE, '..', 'data'))
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.normpath(os.path.join(HERE, '..', 'outputs'))
sys.path[:0] = [HERE]
import soviet_data as h, iapws95 as I
os.makedirs(OUT, exist_ok=True)
R = pd.read_csv(f'{DB}/review_assessments.csv', keep_default_na=False); R = R[R.review == 'SovietReview2026']
db = h.load(DB); adj, st = h.load_corrections(DB), {}
M = db['measurements']; M = M[M.dataset_id.isin(R.dataset_id)].copy()
M = h.apply_adjustments(M, adj, st)
M['hold_reason'] = ''
Tc, pc = I.Tc, I.pc

def P_of(r, T): return float(I.props(r, T)['P'])
def rho_PT(P, T, phase=''):
    """single-phase density at (P, T); liquid branch for P > p_s or a metastable (superheated) liquid row; vapour otherwise."""
    f = lambda r: P_of(r, T) - P
    if T >= Tc:
        try: return brentq(f, 1e-3, 1400, xtol=1e-11)
        except ValueError: return np.nan
    ps = float(I.psat(T)); rl = float(I.rhosat_liq(T)); rv = float(I.rhosat_vap(T))
    liquid = P >= ps or phase == 'metastable'
    if liquid:
        r = rl * 1.0
        for _ in range(60):                       # Newton from the saturated liquid (works for compressed and superheated liquid)
            o = I.props(r, T); d = (float(o['P']) - P) / float(o['dPdrho']); r -= d
            if abs(d) < 1e-12 * r: break
        return r if abs(P_of(r, T) - P) < 1e-7 * max(P, 1) else np.nan
    try: return brentq(f, 1e-6, rv * 0.999999, xtol=1e-12)
    except ValueError: return np.nan

prop = dict(zip(db['datasets'].dataset_id, db['datasets'].property))
rows = []
for _, x in M.iterrows():
    pr = x.property; T = float(x.T_K); P = float(x.P_MPa) if pd.notna(x.P_MPa) else np.nan
    v = float(x['value']); ph = str(x.phase_state); out = dict(meas_id=x.meas_id, dataset_id=x.dataset_id, series_id=x.series_id, property=pr, T_K=T, P_MPa=P,
                                                             value=v, phase_state=ph, hold_reason=x.hold_reason, model=np.nan, rel=np.nan, dev_abs=np.nan, dP_MPa=np.nan, note='')
    try:
        if ph in ('two-phase',) or pr in ('cp_sat_l', 'cp_sat_v', 'cv_sat', 'B2', 'C3', 'hugoniot') or (pr == 'rho' and ph == 'two-phase'):
            out['note'] = 'not evaluated (' + (ph if ph == 'two-phase' else pr) + ')'
        elif pr == 'rho':
            r = rho_PT(P, T, ph); out['model'] = r; out['rel'] = v / r - 1; out['dP_MPa'] = P - P_of(v, T)
        elif pr == 'psat':
            m = float(I.psat(min(T, Tc))); out['model'] = m; out['rel'] = v / m - 1; out['note'] = 'auxiliary p_s'
        elif pr in ('w', 'cv', 'cp') and pd.notna(x.rho_kgm3) and np.isnan(P) and T < Tc and float(I.rhosat_vap(T)) < float(x.rho_kgm3) < float(I.rhosat_liq(T)):
            out['note'] = 'not evaluated ((rho, T) inside the coexistence dome)'
        elif pr in ('w', 'cv', 'cp') and pd.notna(x.rho_kgm3) and np.isnan(P):
            o = I.props(float(x.rho_kgm3), T); m = float(o[pr]); out['model'] = m; out['rel'] = v / m - 1; out['note'] = 'at (rho, T)'
        elif pr == 'cp' and pd.notna(x.T_step_K) and float(x.T_step_K) > 0:
            dT = float(x.T_step_K); h2 = float(I.props(rho_PT(P, T + dT / 2, ph), T + dT / 2)['H']); h1 = float(I.props(rho_PT(P, T - dT / 2, ph), T - dT / 2)['H'])
            m = (h2 - h1) / dT; out['model'] = m; out['rel'] = v / m - 1; out['note'] = 'enthalpy step over T_step_K'
        elif pr in ('w', 'cv', 'cp'):
            o = I.props(rho_PT(P, T, ph), T); m = float(o[pr]); out['model'] = m; out['rel'] = v / m - 1
        elif pr == 'H':
            m = float(I.props(rho_PT(P, T, ph), T)['H']); out['model'] = m; out['dev_abs'] = v - m; out['rel'] = (v - m) / m
        elif pr == 'w_sat_v':
            o = I.props(float(I.rhosat_vap(T)), T); m = float(o['w']); out['model'] = m; out['rel'] = v / m - 1; out['note'] = 'auxiliary rho\'\''
        elif pr == 'dTdP_S':
            o = I.props(rho_PT(P, T, ph), T); m = T * float(o['alpha']) / (float(o['rho']) * float(o['cp'])) * 1e6; out['model'] = m; out['rel'] = v / m - 1
        else:
            out['note'] = f'not evaluated ({pr})'
    except Exception as e:
        out['note'] = f'failed: {e}'
    rows.append(out)
Q = pd.DataFrame(rows)
k = Q.property == 'H'
Q.loc[k, 'dev_abs_offset_removed'] = Q[k].dev_abs - Q[k].groupby('dataset_id').dev_abs.transform('median')
Q.to_csv(f'{OUT}/review_rows.csv', index=False)
def summ(g):
    r = g.rel.dropna() * 100
    return pd.Series(dict(n=len(g), n_eval=len(r), mean_pct=r.mean(), rms_pct=np.sqrt((r**2).mean()) if len(r) else np.nan, min_pct=r.min(), max_pct=r.max(),
                          rms_dP_kPa=np.sqrt(((g.dP_MPa.dropna() * 1e3)**2).mean()) if g.dP_MPa.notna().any() else np.nan))
S = pd.concat([Q.groupby('dataset_id').apply(summ).assign(series_id='(all)'), Q.groupby(['dataset_id', 'series_id']).apply(summ).reset_index(level=1)])
S.reset_index().to_csv(f'{OUT}/review_series.csv', index=False)

# ---- the figures the paper quotes ----
C = []
def q(ds, sel=None): g = Q[Q.dataset_id == ds]; return g if sel is None else g[sel(g)]
def rms(x): x = np.asarray(x, float); x = x[~np.isnan(x)]; return np.sqrt(np.mean(x**2)) if len(x) else np.nan
for ds in ['Sheindlin1954:cp', 'RasskazovSheindlin1957:cp', 'VukalovichSheindlinRasskazov1958:cp']:
    g = q(ds); smooth = g.model < 1.25 * 4186.8
    C.append((f'{ds}: rms deviation away from the c_p maxima (model c_p < 1.25 kcal/(kg K))', '1.6, 1.9, 1.8 % rms away from the maxima; 2.9-3.5 % over all points', f'{100*rms(g[smooth].rel):.2f} % (n {int(smooth.sum())}); all rows {100*rms(g.rel):.2f} %'))
g = q('SheindlinSychevKhilalGorbunova1963:H', lambda g: g.meas_id != 'SheindlinSychevKhilalGorbunova1963:H#00012')
C.append(('Sheindlin et al. 1963 enthalpies vs IAPWS-95 (run 12 excluded)', '1.1 kcal/kg rms (0.3 %)', f'{rms(g.dev_abs)/4186.8:.2f} kcal/kg rms, {100*rms(g.rel):.2f} %; offset removed {rms(g.dev_abs_offset_removed)/4186.8:.2f} kcal/kg'))
g = q('VukalovichZubarevAleksandrovKalinin1959:rho')
C.append(('Vukalovich, Zubarev, Aleksandrov & Kalinin 1959 densities', '0.046 % rms', f'{100*rms(g.rel):.3f} % rms (n {g.rel.notna().sum()})'))
Q['rel_v'] = 1 / (1 + Q.rel) - 1                         # specific-volume deviation (the papers print v)
flag = set(db.get('row_flags', pd.DataFrame(columns=['meas_id'])).meas_id) if 'row_flags' in db else set()
try: flag = set(pd.read_csv(f'{DB}/row_flags.csv').meas_id)
except Exception: pass
for ds, txt in [('KirillinUlybin1959a:rho', 'v -0.4 to +0.1 % (both 1959 sets; flagged cells excluded)'), ('KirillinUlybin1959c:rho', 'v -0.4 to +0.1 %; 388 C at 248-286 kgf/cm2 -0.9 to -3.6 %')]:
    g = q(ds); g = g[~g.meas_id.isin(flag)]; steep = (g.T_K < 670) & (g.P_MPa.between(24.3, 28.2))
    C.append((f'{ds} specific-volume deviations (flagged cells and the 388 C steep region separate)', txt,
              f'{100*g[~steep].rel_v.min():+.2f} to {100*g[~steep].rel_v.max():+.2f} % (n {int((~steep).sum())})' + (f'; steep region {100*g[steep].rel_v.max():+.2f} to {100*g[steep].rel_v.min():+.2f} % (n {int(steep.sum())})' if steep.any() else '')))
g = q('KirillinRumyantsev1953:rho'); iso388 = (g.T_K - 661.18).abs() < 0.3; crit = g.T_K.between(640, 680) & g.value.between(150, 600) & ~iso388
pc_ = lambda x, a=10, b=90: f'{100*np.nanpercentile(x, a):+.1f} to {100*np.nanpercentile(x, b):+.1f} %'
hi388 = g[iso388 & (g.P_MPa > 25)].rel_v
C.append(('Kirillin & Rumyantsev 1953 volumes: away from the critical region, critical region (640-680 K, 150-600 kg/m3, 388 C excluded), 388 C isotherm above 25 MPa',
          'v -0.5 to +0.6 % away (10th-90th); critical region median +0.7 %, 90th percentile +1.8 %; 388 C above 25 MPa +0.8 to +2.7 %',
          f'away {pc_(g[~crit & ~iso388].rel_v)}; critical region median {100*g[crit].rel_v.median():+.1f} %, 90th {100*np.nanpercentile(g[crit].rel_v, 90):+.1f} %; 388 C above 25 MPa {100*hi388.min():+.1f} to {100*hi388.max():+.1f} %'))
g = q('Sirota1970:cp'); im = g.groupby(g.P_MPa.round(1)).rel.mean() * 100
C.append(('Sirota et al. 1970: isobar means', '+0.12 to +0.32 % above IAPWS-95 (isobar means)', f'isobar means {im.min():+.2f} to {im.max():+.2f} % (19.6 MPa {im.iloc[0]:+.2f}, 98 MPa {im.iloc[-1]:+.2f}); rows {100*g.rel.min():+.2f} to {100*g.rel.max():+.2f} %'))
g = q('Amirkhanov1969:cv', lambda g: (g.value > 0) & (g.note == 'at (rho, T)'))
if len(g):
    rr_ = M.set_index('meas_id').loc[g.meas_id].rho_kgm3.values.astype(float)
    Pm = np.array([P_of(float(rr), float(t)) for rr, t in zip(rr_, g.T_K)])
    liq = (rr_ > 1e3 / 1.6395) & (rr_ < 1e3 / 1.1270)
    r_ = np.corrcoef(Pm[liq], g.rel.values[liq])[0, 1] if liq.sum() > 3 else np.nan
    band = lambda lo, hi: g.rel.values[liq & (Pm >= lo) & (Pm < hi)] * 100
    b1, b2, b3 = band(0, 10), band(30, 60), band(75, 95)
    st_ = lambda b: f'median {np.median(b):+.1f} % ({np.percentile(b, 10):+.1f} to {np.percentile(b, 90):+.1f} %, lowest {b.min():+.1f} %, n {len(b)})' if len(b) else 'none'
    C.append(('Amirkhanov et al. 1969 liquid isochores (v = 1.1275-1.639 cm3/g): deviation vs pressure', 'r = -0.86 (155); median +0.8 % below 10 MPa; -2.5 % (-3.8 to -0.8) at 30-60 MPa; -5.6 % (-6.4 to -3.5, lowest -7.8) at 75-95 MPa',
              f'r = {r_:.2f} (n {int(liq.sum())}); <10 MPa {st_(b1)}; 30-60 MPa {st_(b2)}; 75-95 MPa {st_(b3)}'))
r_c = 1 / 3.165e-3
C.append(('Rivkin group p_c (225.63 kgf/cm2) vs IAPWS-95 at v_c = 3.165 cm3/g and 374.15 C (IPTS-48 = 647.333 K)', '22.1269 vs 22.1267 MPa', f'{P_of(r_c, 647.333):.4f} vs {225.63*0.0980665:.4f} MPa'))
g = Q[Q.meas_id.isin([f'Rivkin1964:rho#{i:05d}' for i in (14, 16, 18, 19, 20)])]
C.append(('Rivkin et al. 1964 Table 1 readings above T_c as single-phase states', '0.5-0.7 kPa at 302-332 kg/m3; 5 kPa at 274 kg/m3', ', '.join(f'{x.meas_id.split("#")[1]} {x.T_K - Tc:+.3f} K {1e3*x.dP_MPa:+.2f} kPa' for _, x in g.iterrows())))
Q.to_csv(f'{OUT}/review_rows.csv', index=False)
with open(f'{OUT}/review_claims.txt', 'w') as f:
    for a, b, c in C: f.write(f'{a}\n  paper: {b}\n  recomputed: {c}\n')
print(open(f'{OUT}/review_claims.txt').read())
print('rows', len(Q), 'evaluated', int(Q.rel.notna().sum()), 'not evaluated', int(Q.rel.isna().sum()))
