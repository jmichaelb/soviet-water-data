"""
iapws95.py -- vectorized IAPWS-95 (Wagner & Pruss 2002, R6-95(2018)) in numpy.

Everything is expressed in the dimensionless Helmholtz language of the paper:
    phi(delta, tau) = phi0 + phir,   delta = rho/rhoc,  tau = Tc/T
and all derivatives are with respect to (delta, tau).

Units on output (package canonical set, see UNITS.md): P in MPa, T in K,
rho in kg/m^3, energies J/kg, entropies and heat capacities J/(kg K),
sound speed m/s.

The author's MATLAB IAPWS95.m was used as the
coefficient source, cross-checked against the paper's Table 6.6 and CoolProp.
"""
import numpy as np

# ---------------------------------------------------------------- constants
Tc = 647.096          # K
rhoc = 322.0          # kg/m^3
pc = 22.064           # MPa
R = 0.46151805e3      # J/(kg K)  (specific gas constant used by IAPWS-95)
MW = 18.015268        # g/mol

# ---------------------------------------------------------------- ideal part
# R6-95(2018) values of n1, n2 (reference-state consistent); differences to
# the 2002 paper are ~1e-9 and only shift F and S by a constant.
n0 = np.array([-8.3204464837497, 6.6832105275932, 3.00632, 0.012436,
               0.97315, 1.27950, 0.96956, 0.24873])
g0 = np.array([1.28728967, 3.53734222, 7.74073708, 9.24437796, 27.5075105])

# ---------------------------------------------------------------- residual
_n = np.array([
    0.12533547935523e-1, 0.78957634722828e1, -0.87803203303561e1,
    0.31802509345418, -0.26145533859358, -0.78199751687981e-2,
    0.88089493102134e-2, -0.66856572307965, 0.20433810950965,
    -0.66212605039687e-4, -0.19232721156002, -0.25709043003438,
    0.16074868486251, -0.40092828925807e-1, 0.39343422603254e-6,
    -0.75941377088144e-5, 0.56250979351888e-3, -0.15608652257135e-4,
    0.11537996422951e-8, 0.36582165144204e-6, -0.13251180074668e-11,
    -0.62639586912454e-9, -0.10793600908932, 0.17611491008752e-1,
    0.22132295167546, -0.40247669763528, 0.58083399985759,
    0.49969146990806e-2, -0.31358700712549e-1, -0.74315929710341,
    0.47807329915480, 0.20527940895948e-1, -0.13636435110343,
    0.14180634400617e-1, 0.83326504880713e-2, -0.29052336009585e-1,
    0.38615085574206e-1, -0.20393486513704e-1, -0.16554050063734e-2,
    0.19955571979541e-2, 0.15870308324157e-3, -0.16388568342530e-4,
    0.43613615723811e-1, 0.34994005463765e-1, -0.76788197844621e-1,
    0.22446277332006e-1, -0.62689710414685e-4, -0.55711118565645e-9,
    -0.19905718354408, 0.31777497330738, -0.11841182425981])
_c = np.zeros(51); _c[7:22] = 1; _c[22:42] = 2; _c[42:46] = 3; _c[46] = 4; _c[47:51] = 6
_g = np.zeros(51); _g[7:] = 1.0        # exponential factor present only for terms 8..51
_d = np.array([1, 1, 1, 2, 2, 3, 4, 1, 1, 1, 2, 2, 3, 4, 4, 5, 7, 9, 10, 11, 13, 15,
               1, 2, 2, 2, 3, 4, 4, 4, 5, 6, 6, 7, 9, 9, 9, 9, 9, 10, 10, 12,
               3, 4, 4, 5, 14, 3, 6, 6, 6], float)
_t = np.array([-0.5, 0.875, 1, 0.5, 0.75, 0.375, 1, 4, 6, 12, 1, 5, 4, 2, 13, 9, 3, 4,
               11, 4, 13, 1, 7, 1, 9, 10, 10, 3, 7, 10, 10, 6, 10, 10, 1, 2, 3, 4, 8,
               6, 9, 8, 16, 22, 23, 23, 10, 50, 44, 46, 50], float)
# Gaussian bell terms 52-54
_ng = np.array([-0.31306260323435e2, 0.31546140237781e2, -0.25213154341695e4])
_dg = np.array([3., 3., 3.]); _tg = np.array([0., 1., 4.])
_ag = np.array([20., 20., 20.]); _bg = np.array([150., 150., 250.])
_gg = np.array([1.21, 1.21, 1.25]); _eg = np.array([1., 1., 1.])
# non-analytic terms 55-56
_nn = np.array([-0.14874640856724, 0.31806110878444])
_an = np.array([3.5, 3.5]); _bn = np.array([0.85, 0.95]); _Bn = np.array([0.2, 0.2])
_Cn = np.array([28., 32.]); _Dn = np.array([700., 800.]); _An = np.array([0.32, 0.32])
_betan = np.array([0.3, 0.3])


def phi0(delta, tau):
    """Ideal-gas part and derivatives. Returns dict with keys
    p, d, dd, t, tt, dt (values and delta/tau derivatives)."""
    delta = np.asarray(delta, float); tau = np.asarray(tau, float)
    tt_ = tau[..., None]
    e = np.exp(-g0 * tt_)
    out = {}
    out['p'] = np.log(delta) + n0[0] + n0[1] * tau + n0[2] * np.log(tau) \
        + np.sum(n0[3:] * np.log1p(-e), axis=-1)
    out['d'] = 1.0 / delta
    out['dd'] = -1.0 / delta**2
    out['t'] = n0[1] + n0[2] / tau + np.sum(n0[3:] * g0 * (1.0 / (1.0 - e) - 1.0), axis=-1)
    out['tt'] = -n0[2] / tau**2 - np.sum(n0[3:] * g0**2 * e / (1.0 - e)**2, axis=-1)
    out['dt'] = np.zeros_like(delta * tau)
    return out


def phir(delta, tau, include_gauss=True, include_nonanalytic=True):
    """Residual part and derivatives to second order.
    include_gauss / include_nonanalytic switch the terms 52-54 / 55-56."""
    delta = np.asarray(delta, float); tau = np.asarray(tau, float)
    delta = np.where(delta == 1.0, 1.0 - 1e-14, delta)   # non-analytic terms are singular at delta=1
    d_ = delta[..., None]; t_ = tau[..., None]

    # ---- polynomial + exponential terms 1..51
    gdc = _g * d_**_c                           # gamma * delta^c  (zero for terms 1..7)
    ex = np.exp(-gdc)
    base = _n * d_**_d * t_**_t * ex            # (..., 51)
    A = _d - _c * gdc
    p = np.sum(base, -1)
    pd = np.sum(base * A / d_, -1)
    pdd = np.sum(base * (A * (A - 1.0) - _c**2 * gdc) / d_**2, -1)
    pt = np.sum(base * _t / t_, -1)
    ptt = np.sum(base * _t * (_t - 1.0) / t_**2, -1)
    pdt = np.sum(base * A * _t / (d_ * t_), -1)

    # ---- Gaussian bell terms 52..54
    if include_gauss:
        E = np.exp(-_ag * (d_ - _eg)**2 - _bg * (t_ - _gg)**2)
        bg = _ng * d_**_dg * t_**_tg * E
        Dd = _dg / d_ - 2.0 * _ag * (d_ - _eg)
        Dt = _tg / t_ - 2.0 * _bg * (t_ - _gg)
        p += np.sum(bg, -1)
        pd += np.sum(bg * Dd, -1)
        pdd += np.sum(_ng * t_**_tg * E * (-2 * _ag * d_**_dg + 4 * _ag**2 * d_**_dg * (d_ - _eg)**2
                                            - 4 * _dg * _ag * d_**(_dg - 1) * (d_ - _eg)
                                            + _dg * (_dg - 1) * d_**(_dg - 2)), -1)
        pt += np.sum(bg * Dt, -1)
        ptt += np.sum(bg * (Dt**2 - _tg / t_**2 - 2 * _bg), -1)
        pdt += np.sum(bg * Dd * Dt, -1)

    # ---- non-analytic terms 55..56
    if include_nonanalytic:
        dm1 = d_ - 1.0
        dm2 = dm1**2
        theta = (1.0 - t_) + _An * dm2**(0.5 / _betan)
        Delta = theta**2 + _Bn * dm2**_an
        psi = np.exp(-_Cn * dm2 - _Dn * (t_ - 1.0)**2)
        psid = -2 * _Cn * dm1 * psi
        psidd = (2 * _Cn * dm2 - 1.0) * 2 * _Cn * psi
        psit = -2 * _Dn * (t_ - 1.0) * psi
        psitt = (2 * _Dn * (t_ - 1.0)**2 - 1.0) * 2 * _Dn * psi
        psidt = 4 * _Cn * _Dn * dm1 * (t_ - 1.0) * psi
        Deltad = dm1 * (_An * theta * 2.0 / _betan * dm2**(0.5 / _betan - 1.0)
                        + 2 * _Bn * _an * dm2**(_an - 1.0))
        Deltadd = Deltad / dm1 + dm2 * (4 * _Bn * _an * (_an - 1) * dm2**(_an - 2)
                                        + 2 * _An**2 / _betan**2 * (dm2**(0.5 / _betan - 1))**2
                                        + _An * theta * 4.0 / _betan * (0.5 / _betan - 1) * dm2**(0.5 / _betan - 2))
        Db = Delta**_bn
        Dbd = _bn * Delta**(_bn - 1) * Deltad
        Dbdd = _bn * (Delta**(_bn - 1) * Deltadd + (_bn - 1) * Delta**(_bn - 2) * Deltad**2)
        Dbt = -2 * theta * _bn * Delta**(_bn - 1)
        Dbtt = 2 * _bn * Delta**(_bn - 1) + 4 * theta**2 * _bn * (_bn - 1) * Delta**(_bn - 2)
        Dbdt = -_An * _bn * 2.0 / _betan * Delta**(_bn - 1) * dm1 * dm2**(0.5 / _betan - 1) \
            - 2 * theta * _bn * (_bn - 1) * Delta**(_bn - 2) * Deltad
        p += np.sum(_nn * Db * d_ * psi, -1)
        pd += np.sum(_nn * (Db * (psi + d_ * psid) + Dbd * d_ * psi), -1)
        pdd += np.sum(_nn * (Db * (2 * psid + d_ * psidd) + 2 * Dbd * (psi + d_ * psid) + Dbdd * d_ * psi), -1)
        pt += np.sum(_nn * d_ * (Dbt * psi + Db * psit), -1)
        ptt += np.sum(_nn * d_ * (Dbtt * psi + 2 * Dbt * psit + Db * psitt), -1)
        pdt += np.sum(_nn * (Db * (psit + d_ * psidt) + d_ * Dbd * psit + Dbt * (psi + d_ * psid) + Dbdt * d_ * psi), -1)

    return {'p': p, 'd': pd, 'dd': pdd, 't': pt, 'tt': ptt, 'dt': pdt}


def props_from_phi(rho, T, p0, pr, R=None):
    """Thermodynamic properties from the phi dictionaries (Table 6.3 of W&P).
    R: the specific gas constant the phi's are reduced with.  None -> IAPWS-95's (the oracle).  Other models
    reduced with another R pass it here."""
    if R is None:
        R = globals()['R']
    rho = np.asarray(rho, float); T = np.asarray(T, float)
    delta = rho / rhoc; tau = Tc / T
    RT = R * T
    Z = 1.0 + delta * pr['d']
    dPdrho = RT * (1.0 + 2 * delta * pr['d'] + delta**2 * pr['dd'])          # (dP/drho)_T, Pa m^3/kg
    dPdT = rho * R * (1.0 + delta * pr['d'] - delta * tau * pr['dt'])         # (dP/dT)_rho, Pa/K
    cv = -R * tau**2 * (p0['tt'] + pr['tt'])
    num = (1.0 + delta * pr['d'] - delta * tau * pr['dt'])**2
    den = 1.0 + 2 * delta * pr['d'] + delta**2 * pr['dd']
    with np.errstate(divide='ignore', invalid='ignore'):
        cp = cv + R * num / den
        w2 = RT * (den - num / (tau**2 * (p0['tt'] + pr['tt'])))
        w = np.sqrt(np.where(w2 > 0, w2, np.nan))
        alpha = dPdT / (rho * dPdrho)
    out = dict(rho=rho, T=T, delta=delta, tau=tau,
               P=rho * RT * Z / 1e6,                     # MPa
               Z=Z,
               F=RT * (p0['p'] + pr['p']),                # J/kg
               Fr=RT * pr['p'],
               U=RT * tau * (p0['t'] + pr['t']),
               S=R * (tau * (p0['t'] + pr['t']) - p0['p'] - pr['p']),
               H=RT * (1.0 + tau * (p0['t'] + pr['t']) + delta * pr['d']),
               cv=cv, cp=cp, w=w,
               dPdrho=dPdrho / 1e6,                       # MPa m^3/kg
               dPdT=dPdT / 1e6,                           # MPa/K
               Kt=rho * dPdrho / 1e6,                     # MPa
               alpha=alpha)
    out['G'] = out['F'] + out['P'] * 1e6 / rho
    out['Ks'] = out['Kt'] * cp / cv
    return out


def props(rho, T, **kw):
    """All properties at (rho [kg/m^3], T [K]); arrays broadcast."""
    rho = np.asarray(rho, float); T = np.asarray(T, float)
    rho, T = np.broadcast_arrays(rho, T)
    delta = rho / rhoc; tau = Tc / T
    return props_from_phi(rho, T, phi0(delta, tau), phir(delta, tau, **kw))


def rho_of_PT(P, T, rho0=None, tol=1e-12, maxit=60, **kw):
    """Newton solve rho(P,T) for single-phase states. P in MPa. rho0 optional guess.
    Uses the liquid-like guess for T<Tc & P>Psat(T) and the ideal-gas guess otherwise."""
    P = np.asarray(P, float); T = np.asarray(T, float)
    P, T = np.broadcast_arrays(P, T)
    if rho0 is None:
        rho0 = np.where((T < Tc) & (P > psat(np.minimum(T, Tc - 1e-6))), 1000.0, P * 1e6 / (R * T))
        rho0 = np.where(T >= Tc, np.maximum(P * 1e6 / (R * T), np.minimum(1000.0, P * 30.0)), rho0)
    rho = np.array(np.broadcast_to(rho0, P.shape), float, copy=True)
    shape = rho.shape
    rho = rho.ravel(); Pf = P.ravel(); Tf = T.ravel()
    act = np.arange(rho.size)
    # converged states leave the loop (P test as before, or a density step < 1e-13 rho,
    # where round-off stops the P test in the liquid); the old loop ran every state to maxit
    for _ in range(maxit):
        if act.size == 0:
            break
        o = props(rho[act], Tf[act], **kw)
        f = o['P'] - Pf[act]
        step = np.clip(f / o['dPdrho'], -0.5 * rho[act], 0.5 * rho[act])
        rho[act] = rho[act] - step
        done = (np.abs(f) < tol * np.maximum(np.abs(Pf[act]), 1e-3)) | (np.abs(step) < 1e-13 * rho[act])
        act = act[~done]
    return rho.reshape(shape)


# ---------------------------------------------------------------- saturation (aux eqs 2.5-2.7)
_a = np.array([-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502])
_b = np.array([1.99274064, 1.09965342, -0.510839303, -1.75493479, -45.5170352, -6.74694450e5])
_cc = np.array([-2.03150240, -2.68302940, -5.38626492, -17.2991605, -44.7586581, -63.9201063])


def psat(T):
    t = 1.0 - np.asarray(T, float) / Tc
    return pc * np.exp(Tc / T * (_a[0] * t + _a[1] * t**1.5 + _a[2] * t**3 + _a[3] * t**3.5
                                 + _a[4] * t**4 + _a[5] * t**7.5))


def rhosat_liq(T):
    t = 1.0 - np.asarray(T, float) / Tc
    return rhoc * (1 + _b[0] * t**(1 / 3) + _b[1] * t**(2 / 3) + _b[2] * t**(5 / 3)
                   + _b[3] * t**(16 / 3) + _b[4] * t**(43 / 3) + _b[5] * t**(110 / 3))


def rhosat_vap(T):
    t = 1.0 - np.asarray(T, float) / Tc
    return rhoc * np.exp(_cc[0] * t**(2 / 6) + _cc[1] * t**(4 / 6) + _cc[2] * t**(8 / 6)
                         + _cc[3] * t**(18 / 6) + _cc[4] * t**(37 / 6) + _cc[5] * t**(71 / 6))


# ---------------------------------------------------------------- melting curves (IAPWS R14-08(2011))
def p_melt(T):
    """Melting pressure [MPa] of the stable ice at temperature T [K], along the
    Ih / III / V / VI / VII sequence (R14-08). Between 251.165 K and 273.16 K the
    Ih branch is the *low-pressure* melting line and III/V the high-pressure one;
    this function returns the high-pressure ice (III, V, VI, VII) branch for
    T >= 251.165 K, and NaN below 251.165 K (no equilibrium liquid). Above 715 K
    the R14-08 ice VII line is extended with a power law through the Queyroux et
    al. (2020) 45 GPa / 1600 K point -- approximate, used only for masking."""
    T = np.asarray(T, float)
    out = np.full(T.shape, np.nan)
    th = T / 251.165
    m = (T >= 251.165) & (T < 256.164)
    out[m] = 208.566 * (1 - 0.299948 * (1 - th[m]**60))
    th = T / 256.164
    m = (T >= 256.164) & (T < 273.31)
    out[m] = 350.1 * (1 - 1.18721 * (1 - th[m]**8))
    th = T / 273.31
    m = (T >= 273.31) & (T < 355.0)
    out[m] = 632.4 * (1 - 1.07476 * (1 - th[m]**4.6))
    th = T / 355.0
    m = (T >= 355.0) & (T <= 715.0)
    out[m] = 2216.0 * np.exp(0.173683e1 * (1 - 1 / th[m]) - 0.544606e-1 * (1 - th[m]**5)
                             + 0.806106e-7 * (1 - th[m]**22))
    # extension above 715 K: power law P = P715 * (T/715)^n through (1600 K, 45 GPa)
    P715 = 2216.0 * np.exp(0.173683e1 * (1 - 355 / 715) - 0.544606e-1 * (1 - (715 / 355)**5)
                           + 0.806106e-7 * (1 - (715 / 355)**22))
    nexp = np.log(45000.0 / P715) / np.log(1600.0 / 715.0)
    m = T > 715.0
    out[m] = P715 * (T[m] / 715.0)**nexp
    return out


def p_melt_Ih(T):
    """Ice Ih melting pressure [MPa], 251.165 K <= T <= 273.16 K (R14-08)."""
    T = np.asarray(T, float)
    th = T / 273.16
    a = [0.119539337e7, 0.808183159e5, 0.333826860e4]
    b = [0.3e1, 0.2575e2, 0.10375e3]
    return 611.657e-6 * (1 + a[0] * (1 - th**b[0]) + a[1] * (1 - th**b[1]) + a[2] * (1 - th**b[2]))


if __name__ == '__main__':
    # Table 6.6 check values
    for (T, rho) in [(500.0, 838.025), (647.0, 358.0)]:
        d = rho / rhoc; t = Tc / T
        a = phi0(d, t); b = phir(d, t)
        print(f"T={T} rho={rho}")
        for k in ['p', 'd', 'dd', 't', 'tt', 'dt']:
            print(f"  phi0_{k:2s} = {a[k]: .9e}   phir_{k:2s} = {b[k]: .9e}")
    print('melting checks (R14-08): Ih 260K', p_melt_Ih(260.0), ' III 254K', p_melt(254.0),
          ' V 265K', p_melt(265.0), ' VI 320K', p_melt(320.0), ' VII 550K', p_melt(550.0))
