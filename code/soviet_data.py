"""soviet_data: load the Soviet-review data subset and apply its layer-2 corrections.

    import soviet_data as sd
    db = sd.load()                                   # dict of tables from data/*.csv
    M = sd.apply_adjustments(db['measurements'], sd.load_corrections(), {})   # layer 1 (as printed) -> layer 2 (corrected)

Layer 1 (measurements.csv) holds the values as printed, converted to SI by exact unit definitions, with temperatures on ITS-90.
Layer 2 (corrections.csv) holds documented corrections: authors' errata and re-reductions, re-reductions by the present work
(e.g. the VTI flowmeter water heat capacity), and misprints established from the source. apply_adjustments is copied unchanged
from the h2o_db code. nuisance_prior / nuisance_group in corrections.csv are the recommended priors for terms whose size is uncertain.
"""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.normpath(os.path.join(HERE, '..', 'data'))


def load(db_dir=DATA):
    db = {f[:-4]: pd.read_csv(os.path.join(db_dir, f), low_memory=False) for f in sorted(os.listdir(db_dir)) if f.endswith('.csv')}
    db['alias'] = {}
    return db


def load_corrections(db_dir=DATA):
    return pd.read_csv(os.path.join(db_dir, 'corrections.csv'))


T_VALUED = ('Tm_iceI', 'TH', 'Tc')


def apply_adjustments(M, adj, settings):
    """published values -> values the fit sees: the policy's explicit terms, then the per-kelvin T-scale factor (if switched on)."""
    M = M.copy(); M['adjustment'] = ''; M['adj_refs'] = ''
    for _, a in adj.iterrows():
        k = M.dataset_id == a.dataset_id
        pi_ = a.get('P_isobars')                    # a single isobar is read as a float, not a string
        if pi_ is not None and pd.notna(pi_) and str(pi_).strip():
            iso = np.array([float(x) for x in str(pi_).split(';')])
            k &= (np.abs(M.P_MPa.values[:, None] - iso[None, :]) < 0.01).any(axis=1)
        if isinstance(a.get('meas_ids'), str) and a.meas_ids.strip():          # row-level correction
            k &= M.meas_id.isin([x.strip() for x in a.meas_ids.split(';')])
        if str(a.get('basis', '') or '').strip() == 'offset':
            # a systematic offset an earlier evaluation (or the authors' erratum) stated for a set is
            # recorded, not applied -- the data stay as published and the fit carries the offset as the centre of a nuisance prior
            # (policy/fit_nuisances.csv prior_mean).  The note is written 'kind=value' so the published-frame parsers skip it.
            M.loc[k, 'adjustment'] = M.loc[k, 'adjustment'] + f'offset {a.kind}={float(a.value):+g} (prior centre, not applied); '
            continue
        if a.kind == 'vscale':
            M.loc[k, 'value'] = M.loc[k, 'value'] * (1.0 + float(a.value))
        elif a.kind == 'vshift':                                                # value + v (same unit as value)
            M.loc[k, 'value'] = M.loc[k, 'value'] + float(a.value)
        elif a.kind == 'tshift':
            M.loc[k, 'T_K'] = M.loc[k, 'T_K'] + float(a.value)
            kv = k & M.property.isin(T_VALUED)                                  # the value is the temperature itself
            M.loc[kv, 'value'] = pd.to_numeric(M.loc[kv, 'value'], errors='coerce') + float(a.value)
        elif a.kind == 'setP':                                                  # a printed pressure judged wrong (layer 2)
            M.loc[k, 'P_MPa'] = float(a.value)
        elif a.kind == 'setT':                                                  # a printed temperature judged wrong (layer 2)
            M.loc[k, 'T_K'] = float(a.value)
            kv = k & M.property.isin(T_VALUED)
            M.loc[kv, 'value'] = float(a.value)
        elif a.kind == 'setV':                                                  # a printed value judged wrong (layer 2)
            M.loc[k, 'value'] = float(a.value)
        elif a.kind == 'setRho':                                                # density of a state point (published reanalysis)
            M.loc[k, 'rho_kgm3'] = float(a.value)
        else:
            raise ValueError(f'unknown adjustment kind {a.kind}')
        M.loc[k, 'adjustment'] = M.loc[k, 'adjustment'] + f'{a.kind} {a.value:+g}; '
        if str(a.get('origin_ref', '') or '').strip():          # the source reference of every applied term
            M.loc[k, 'adj_refs'] = M.loc[k, 'adj_refs'] + str(a.origin_ref).strip() + '; '
    # the per-kelvin ITS-90 factor on c_p, c_v and other per-kelvin values is not applied by this function
    return M
