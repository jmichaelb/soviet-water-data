"""Consistency check of the data subset (run by CI on every push):  python code/check_subset.py

  - every data set of review_assessments.csv is in datasets.csv and has exactly n rows in measurements.csv;
  - every meas_id in corrections.csv, copies.csv, discrepancies.csv and row_flags.csv is in measurements.csv;
  - every adjustment named in misprints.csv exists as a correction on the named rows;
  - every doc_id is in documents.csv; MANIFEST.json checksums match;
  - review_assessments.py reproduces paper/review_totals.tex (the totals printed in the paper).
"""
import hashlib, json, os, subprocess, sys, tempfile
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); D = os.path.join(ROOT, 'data')
rd = lambda f: pd.read_csv(os.path.join(D, f), low_memory=False, keep_default_na=False)
err = []
R, Ds, M = rd('review_assessments.csv'), rd('datasets.csv'), rd('measurements.csv')
mids = set(M.meas_id); cnt = M.dataset_id.value_counts()
for _, r in R.iterrows():
    if r.dataset_id not in set(Ds.dataset_id): err.append(f'{r.dataset_id}: not in datasets.csv')
    if int(cnt.get(r.dataset_id, 0)) != int(r.n): err.append(f'{r.dataset_id}: n {r.n} != {int(cnt.get(r.dataset_id, 0))} rows')
corr = rd('corrections.csv'); terms = set()
for _, a in corr.iterrows():
    for m in [x.strip() for x in str(a.meas_ids).split(';') if x.strip()]:
        if m not in mids: err.append(f'corrections.csv: {m} not in measurements.csv')
        terms.add((a.kind, m))
for f in ('copies.csv', 'discrepancies.csv', 'row_flags.csv'):
    bad = set(rd(f).meas_id) - mids
    if bad: err.append(f'{f}: {len(bad)} meas_id not in measurements.csv, e.g. {sorted(bad)[:3]}')
for _, e in rd('misprints.csv').iterrows():
    adj = str(e.adjustment).strip()
    if not adj or adj.startswith('none'): continue
    for part in adj.split(';'):
        w = part.split()
        if len(w) >= 2 and w[0] in {'vscale', 'vshift', 'tshift', 'setP', 'setT', 'setV', 'setRho'}:
            for m in w[1:]:
                if (w[0], m.strip(',')) not in terms: err.append(f'misprints.csv {e.PaperID} {e.table} {e.row}: no correction {w[0]} {m}')
for _, n in rd('nuisances.csv').iterrows():
    for d in n.dataset_ids.split(';'):
        if d not in set(R.dataset_id): err.append(f'nuisances.csv {n.nuisance_id}: {d} is not a data set of the review')
docs = set(rd('documents.csv').doc_id)
for f in ('measurements.csv', 'copies.csv', 'discrepancies.csv', 'doc_files.csv'):
    bad = {x for x in rd(f).doc_id if x} - docs
    if bad: err.append(f'{f}: doc_id not in documents.csv: {sorted(bad)[:3]}')
man = json.load(open(os.path.join(ROOT, 'MANIFEST.json')))
for x in man['files']:
    p = os.path.join(ROOT, x['path'])
    if not os.path.exists(p): err.append(f'MANIFEST: missing {x["path"]}')
    elif hashlib.sha256(open(p, 'rb').read()).hexdigest() != x['sha256']: err.append(f'MANIFEST: checksum differs for {x["path"]} (regenerate the export; do not edit by hand)')
with tempfile.TemporaryDirectory() as t:
    r = subprocess.run([sys.executable, os.path.join(HERE, 'review_assessments.py'), D, t], capture_output=True, text=True)
    if r.returncode: err.append('review_assessments.py failed: ' + r.stdout + r.stderr)
    else:
        body = lambda p: [l for l in open(p, encoding='utf-8') if not l.startswith('%')]
        if body(os.path.join(t, 'review_totals.tex')) != body(os.path.join(ROOT, 'paper', 'review_totals.tex')):
            err.append('review totals differ from paper/review_totals.tex')
print('\n'.join(err) if err else f'OK: {len(R)} data sets, {len(M)} measurements, {len(corr)} corrections')
sys.exit(1 if err else 0)
