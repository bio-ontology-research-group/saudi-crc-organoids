"""Agreement of run H_N (her pipeline, her 94 spectra) with our re-analyses O_given and O_surr.

Per line, over the 49 band measures: Spearman rho of Cliff's delta; measures with the same sign
of delta; measures reportable (q < 0.10 and detected > 50%) in H_N, in the re-analysis, in both,
and in both with the same direction. Writes agreement_HN.csv.

Usage: python3 -I agreement_HN.py
"""
import csv
import os
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
LINES = ['CRC10', 'CRC13', 'CRC14', 'CRC15']


def load(path, det_col):
    out = {}
    for r in csv.DictReader(open(path)):
        out[(r['line'], int(r['band_nominal']))] = dict(
            d=float(r['cliffs_delta']), q=float(r['q_BH']), det=float(r[det_col]))
    return out


def rep(v):
    return v['q'] < 0.10 and v['det'] > 50


hn = load(os.path.join(HERE, 'run_normdelivered/out/voigt_band_table.csv'), 'percent_detected_SN_gt3')
runs = {'O_given': load(os.path.join(HERE, 'ours_93_given/band_stats.csv'), 'percent_detected'),
        'O_surr': load(os.path.join(HERE, 'ours_93_surrogate/band_stats.csv'), 'percent_detected')}
rows = []
for name, o in runs.items():
    for L in LINES:
        keys = sorted(k for k in hn if k[0] == L)
        a = [hn[k]['d'] for k in keys]
        b = [o[k]['d'] for k in keys]
        sa = {k for k in keys if rep(hn[k])}
        sb = {k for k in keys if rep(o[k])}
        both = sa & sb
        rows.append(dict(a='H_N', b=name, line=L, n_measures=len(keys),
                         spearman_delta=f'{spearmanr(a, b)[0]:.2f}',
                         same_sign=sum(1 for x, y in zip(a, b) if x * y > 0),
                         rep_HN=len(sa), rep_b=len(sb), rep_both=len(both),
                         rep_both_same_direction=sum(1 for k in both if hn[k]['d'] * o[k]['d'] > 0),
                         rep_HN_same_direction_in_b=sum(1 for k in sa if hn[k]['d'] * o[k]['d'] > 0)))
with open(os.path.join(HERE, 'agreement_HN.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)
