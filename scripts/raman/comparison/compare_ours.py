#!/usr/bin/env python3
"""Band- and PC-level agreement between her analysis and our independent one,
now on her list of maps.

Analyses compared (labels used in the outputs):
  T2        her 18 Oct manuscript Table 2 / Table 1 (../manola_table*_parsed.csv)
  H_H       her code on her WITec cluster averages (run_rawblank)
  H_O       her code on OUR K-means cluster means of the same 93 maps (run_ourspectra)
  O_given   our code (../analysis.py) on our cluster means of her 93 maps, with her
            PS blank (as processed by her code) and her single dish-free reference
  O_surr    our code on the same 93 maps with our 18 Oct surrogate blank/references
  O_113     our 18 Oct run on all 113 candidate maps (../results/primary_k2)

Writes agreement_bands.csv (per analysis pair and line), claims_94.csv
(headline band claims across analyses) and agreement_summary.json.
"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
LINES = ('CRC10', 'CRC13', 'CRC14', 'CRC15')
SOURCES = {
    'T2': HERE.parent / 'manola_table2_parsed.csv',
    'H_H': HERE / 'run_rawblank/out/voigt_band_table.csv',
    'H_O': HERE / 'run_ourspectra/out/voigt_band_table.csv',
    'O_given': HERE / 'ours_93_given/band_stats.csv',
    'O_surr': HERE / 'ours_93_surrogate/band_stats.csv',
    'O_113': HERE.parent / 'results/primary_k2/band_stats.csv',
}
PCA = {
    'T2': HERE.parent / 'manola_table1_parsed.csv',
    'H_H': HERE / 'run_rawblank/out/Table1_PCA.csv',
    'H_O': HERE / 'run_ourspectra/out/Table1_PCA.csv',
    'O_given': HERE / 'ours_93_given/pca_components.csv',
    'O_surr': HERE / 'ours_93_surrogate/pca_components.csv',
    'O_113': HERE.parent / 'results/primary_k2/pca_components.csv',
}
CLAIMS = [('CRC15', 748), ('CRC15', 1128), ('CRC15', 1003), ('CRC15', 1172), ('CRC15', 1210),
          ('CRC15', 938), ('CRC15', 698), ('CRC15', 1302), ('CRC15', 834), ('CRC15', 878), ('CRC15', 904),
          ('CRC15', 980), ('CRC10', 748), ('CRC10', 1586), ('CRC10', 1314), ('CRC10', 784),
          ('CRC10', 1483), ('CRC10', 1031), ('CRC10', 1726), ('CRC15', 1726), ('CRC13', 1586),
          ('CRC13', 878), ('CRC14', 1003), ('CRC14', 1337)]


def num(x):
    try:
        return float(str(x).replace('+', ''))
    except ValueError:
        return float('nan')


def load(path):
    out = {}
    for r in csv.DictReader(open(path)):
        det = r.get('percent_detected_SN_gt3', r.get('percent_detected'))
        out[(r['line'], int(float(r['band_nominal'])))] = {
            'delta': num(r['cliffs_delta']), 'q': num(r['q_BH']), 'det': num(det),
            'ratio': num(r['ratio_cancer_over_normal']), 'pos': num(r['fitted_position_median'])}
    return out


def sig(v):
    return v['q'] < 0.10 and v['det'] > 50


def pca_sets(path):
    rows = list(csv.DictReader(open(path)))
    qc = 'q_BH_cancer_vs_normal' if 'q_BH_cancer_vs_normal' in rows[0] else 'q_cancer_vs_normal'
    ql = 'q_BH_between_lines' if 'q_BH_between_lines' in rows[0] else 'q_between_lines'
    return {'n_components_95': len(rows),
            'cancer_normal_q<0.05': [r['component'] for r in rows if num(r[qc]) < 0.05],
            'between_lines_q<0.05': [r['component'] for r in rows if num(r[ql]) < 0.05]}


def main():
    data = {k: load(p) for k, p in SOURCES.items()}
    rows = []
    for a, b in (('T2', 'H_H'), ('T2', 'H_O'), ('H_H', 'H_O'), ('T2', 'O_given'), ('H_H', 'O_given'),
                 ('H_O', 'O_given'), ('O_given', 'O_surr'), ('T2', 'O_113')):
        for L in LINES:
            keys = [k for k in data[a] if k[0] == L and k in data[b]]
            da = np.array([data[a][k]['delta'] for k in keys])
            db = np.array([data[b][k]['delta'] for k in keys])
            ok = np.isfinite(da) & np.isfinite(db)
            sa = {k for k in keys if sig(data[a][k])}
            sb = {k for k in keys if sig(data[b][k])}
            both = sa & sb
            rows.append({'a': a, 'b': b, 'line': L, 'n_measures': len(keys),
                         'spearman_delta': round(float(spearmanr(da[ok], db[ok]).statistic), 2),
                         'same_sign': int(np.sum(np.sign(da[ok]) == np.sign(db[ok]))),
                         'sig_a': len(sa), 'sig_b': len(sb), 'sig_both': len(both),
                         'sig_both_same_direction': sum(np.sign(data[a][k]['delta']) == np.sign(data[b][k]['delta']) for k in both),
                         'position_within_2cm': int(sum(abs(data[a][k]['pos'] - data[b][k]['pos']) <= 2 for k in keys))})
    with open(HERE / 'agreement_bands.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    claims = []
    for L, b in CLAIMS:
        row = {'line': L, 'band': b}
        for k in SOURCES:
            v = data[k].get((L, b))
            row[k] = '' if v is None else '%.2f (q %.3f%s)' % (v['ratio'], v['q'], ', sig' if sig(v) else '')
        claims.append(row)
    with open(HERE / 'claims_94.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(claims[0]))
        w.writeheader()
        w.writerows(claims)
    summary = {'n_significant_q<0.10_det>50': {k: {L: sum(1 for kk, v in d.items() if kk[0] == L and sig(v)) for L in LINES}
                                               for k, d in data.items()},
               'pca': {k: pca_sets(p) for k, p in PCA.items()}}
    for k, d in (('O_given', 'ours_93_given'), ('O_surr', 'ours_93_surrogate')):
        s = json.loads((HERE / d / 'summary.json').read_text())
        summary[k] = {x: s.get(x) for x in ('n_maps', 'ncomp95', 'per_line_best_pc', 'amide_I_fractions', 'substrate',
                                             'alignment_check', 'window_median_rms_pct')}
    (HERE / 'agreement_summary.json').write_text(json.dumps(summary, indent=1, default=float))
    for r in rows:
        print(r)
    print(json.dumps(summary['n_significant_q<0.10_det>50']))
    print(json.dumps(summary['pca']))


if __name__ == '__main__':
    main()
