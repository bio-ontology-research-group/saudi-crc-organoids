#!/usr/bin/env python3
"""Map by map: our organoid-cluster mean (k = 2 Manhattan K-means on the IBEX
txt export, ../extract_clusters.py) against her WITec cluster average (xlsx
sheet 1), for the 93 of her 94 maps that have a txt export.

Both spectra are on the same instrument axis (checked), so they are compared
channel by channel over 350-1850 cm-1 (Pearson r on the native spectra), and
after the identical preprocessing of ../raman_common.preprocess (no alignment,
so only the extraction differs). Also reported: the best-matching cluster
over k = 2..5, and the ratio of total intensities.
Usage: clusters_vs_ours.py <local-derived/derived>   (gitignored local cache)
Writes clusters_vs_ours.csv.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import raman_common as rc  # noqa: E402
from analysis import organoid_cluster  # noqa: E402


def main(derived):
    derived = Path(derived)
    match = {r['her_name']: r for r in csv.DictReader(open(HERE / 'her94_to_map_id.csv'))}
    rows = []
    for f in sorted((HERE / 'inputs' / 'spectra').glob('*.txt')):
        name = f.name[9:-4]
        if name not in match or not match[name]['map_id']:
            continue
        m = match[name]
        d = np.loadtxt(f)
        hx, hy = d[:, 0], d[:, 1]
        meta = json.loads((derived / (m['map_id'] + '.json')).read_text())
        z = np.load(derived / (m['map_id'] + '.npz'))
        wn = z['wn']
        axis_diff = float(np.max(np.abs(wn - hx)))
        w = (wn >= 350) & (wn <= 1850)
        c2 = organoid_cluster(meta, 2)
        ours = z['k2_means'][c2].astype(float)
        best = (-2, None)
        for k in (2, 3, 4, 5):
            for j, s in enumerate(z['k%d_means' % k]):
                if not np.all(np.isfinite(s)):
                    continue
                r = float(np.corrcoef(s[w], hy[w])[0, 1])
                if r > best[0]:
                    best = (r, 'k%d c%d' % (k, j))
        pa, pb = rc.preprocess(wn, ours), rc.preprocess(hx, hy)
        rows.append({'her_name': name, 'map_id': m['map_id'], 'line': m['line'], 'condition': m['condition'],
                     'session_txt': m['session_txt'], 'axis_max_abs_diff': '%.2g' % axis_diff,
                     'r_native_k2': '%.4f' % np.corrcoef(ours[w], hy[w])[0, 1],
                     'r_preprocessed_k2': '%.4f' % np.corrcoef(pa, pb)[0, 1],
                     'best_r_native': '%.4f' % best[0], 'best_cluster': best[1],
                     'total_ours_over_hers': '%.3g' % (ours.sum() / hy.sum())})
    with open(HERE / 'clusters_vs_ours.csv', 'w', newline='') as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    r = np.array([float(x['r_native_k2']) for x in rows])
    rp = np.array([float(x['r_preprocessed_k2']) for x in rows])
    old = np.array([x['session_txt'] == 'S01' for x in rows])
    out = {'n': len(rows), 'axis_identical': sum(float(x['axis_max_abs_diff']) == 0 for x in rows),
           'r_native_k2_median_min': [float(np.median(r)), float(r.min())],
           'r_preprocessed_k2_median_min': [float(np.median(rp)), float(rp.min())],
           'WS2674_r_preprocessed_median_min_n': [float(np.median(rp[~old])), float(rp[~old].min()), int((~old).sum())],
           'CCD2_S01_r_preprocessed_median_min_n': [float(np.median(rp[old])), float(rp[old].min()), int(old.sum())],
           'n_r_preprocessed_below_0.98': int((rp < 0.98).sum()),
           'below_0.98': [(x['her_name'], x['r_preprocessed_k2'], x['best_cluster'], x['best_r_native']) for x in rows if float(x['r_preprocessed_k2']) < 0.98]}
    (HERE / 'clusters_vs_ours.json').write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main(sys.argv[1])
