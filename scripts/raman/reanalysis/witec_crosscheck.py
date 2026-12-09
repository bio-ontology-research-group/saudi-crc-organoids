#!/usr/bin/env python3
"""Step 2 validation: compare our organoid-cluster mean spectra with the WITec
Project organoid/cluster averages stored in the .wip files ("Full org-<map>",
"Cluster N <map>", "Cluster N-<map>", "<map>" single TDGraphs), where present.

Both are compared after the Methods preprocessing (2 cm-1 grid 350-1850,
Savitzky-Golay 7/3, iterative polynomial baseline, unit area), on their own
native axes (no cytochrome alignment), by Pearson r. For each map we report r
for our chosen cluster (k = 2, CH rule) and the best r over all clusters for
k = 2..5, to see which k/cluster best reproduces the WITec average.
Output: witec_crosscheck.csv (map-level; tracked).
"""
import argparse
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import raman_common as rc  # noqa: E402
from analysis import organoid_cluster  # noqa: E402

PAT = re.compile(r'^(?:Full org-=?|Cluster \d+ ?-?)?(.*?--?Scan LA--\d+)$')


def norm_key(s):
    return re.sub(r'[^a-z0-9]+', '', s.lower())


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--derived', required=True)
    ap.add_argument('--wip-extract', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    ours = {}
    for j in Path(a.derived).glob('*.json'):
        m = json.loads(j.read_text())
        stem = re.sub(r'-*Spec\.Data \d+\.txt$', '', m['txt'])
        ours[norm_key(stem)] = (m, np.load(j.with_suffix('.npz')))
    rows = []
    for jj in sorted(Path(a.wip_extract).glob('*.npz.json')):
        meta = json.loads(jj.read_text())
        z = np.load(str(jj)[:-5])
        for o in meta:
            cap = o.get('caption') or ''
            if not o.get('key') or 'Demixed' in cap or '(' in cap:
                continue
            mm = PAT.match(cap)
            if not mm:
                continue
            key = norm_key(mm.group(1))
            if key not in ours or o['key'] + '_axis' not in z.files:
                continue
            m, d = ours[key]
            wspec = z[o['key']][0]
            wax = z[o['key'] + '_axis']
            if wspec.size != d['wn'].size:
                continue
            ref = rc.preprocess(wax, wspec)
            best = (-2, None, None)
            for k in (2, 3, 4, 5):
                for c, s in enumerate(d['k%d_means' % k]):
                    if not np.all(np.isfinite(s)):
                        continue
                    r = float(np.corrcoef(rc.preprocess(d['wn'], s), ref)[0, 1])
                    if r > best[0]:
                        best = (r, k, c)
            c2 = organoid_cluster(m, 2)
            r2 = float(np.corrcoef(rc.preprocess(d['wn'], d['k2_means'][c2]), ref)[0, 1])
            rows.append({'map_id': m['map_id'], 'wip_file': jj.name[:-9], 'wip_caption': cap,
                         'wip_axis_first': '%.6f' % wax[0], 'txt_axis_first': '%.6f' % d['wn'][0],
                         'r_ours_k2_CHrule': round(r2, 4), 'best_r': round(best[0], 4),
                         'best_k': best[1], 'best_cluster_is_CHrule_choice': best[2] == organoid_cluster(m, best[1]),
                         'k2_organoid_pixels': m['k2']['counts'][c2], 'map_pixels': m['n_pixels']})
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    r = np.array([x['r_ours_k2_CHrule'] for x in rows])
    print('matched WITec averages:', len(rows), 'maps:', len({x['map_id'] for x in rows}),
          'r (k=2, CH rule) median %.4f min %.4f' % (np.median(r), r.min()))


if __name__ == '__main__':
    main()
