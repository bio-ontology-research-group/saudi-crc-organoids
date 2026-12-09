#!/usr/bin/env python3
"""Step 9: open approximation of WITec True Component Analysis (TCA).

TCA is proprietary and its settings were not provided, so it cannot be
reproduced. As a transparent stand-in we factorise the organoid-cluster pixels
(k = 2, CH rule) of one map per line x condition by non-negative matrix
factorisation (3 components, Lee-Seung multiplicative updates, deterministic
SVD-based initialisation, 500 iterations) over 600-1800 and 2800-3050 cm-1, label
components by marker bands (nuclear: 782/1090/1337/1575; cytochrome:
748/1128/1314/1586; lipid: 1440/1655-1660 C=C/1745/2850), area-normalise the
component spectra, and classify each pair of abundance maps by Spearman rho
(negative < -0.1, zero |rho| <= 0.1, positive > 0.1). Only map-level summaries
are written (no per-pixel output).

Map choice (Methods: "single x-y maps of organoids representing each line ...
one map per condition"; which maps is unstated): the map of that group with the
most organoid-cluster pixels.
"""
import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import raman_common as rc  # noqa: E402
import extract_clusters as ec  # noqa: E402

MARKERS = {'nuclear': [(778, 788), (1085, 1095), (1333, 1342), (1572, 1580)],
           'cytochrome': [(744, 752), (1124, 1132), (1310, 1318), (1582, 1590)],
           'lipid': [(1436, 1446), (1654, 1664), (1740, 1750), (2846, 2856)]}


def nmf(X, k=3, iters=500):
    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    W = np.abs(U[:, :k] * np.sqrt(S[:k])) + 1e-6
    H = np.abs(np.sqrt(S[:k])[:, None] * Vt[:k]) + 1e-6
    for _ in range(iters):
        H *= (W.T @ X) / (W.T @ W @ H + 1e-12)
        W *= (X @ H.T) / (W @ H @ H.T + 1e-12)
    return W, H


def label(wn, H):
    sc = np.zeros((H.shape[0], 3))
    names = list(MARKERS)
    for i, h in enumerate(H):
        h = h / h.sum()
        for j, n in enumerate(names):
            sc[i, j] = sum(h[(wn >= a) & (wn <= b)].mean() for a, b in MARKERS[n])
    # assignment maximising total relative score (3! permutations)
    from itertools import permutations
    rel = sc / sc.mean(axis=0, keepdims=True)
    best = max(permutations(range(3)), key=lambda p: sum(rel[i, p[i]] for i in range(3)))
    return {i: names[best[i]] for i in range(3)}, rel.tolist()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--raw-dir', required=True)
    ap.add_argument('--maps', required=True, help='JSON {group: txt_name}')
    ap.add_argument('--pixel-dir', required=True)
    ap.add_argument('--small-dir', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):
        raise SystemExit('Run inside a Slurm allocation.')
    sel = json.loads(Path(a.maps).read_text())
    res = {}
    for group, txt in sel.items():
        mid = ec.map_id(txt)
        meta = json.loads((Path(a.small_dir) / (mid + '.json')).read_text())
        wn, raw, _ = rc.read_map_txt(Path(a.raw_dir) / txt)
        grid = tuple(meta['grid']) if meta.get('grid') else None
        clean, _ = rc.cosmic_ray_removal(raw, grid)
        X = rc.normalise_total(rc.shape_background(clean)).T
        lab = np.load(Path(a.pixel_dir) / (mid + '_labels.npz'))['k2']
        from analysis import organoid_cluster
        c = organoid_cluster(meta, 2)
        org = (lab == c)
        keep = ((wn >= 600) & (wn <= 1800)) | ((wn >= 2800) & (wn <= 3050))
        Y = np.clip(np.nan_to_num(X[org][:, keep]), 0, None).astype(float)
        W, H = nmf(Y, 3)
        names, rel = label(wn[keep], H)
        A = {names[i]: W[:, i] for i in range(3)}
        pairs = {}
        for p, q in (('nuclear', 'cytochrome'), ('nuclear', 'lipid'), ('cytochrome', 'lipid')):
            rho = float(spearmanr(A[p], A[q]).statistic)
            pairs['%s vs %s' % (p, q)] = {'rho': round(rho, 3),
                                          'class': 'negative' if rho < -0.1 else ('zero' if abs(rho) <= 0.1 else 'positive')}
        ratio = float(np.median(A['nuclear']) / np.median(A['cytochrome'])) if np.median(A['cytochrome']) > 0 else None
        res[group] = {'map': txt, 'organoid_pixels': int(org.sum()), 'component_labels': names,
                      'marker_scores_rel': rel, 'pairs': pairs, 'nuclear_to_cytochrome_median_abundance': ratio}
        print(group, json.dumps(pairs), flush=True)
    Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
