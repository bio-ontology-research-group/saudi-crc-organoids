#!/usr/bin/env python3
"""Step 2: per-map organoid-cluster extraction from raw WITec table exports.

For one map ("...Spec.Data N.txt", 1024 channels x N pixels, raw counts):
cosmic-ray removal -> Shape-style background (140 points) -> unit total
intensity -> K-means (Manhattan distance) for k = 2..5 over the full detector
range -> per-cluster mean spectra (processed and raw), pixel counts and band
features. Per-pixel labels are written only to --pixel-dir (kept on IBEX).

Run on a Slurm compute node (see ibex/extract_clusters.sbatch); refuses to run
outside an allocation unless --allow-local is given (for synthetic tests).
"""
import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import raman_common as rc  # noqa: E402

KS = (2, 3, 4, 5)
INFO_RE = re.compile(r'(-*spec\.data \d+_info|-*in\w*?ion)\.txt$', re.I)
DATA_RE = re.compile(r'-*spec\.data (\d+)\.txt$', re.I)


def norm_prefix(name):
    name = INFO_RE.sub('', name) if INFO_RE.search(name) else DATA_RE.sub('', name)
    return re.sub(r'[-\s]+$', '', name).lower()


def list_maps(raw_dir):
    files = sorted(os.listdir(raw_dir))
    data = [f for f in files if DATA_RE.search(f)]
    infos = {}
    for f in files:
        if INFO_RE.search(f) and not DATA_RE.search(f):
            infos.setdefault(norm_prefix(f), []).append(f)
    out = []
    for f in data:
        cand = infos.get(norm_prefix(f), [])
        out.append({'txt': f, 'info': cand[0] if len(cand) == 1 else None,
                    'info_candidates': cand})
    return out


def map_id(txt_name):
    return re.sub(r'[^A-Za-z0-9]+', '_', txt_name[:-4]).strip('_')


def features(wn, spec):
    return {
        'CH_2850_2950': rc.band_sum(wn, spec, 2850, 2950),
        'OH_3150_3550': rc.band_sum(wn, spec, 3150, 3550),
        'CH2_1440_1460': rc.local_peak(wn, spec, 1435, 1465, 1380, 1500),
        'Phe_995_1010': rc.local_peak(wn, spec, 997, 1009, 985, 1020),
        'cyt_748': rc.local_peak(wn, spec, 742, 754, 725, 770),
        'PS_1001_proxy_620': rc.local_peak(wn, spec, 615, 626, 600, 640),
    }


def process(txt, info, grid_hint, small_dir, pixel_dir):
    t0 = time.time()
    wn, raw, first = rc.read_map_txt(txt)
    n = raw.shape[1]
    meta = {'txt': Path(txt).name, 'map_id': map_id(Path(txt).name), 'n_channels': int(raw.shape[0]),
            'n_pixels': int(n), 'first_wavenumber_field': first,
            'wn_first': float(wn[0]), 'wn_last': float(wn[-1]),
            'wn_vector_sha256': __import__('hashlib').sha256(wn.tobytes()).hexdigest()}
    grid = None
    if info:
        im = rc.parse_info(info)
        meta['info'] = im
        try:
            g = (int(im['points_per_line']), int(im['lines_per_image']))
            if g[0] * g[1] == n:
                grid = g
            meta['grid_matches_pixels'] = g[0] * g[1] == n
        except (TypeError, ValueError):
            pass
    if grid is None and grid_hint and grid_hint[0] * grid_hint[1] == n:
        grid = tuple(grid_hint)
        meta['grid_source'] = 'wip'
    meta['grid'] = list(grid) if grid else None
    clean, nflag = rc.cosmic_ray_removal(raw, grid)
    meta['crr_flagged_values'] = nflag
    meta['raw_saturation_like_max'] = float(raw.max())
    sub = rc.shape_background(clean)
    norm = rc.normalise_total(sub)
    bad = ~np.isfinite(norm).all(axis=0)
    meta['n_invalid_pixels'] = int(bad.sum())
    X = np.nan_to_num(norm.T)  # pixels x channels
    out = {'wn': wn, 'map_mean_raw': clean.mean(axis=1), 'map_mean_norm': X.mean(axis=0)}
    labels_all = {}
    for k in KS:
        lab, C, inertia = rc.kmeans_l1(X, k)
        lab[bad] = -1
        means = np.stack([X[lab == j].mean(axis=0) if np.any(lab == j) else np.full(X.shape[1], np.nan)
                          for j in range(k)])
        rawm = np.stack([clean[:, lab == j].mean(axis=1) if np.any(lab == j) else np.full(X.shape[1], np.nan)
                         for j in range(k)])
        counts = np.array([int((lab == j).sum()) for j in range(k)])
        out['k%d_means' % k] = means
        out['k%d_rawmeans' % k] = rawm
        out['k%d_counts' % k] = counts
        meta['k%d' % k] = {'inertia_subsample': inertia, 'counts': counts.tolist(),
                           'features': [features(wn, m) for m in means]}
        labels_all['k%d' % k] = lab
    meta['seconds'] = round(time.time() - t0, 1)
    mid = meta['map_id']
    np.savez_compressed(Path(small_dir) / (mid + '.npz'), **out)
    (Path(small_dir) / (mid + '.json')).write_text(json.dumps(meta, indent=1))
    if pixel_dir:
        np.savez_compressed(Path(pixel_dir) / (mid + '_labels.npz'),
                            grid=np.array(grid if grid else (0, 0)), **labels_all)
    return meta


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--raw-dir', required=True)
    ap.add_argument('--index', type=int, help='0-based index into the sorted map list (Slurm array)')
    ap.add_argument('--list', action='store_true', help='print the map/info pairing as JSON and exit')
    ap.add_argument('--wip-inventory', help='wip_inventory.json for grids of maps without info file')
    ap.add_argument('--small-dir')
    ap.add_argument('--pixel-dir')
    ap.add_argument('--allow-local', action='store_true')
    a = ap.parse_args()
    maps = list_maps(a.raw_dir)
    if a.list:
        print(json.dumps(maps, indent=1))
        return
    if not os.environ.get('SLURM_JOB_ID') and not a.allow_local:
        raise SystemExit('Refusing to process maps outside a Slurm allocation.')
    m = maps[a.index]
    hint = None
    if a.wip_inventory:
        stem = m['txt'][:-4]
        for f in json.loads(Path(a.wip_inventory).read_text()):
            for o in f.get('objects', []):
                if o.get('class') == 'TDGraph' and o.get('caption') == stem:
                    hint = (o['SizeX'], o['SizeY'])
    Path(a.small_dir).mkdir(parents=True, exist_ok=True)
    if a.pixel_dir:
        Path(a.pixel_dir).mkdir(parents=True, exist_ok=True)
    meta = process(Path(a.raw_dir) / m['txt'], Path(a.raw_dir) / m['info'] if m['info'] else None,
                   hint, a.small_dir, a.pixel_dir)
    print(json.dumps({k: meta[k] for k in ('map_id', 'n_pixels', 'grid', 'crr_flagged_values', 'seconds')}))


if __name__ == '__main__':
    main()
