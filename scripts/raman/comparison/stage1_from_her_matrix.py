#!/usr/bin/env python3
"""Populate an out/ folder for her run_stage2.py from HER stage-1 matrix.

Uses xlsx sheet 2 ('processed_matrix', 94 x 751) and sheet 3 (metadata) as
written by prepare_inputs.py, and blank.npy from our run of her stage 1
(the blank is the one input of stage 2 that her xlsx does not carry).
Usage: stage1_from_her_matrix.py <run_rawblank/out> <target/out>
"""
import csv
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def main(src, dst):
    src, dst = Path(src), Path(dst)
    dst.mkdir(parents=True, exist_ok=True)
    z = np.load(HERE / 'inputs' / 'her_processed_matrix.npz')
    assert np.allclose(z['grid'], np.arange(350.0, 1852.0, 2.0))
    names = [str(n) for n in z['names']]
    meta = {r['file']: [r['line'], r['condition'], r['acquisition_group']]
            for r in csv.DictReader(open(HERE / 'inputs' / 'her_metadata.csv'))}
    np.save(dst / 'spectra_matrix.npy', z['matrix'])
    json.dump(names, open(dst / 'spectra_names.json', 'w'))
    json.dump({n: meta[n] for n in names}, open(dst / 'spectra_meta.json', 'w'))
    shutil.copy(src / 'blank.npy', dst / 'blank.npy')
    print('her matrix', z['matrix'].shape, '-> ', dst)


if __name__ == '__main__':
    main(*sys.argv[1:3])
