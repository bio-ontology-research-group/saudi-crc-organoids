#!/usr/bin/env python3
"""Write OUR k = 2 organoid-cluster means for the 93 matched maps in the input
format of her pipeline, under her spectrum names, plus the raw-count blank:
inputs/spectra_ours/<hash8>-<her name>.txt. Lets her code run on our extraction.
Usage: export_our_spectra.py <local-derived/derived>
"""
import csv
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from analysis import organoid_cluster  # noqa: E402


def main(derived):
    derived = Path(derived)
    dst = HERE / 'inputs' / 'spectra_ours'
    dst.mkdir(parents=True, exist_ok=True)
    for f in dst.iterdir():
        f.unlink()
    n = 0
    for r in csv.DictReader(open(HERE / 'her94_to_map_id.csv')):
        if not r['map_id'] or r['her_include'] != 'yes':
            continue
        meta = json.loads((derived / (r['map_id'] + '.json')).read_text())
        z = np.load(derived / (r['map_id'] + '.npz'))
        y = z['k2_means'][organoid_cluster(meta, 2)].astype(float)
        name = r['her_name']
        (dst / ('%s-%s.txt' % (hashlib.sha256(name.encode()).hexdigest()[:8], name))).write_text(
            ''.join('%r\t%r\n' % (float(a), float(b)) for a, b in zip(z['wn'], y)))
        n += 1
    blank = next((HERE / 'inputs' / 'spectra').glob('*bckgr-petri_dish*'))
    os.symlink(os.path.relpath(blank, dst), dst / blank.name)
    print('our spectra written:', n)


if __name__ == '__main__':
    main(sys.argv[1])
