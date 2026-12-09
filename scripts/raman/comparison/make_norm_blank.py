#!/usr/bin/env python3
"""Stand-in for the 'Norm_' export of the dish blank, which was not delivered.

Her config selects the blank export processed like the maps (cosmic-ray
removal, Shape background at size 140, unit total intensity). We only have the
raw counts (19 Oct csv). This applies our open stand-ins for those WITec steps
(../raman_common.py: spectral-only cosmic-ray filter, rolling-circle
approximation of Shape at 140 channels, unit total intensity) and writes
inputs/spectra_norm_blank/ = the 94 spectra (symlinks) + Norm_<blank>.txt.
"""
import hashlib
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import raman_common as rc  # noqa: E402

BLANK = 'bckgr-petri_dish-hbss-bottom--Spectrum--007'


def main():
    src = HERE / 'inputs' / 'spectra'
    dst = HERE / 'inputs' / 'spectra_norm_blank'
    dst.mkdir(parents=True, exist_ok=True)
    for f in dst.iterdir():
        f.unlink()
    raw = None
    for f in sorted(src.glob('*.txt')):
        if BLANK in f.name:
            raw = f
            continue
        os.symlink(os.path.relpath(f, dst), dst / f.name)
    d = np.loadtxt(raw)
    x, y = d[:, 0], d[:, 1:2]
    y, n_crr = rc.cosmic_ray_removal(y)
    y = rc.shape_background(y)
    y = rc.normalise_total(y)[:, 0].astype(float)
    name = 'Norm_' + BLANK
    out = dst / ('%s-%s.txt' % (hashlib.sha256(name.encode()).hexdigest()[:8], name))
    out.write_text(''.join('%r\t%r\n' % (float(a), float(b)) for a, b in zip(x, y)))
    print('cosmic-ray values replaced:', n_crr, '| min', y.min(), 'sum', y.sum(), '->', out.name)


if __name__ == '__main__':
    main()
