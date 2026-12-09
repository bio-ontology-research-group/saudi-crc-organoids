"""
Per-spectrum preprocessing.

Applied identically to every spectrum, with no exceptions:

  1. align to the cytochrome frame                     (calibrate.align)
  2. interpolate onto the uniform 2 cm-1 grid
  3. Savitzky-Golay smoothing, window 7, order 3
  4. iterative polynomial baseline, degree 5, 30 iterations, clipped >= 0
  5. normalise to unit integrated area

Step 4 is a second baseline pass: the instrument's rolling-circle subtraction
has already removed the fluorescence, so this removes residual curvature only.
Vector normalisation is deliberately not used.
"""
import csv
import numpy as np
from scipy.signal import savgol_filter

import config as cfg
import core
import calibrate


def preprocess(x, y):
    """Run the five steps. Returns (spectrum_on_grid, info)."""
    x_aligned, info = calibrate.align(x, y)
    if x_aligned is None:
        return None, info
    interpolated = np.interp(cfg.GRID, x_aligned, y)
    smoothed = savgol_filter(interpolated, cfg.SG_WINDOW, cfg.SG_ORDER)
    baselined = core.polynomial_baseline(smoothed)
    normalised = core.normalise_area(baselined)
    if normalised is None:
        info.update(ok=False, reason='non-positive area after baseline')
        return None, info
    return normalised, info


def read_manifest(path=None):
    """Load the explicit list of spectra and their inclusion decisions.

    The manifest is a data file, not logic, because several inclusion calls
    were judgements that no rule reproduces. Anything excluded carries a
    reason in the `note` column.
    """
    path = cfg.MANIFEST if path is None else path
    rows = list(csv.DictReader(open(path)))
    included = []
    for r in rows:
        if r['include'].strip().lower() != 'yes':
            continue
        if r['file'] == cfg.SPECTRUM_024 and not cfg.INCLUDE_024:
            continue
        included.append(r)
    return rows, included


def acquisition_group(x):
    """Fingerprint identifying spectra acquired without moving the grating.

    Spectra sharing a bit-identical wavenumber vector were recorded in one
    sitting. This is a lower bound on session identity, not proof of it, and
    should be treated as such wherever it is used.
    """
    return f'{x[0]:.6f}_{x[-1]:.6f}_{len(x)}'
