"""
Wavenumber calibration.

Two stages:

1. The substrate blank is calibrated against published polystyrene line
   positions. This fixes the absolute wavenumber scale and gives the blank
   used later for substrate removal.

2. Every organoid spectrum is aligned by fitting the two resonance-enhanced
   cytochrome c bands and applying the linear scale and offset that map them
   onto their absolute positions. Phenylalanine cannot be used for this:
   polystyrene lines at 1001.4 and 1031.8 cm-1 sit on top of it, so its
   apparent position moves with the substrate burden.

The calibration is tested on a band held out of the fit.
"""
import glob
import os
import numpy as np

import config as cfg
import core


def load_spectrum(path):
    """Read a two-column spectrum file. Returns (wavenumber, intensity)."""
    d = np.loadtxt(path)
    return d[:, 0], d[:, 1]


def find_one(pattern, prefer_norm=False):
    """Resolve a glob to a single file inside RAW_DIR."""
    files = sorted(glob.glob(cfg.RAW_DIR + pattern))
    if not files:
        raise FileNotFoundError(f'no file in RAW_DIR matching {pattern!r}')
    norm = [f for f in files if 'Norm_' in f]
    plain = [f for f in files if 'Norm_' not in f]
    chosen = (norm or files) if prefer_norm else (plain or files)
    return chosen[0]


def check_already_processed(y, name, verbose=True):
    """Guard against being handed raw detector counts.

    See the note in config.py: this pipeline expects spectra that have been
    through the instrument's cosmic-ray removal and rolling-circle background
    subtraction. Raw exports sit on a detector offset of several hundred
    counts and would silently produce different results.

    The discriminator is the MINIMUM, not the median. A background-subtracted
    spectrum sits on a floor of zero with small negative excursions from the
    subtraction; a raw one has a floor of several hundred counts and is
    strictly positive. Overall scale is not diagnostic, because the
    instrument's normalisation step is sometimes missing from an export and
    the pipeline normalises to unit area anyway - such a spectrum is noted
    but accepted, since the later normalisation makes it equivalent.
    """
    if y.min() > cfg.MAX_ACCEPTABLE_OFFSET:
        raise ValueError(
            f'{name}: intensity floor {y.min():.1f} looks like raw detector '
            'counts. This pipeline expects spectra already processed in WITec '
            '(cosmic-ray removal, Shape background subtraction at size 140). '
            'Export the processed spectra, or raise MAX_ACCEPTABLE_OFFSET if '
            'you are certain.')
    total = y.sum()
    if verbose and not (0.5 < total < 2.0):
        print(f'    note: {name} has a channel sum of {total:.3g} rather than '
              f'~1, so it was exported without the instrument normalisation; '
              f'accepted, since this pipeline normalises to unit area')


# ----------------------------------------- stage 1: calibrate the blank ----
def calibrate_blank(verbose=True):
    """Fit the polystyrene lines in the blank and regress onto literature.

    Returns (scale, offset, rms, blank_on_grid) where the blank has been
    baselined and normalised to unit area, ready for substrate subtraction.
    """
    path = find_one(cfg.BLANK_GLOB, prefer_norm=True)
    x, y = load_spectrum(path)
    check_already_processed(y, os.path.basename(path))

    observed = []
    for guess, lo, hi in cfg.PS_FIT_WINDOWS:
        r = core.fit_peak(x, y, guess, 14, lo, hi)
        if r is None:
            raise RuntimeError(f'polystyrene line near {guess} did not fit')
        observed.append(r['centre'])

    scale, offset = np.polyfit(observed, cfg.PS_LITERATURE, 1)
    predicted = scale * np.array(observed) + offset
    rms = float(np.sqrt(np.mean((predicted - np.array(cfg.PS_LITERATURE)) ** 2)))

    if verbose:
        print(f'blank: {os.path.basename(path)[cfg.FILENAME_PREFIX_LEN:]}')
        print(f'{"literature":>12}{"observed":>11}{"calibrated":>12}{"error":>9}')
        for lit, obs, pred in zip(cfg.PS_LITERATURE, observed, predicted):
            print(f'{lit:12.1f}{obs:11.2f}{pred:12.2f}{pred - lit:+9.2f}')
        print(f'  calibration rms {rms:.2f} cm-1 '
              f'({"accepted" if rms <= cfg.PS_CALIBRATION_MAX_RMS else "REJECTED"})')
    if rms > cfg.PS_CALIBRATION_MAX_RMS:
        raise RuntimeError(f'blank calibration rms {rms:.2f} cm-1 exceeds the '
                           f'limit of {cfg.PS_CALIBRATION_MAX_RMS}')

    blank = core.polynomial_baseline(np.interp(cfg.GRID, scale * x + offset, y))
    blank = blank / np.trapezoid(blank, cfg.GRID)
    return scale, offset, rms, blank


# ----------------------------------- stage 2: align a single spectrum ----
def align(x, y):
    """Map a spectrum onto the absolute scale using the cytochrome anchors.

    Returns (x_aligned, info) or (None, info) if either anchor fails. `info`
    records both anchor fits so failures can be reported rather than silently
    dropped.
    """
    lo_cfg, hi_cfg = cfg.CYT_ANCHOR_LOW, cfg.CYT_ANCHOR_HIGH
    a = core.fit_peak(x, y, lo_cfg['guess'], lo_cfg['tol'],
                      lo_cfg['lo'], lo_cfg['hi'], warn_if_thin=False)
    b = core.fit_peak(x, y, hi_cfg['guess'], hi_cfg['tol'],
                      hi_cfg['lo'], hi_cfg['hi'], warn_if_thin=False)
    info = dict(anchor_low=a, anchor_high=b, ok=False, reason='')

    if a is None or b is None:
        info['reason'] = 'anchor fit did not converge'
        return None, info
    if a['sn'] < cfg.ANCHOR_MIN_SN or b['sn'] < cfg.ANCHOR_MIN_SN:
        info['reason'] = (f'weak calibration anchor '
                          f'(S/N {a["sn"]:.1f} at {lo_cfg["target"]:.0f}, '
                          f'{b["sn"]:.1f} at {hi_cfg["target"]:.0f}; '
                          f'minimum {cfg.ANCHOR_MIN_SN})')
        return None, info

    scale = (hi_cfg['target'] - lo_cfg['target']) / (b['centre'] - a['centre'])
    offset = lo_cfg['target'] - scale * a['centre']
    info.update(ok=True, scale=scale, offset=offset)
    return scale * x + offset, info


# ------------------------------------------- validation on a held-out band ----
def validate(spectra, verbose=True):
    """Fit the held-out band in every aligned spectrum and report its spread.

    Agreement among replicates only measures precision. This band took no part
    in the calibration, so its position tests accuracy.
    """
    v = cfg.VALIDATION_BAND
    positions = []
    for y in spectra:
        r = core.fit_peak(cfg.GRID, y, v['guess'], v['tol'], v['lo'],
                          v['hi'], warn_if_thin=False)
        if r is not None and r['sn'] >= cfg.ANCHOR_MIN_SN:
            positions.append(r['centre'])
    positions = np.array(positions)
    if positions.size == 0:
        return dict(n=0)
    q1, q3 = np.percentile(positions, [25, 75])
    out = dict(n=int(positions.size), median=float(np.median(positions)),
               iqr=float(q3 - q1), expected=v['expected'],
               error=float(np.median(positions) - v['expected']))
    if verbose:
        print(f'held-out validation band ({v["name"]}):')
        print(f'  expected {v["expected"]:.1f} cm-1, '
              f'fitted {out["median"]:.2f} cm-1 '
              f'(error {out["error"]:+.2f}), IQR {out["iqr"]:.2f}, '
              f'n = {out["n"]}')
    return out
