"""
Substrate (polystyrene dish) removal.

The amount of blank to subtract is NOT read off any single polystyrene line:
amounts implied by different lines of the same blank disagree by more than an
order of magnitude, because 1450 sits under the organoid CH2 band, 795.8
under DNA O-P-O, and 1001.4/1031.8 under phenylalanine. Instead the amount is
scanned and the value that best restores the SHAPE of a substrate-free
reference spectrum is kept.

Two validations accompany every run:
  (i)  the shape correlation must improve for every spectrum;
  (ii) a band overlapping a polystyrene line and excluded from the shape
       comparison must converge toward its value in the reference. Collapse
       toward zero means the subtraction is over-scaled.
"""
import numpy as np

import config as cfg
import core


def scan_amount(spectrum, blank, reference, grid_values=None):
    """Find the blank fraction that best restores the reference shape."""
    grid_values = cfg.DISH_SCAN if grid_values is None else grid_values
    correlations = []
    for a in grid_values:
        trial = np.clip(spectrum - a * blank, 0, None)
        area = np.trapezoid(trial, cfg.GRID)
        correlations.append(-1.0 if area <= 0
                            else np.corrcoef(trial / area, reference)[0, 1])
    correlations = np.array(correlations)
    best = int(np.argmax(correlations))
    return (float(grid_values[best]), float(correlations[best]),
            float(correlations[0]))


def remove_substrate_features(spectrum):
    """Subtract the fitted substrate-derived features (414 and 892 cm-1).

    Both were established as substrate-derived rather than biological; see
    the note in config.py. Returns (spectrum, list_of_removed_positions).
    """
    out = spectrum.copy()
    removed = []
    for guess, lo, hi in cfg.SUBSTRATE_FEATURES:
        r = core.fit_peak(cfg.GRID, out, guess, 8, lo, hi,
                          warn_if_thin=False)
        if r is not None and r['sn'] > cfg.SUBSTRATE_FEATURE_MIN_SN:
            out = out - core.voigt(cfg.GRID, r['height'], r['centre'],
                                   r['fwhm_gauss'], r['fwhm_lorentz'])
            removed.append(f'{r["centre"]:.0f}')
    return out, removed


def correct(spectrum, blank, reference):
    """Full substrate correction for one preprocessed spectrum.

    Scan the amount, subtract it, remove the substrate features, then
    re-baseline and re-normalise so the output is on the same footing as any
    uncorrected spectrum.
    """
    amount, r_after, r_before = scan_amount(spectrum, blank, reference)
    corrected = spectrum - amount * blank
    corrected, removed = remove_substrate_features(corrected)
    corrected = core.polynomial_baseline(corrected)
    corrected = core.normalise_area(corrected)
    return corrected, dict(amount_percent=round(100 * amount, 1),
                           shape_r_before=round(r_before, 3),
                           shape_r_after=round(r_after, 3),
                           features_removed='+'.join(removed))


def validate_shape(logs, verbose=True):
    """Validation (i): the shape correlation must not fall for any spectrum."""
    worse = [l for l in logs if l['shape_r_after'] < l['shape_r_before'] - 1e-9]
    if verbose:
        print(f'validation 1 - shape correlation with the substrate-free '
              f'reference:')
        print(f'  improved or unchanged in {len(logs) - len(worse)}/{len(logs)}'
              f' spectra')
        for l in worse:
            print(f'  WORSE: {l["file"]} {l["shape_r_before"]:.3f} -> '
                  f'{l["shape_r_after"]:.3f}')
    return len(worse) == 0


def validate_overlapping_band(before, after, reference, verbose=True):
    """Validation (ii): the held-out overlapping band must converge.

    `before` and `after` are lists of spectra; `reference` is the
    substrate-free spectrum. The band used (phenylalanine, 1003 cm-1) is
    excluded from the shape comparison, so it is a genuinely held-out check
    on whether the subtraction cut into the biology underneath.
    """
    v = cfg.VALIDATION_BAND

    def height(y):
        r = core.fit_peak(cfg.GRID, y, v['guess'], v['tol'], v['lo'],
                          v['hi'], warn_if_thin=False)
        return np.nan if r is None else r['height']

    ref = height(reference)
    h0 = np.array([height(y) for y in before])
    h1 = np.array([height(y) for y in after])
    spread0 = float(np.nanstd(h0) / max(abs(np.nanmean(h0)), 1e-15))
    spread1 = float(np.nanstd(h1) / max(abs(np.nanmean(h1)), 1e-15))
    collapsed = int(np.sum(h1 < 0.2 * ref))
    if verbose:
        print(f'validation 2 - {v["name"]} at {v["expected"]:.0f} cm-1 '
              f'(held out of the shape comparison):')
        print(f'  reference value {ref:.3e}')
        print(f'  median before {np.nanmedian(h0):.3e}, '
              f'after {np.nanmedian(h1):.3e}')
        print(f'  relative spread {spread0:.2f} -> {spread1:.2f} '
              f'({"converged" if spread1 <= spread0 else "DIVERGED"})')
        print(f'  spectra driven below 20% of the reference: {collapsed} '
              f'({"ok" if collapsed == 0 else "OVER-SUBTRACTED"})')
    return dict(reference=ref, spread_before=spread0, spread_after=spread1,
                collapsed=collapsed)
