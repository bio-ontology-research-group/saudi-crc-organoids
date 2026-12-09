"""
Voigt band fitting.

Each window is fitted as a sum of Voigt components plus a straight baseline,
all free simultaneously. The rules, and the reasons for them:

  * Window edges sit at local minima of the cohort mean spectrum. An edge on
    a band flank forces the baseline to tilt and biases every height in the
    window.

  * Only literature-assigned components are included. No component is added
    at a maximum found in the data alone.

  * Flanking components from neighbouring bands are included even when they
    are not of interest. The Amide I envelope must be fitted alongside the
    ester carbonyl, or the baseline absorbs it and the ester becomes
    unmeasurable.

  * Heights are measured from the FITTED LOCAL BASELINE, not from zero.
    Amide I components are reported as areas, since secondary-structure
    fractions are compared by area.

  * A detection rate is recorded: the fraction of spectra in which the
    amplitude exceeds three times the residual standard deviation of that
    window. A band detected in under half the spectra is not reportable
    whatever its p value.

  * Goodness of fit is reported per window as the residual root-mean-square
    divided by the window's intensity range. Above about 5% means a missing
    component or a badly placed edge.
"""
import numpy as np
from scipy.optimize import curve_fit

import config as cfg
import core


def window_model(x, *params):
    """n Voigt components plus intercept and slope (the last two params)."""
    n = (len(params) - 2) // 4
    out = params[-2] + params[-1] * (x - x.mean())
    for k in range(n):
        out = out + core.voigt(x, *params[4 * k:4 * k + 4])
    return out


def fit_window(spectrum, lo, hi, components, grid=None, baseline=None):
    """Fit one window. Returns (params, relative_rms, residual_sd) or Nones."""
    grid = cfg.GRID if grid is None else grid
    baseline = cfg.VOIGT_BASELINE if baseline is None else baseline

    mask = (grid >= lo) & (grid <= hi)
    x, y = grid[mask], spectrum[mask]

    p0, lower, upper = [], [], []
    floor = np.percentile(y, 3)
    for centre, tol, (g_lo, g_hi), _ in components:
        j = int(np.argmin(abs(x - centre)))
        p0 += [max(y[j] - floor, 1e-12), centre, min(max(10, g_lo), g_hi), 3.0]
        lower += [0, centre - tol, g_lo, 0.1]
        upper += [np.inf, centre + tol, g_hi, cfg.VOIGT_LORENTZ_MAX]

    # A straight line NESTS the alternatives: flat is slope zero, none is
    # both zero. Bounding the unused terms to zero rather than removing them
    # keeps the parameter vector the same shape throughout.
    if baseline == 'linear':
        p0 += [floor, 0.0]
        lower += [-np.inf, -np.inf]
        upper += [np.inf, np.inf]
    elif baseline == 'flat':
        p0 += [floor, 0.0]
        lower += [-np.inf, -1e-12]
        upper += [np.inf, 1e-12]
    elif baseline == 'none':
        p0 += [0.0, 0.0]
        lower += [-1e-12, -1e-12]
        upper += [1e-12, 1e-12]
    else:
        raise ValueError(f'unknown baseline mode {baseline!r}')

    try:
        params, _ = curve_fit(window_model, x, y, p0=p0,
                              bounds=(lower, upper), maxfev=cfg.VOIGT_MAXFEV)
    except Exception:
        return None, np.nan, np.nan

    residual = y - window_model(x, *params)
    span = max(y.max() - y.min(), 1e-15)
    return params, float(np.sqrt(np.mean(residual ** 2)) / span), float(residual.std())


def component_keys():
    """(window_label, nominal_centre) for every component, and assignments."""
    keys, labels = [], {}
    for label, _, _, components in cfg.VOIGT_WINDOWS:
        for centre, _, _, assignment in components:
            keys.append((label, centre))
            labels[(label, centre)] = assignment
    return keys, labels


def fit_all(matrix, grid=None, progress=True):
    """Fit every window in every spectrum.

    Returns (values, positions, signal_to_noise, relative_rms_per_window),
    each keyed by (window_label, nominal_centre) except the last, which is
    keyed by window label.
    """
    grid = cfg.GRID if grid is None else grid
    keys, _ = component_keys()
    n = matrix.shape[0]
    values = {k: np.full(n, np.nan) for k in keys}
    positions = {k: np.full(n, np.nan) for k in keys}
    sn = {k: np.zeros(n) for k in keys}
    rms = {label: [] for label, _, _, _ in cfg.VOIGT_WINDOWS}

    for i in range(n):
        if progress and i % 20 == 0:
            print(f'    fitting spectrum {i}/{n}', flush=True)
        for label, lo, hi, components in cfg.VOIGT_WINDOWS:
            params, rel, sd = fit_window(matrix[i], lo, hi, components, grid)
            if params is None:
                continue
            rms[label].append(rel)
            for k, (centre, _, _, _) in enumerate(components):
                key = (label, centre)
                amplitude = params[4 * k]
                fg, fl = params[4 * k + 2], params[4 * k + 3]
                values[key][i] = (core.voigt_area(amplitude, fg, fl)
                                  if centre in cfg.VOIGT_AREA_BANDS
                                  else amplitude)
                positions[key][i] = params[4 * k + 1]
                sn[key][i] = amplitude / max(sd, 1e-15)
    return values, positions, sn, rms


def detection_percent(sn_array, mask=None):
    sel = sn_array if mask is None else sn_array[mask]
    return 100.0 * float(np.mean(sel > cfg.VOIGT_DETECTION_SN))
