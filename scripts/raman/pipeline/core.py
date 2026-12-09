"""
Shared numerics: the Voigt profile, single-peak fitting, and the iterative
polynomial baseline. Imported by every other module so there is exactly one
implementation of each.
"""
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import wofz

import config as cfg


# ------------------------------------------------------- Voigt profile ----
def voigt(x, amplitude, centre, fwhm_gauss, fwhm_lorentz):
    """Voigt profile scaled so `amplitude` is the PEAK HEIGHT, not the area.

    The Voigt profile is the convolution of a Gaussian with a Lorentzian and
    has no closed form in elementary functions. It does have an exact form in
    terms of the Faddeeva function w(z) = exp(-z^2) erfc(-iz), which
    scipy.special.wofz evaluates. This is the exact profile, not a
    pseudo-Voigt (Gaussian/Lorentzian sum) approximation.
    """
    sigma = max(fwhm_gauss, 1e-9) / (2 * np.sqrt(2 * np.log(2)))
    gamma = max(fwhm_lorentz, 1e-9) / 2
    z = ((x - centre) + 1j * gamma) / (sigma * np.sqrt(2))
    z0 = (1j * gamma) / (sigma * np.sqrt(2))          # value at the centre
    return amplitude * np.real(wofz(z)) / np.real(wofz(z0))


def voigt_area(amplitude, fwhm_gauss, fwhm_lorentz):
    """Integrated area of a height-normalised Voigt profile."""
    sigma = max(fwhm_gauss, 1e-9) / (2 * np.sqrt(2 * np.log(2)))
    gamma = max(fwhm_lorentz, 1e-9) / 2
    z0 = (1j * gamma) / (sigma * np.sqrt(2))
    peak_of_unit_area = np.real(wofz(z0)) / (sigma * np.sqrt(2 * np.pi))
    return amplitude / peak_of_unit_area


def voigt_fwhm(fwhm_gauss, fwhm_lorentz):
    """Olivero-Longbothum approximation to the Voigt FWHM."""
    return 0.5346 * fwhm_lorentz + np.sqrt(0.2166 * fwhm_lorentz ** 2 +
                                           fwhm_gauss ** 2)


# -------------------------------------------------- single-peak fitting ----
def _single_peak_model(x, amplitude, centre, fwhm_g, fwhm_l, offset, slope):
    return (voigt(x, amplitude, centre, fwhm_g, fwhm_l)
            + offset + slope * (x - x.mean()))


N_PARAMETERS_SINGLE_PEAK = 6   # height, centre, 2 widths, offset, slope


def fit_peak(x, y, guess, tol, lo, hi, min_width=4.0, warn_if_thin=True):
    """Fit one Voigt peak plus a straight baseline inside [lo, hi].

    Returns a dict with height, centre, the two widths and the signal-to-noise
    ratio (height over the standard deviation of the residual), or None if the
    fit does not converge.

    A window needs at least as many points as free parameters. Several narrow
    calibration windows at the native detector spacing are at or close to
    that limit: at ~4.3 cm-1 per point, the 1001 and 1602 cm-1 polystyrene
    windows hold six points for six parameters, which is an exactly
    determined fit with no degrees of freedom and therefore no residual to
    judge it by. Such fits are allowed, because that is what the published
    analysis did, but every one is reported so the weakness is visible.
    Widening those windows would give better-conditioned fits at the cost of
    no longer reproducing the published calibration.
    """
    mask = (x >= lo) & (x <= hi)
    n = int(mask.sum())
    if n < N_PARAMETERS_SINGLE_PEAK:
        return None
    if warn_if_thin and n < 2 * N_PARAMETERS_SINGLE_PEAK:
        detail = ('exactly determined, no degrees of freedom'
                  if n == N_PARAMETERS_SINGLE_PEAK else 'weakly constrained')
        print(f'    note: window {lo:.0f}-{hi:.0f} holds {n} points for '
              f'{N_PARAMETERS_SINGLE_PEAK} parameters - {detail}')
    xs, ys = x[mask], y[mask]
    p0 = [max(ys.max() - ys.min(), 1e-12), guess, 9.0, 3.0, ys.min(), 0.0]
    lower = [0, guess - tol, min_width, 0.1, -np.inf, -np.inf]
    upper = [np.inf, guess + tol, 30, 30, np.inf, np.inf]
    try:
        p, _ = curve_fit(_single_peak_model, xs, ys, p0=p0,
                         bounds=(lower, upper), maxfev=50000)
    except Exception:
        return None
    residual = ys - _single_peak_model(xs, *p)
    return dict(height=p[0], centre=p[1], fwhm_gauss=p[2], fwhm_lorentz=p[3],
                sn=p[0] / max(residual.std(), 1e-12))


# ----------------------------------------------- iterative poly baseline ----
def polynomial_baseline(y, grid=None, degree=None, iterations=None):
    """Lieber-type iterative polynomial baseline.

    Fits a polynomial, keeps the pointwise minimum of the data and the fit,
    refits, and repeats. The result converges onto the lower envelope. The
    returned spectrum is clipped non-negative.

    Note this runs on spectra that already had the instrument's rolling-circle
    background removed, so it is a second pass removing residual curvature,
    not the fluorescence itself.
    """
    grid = cfg.GRID if grid is None else grid
    degree = cfg.BASELINE_DEGREE if degree is None else degree
    iterations = cfg.BASELINE_ITERATIONS if iterations is None else iterations
    z = y.copy()
    for _ in range(iterations):
        z = np.minimum(z, np.polyval(np.polyfit(grid, z, degree), grid))
    baseline = np.polyval(np.polyfit(grid, z, degree), grid)
    return np.clip(y - baseline, 0, None)


def normalise_area(y, grid=None):
    """Scale so the integrated area over the grid is 1."""
    grid = cfg.GRID if grid is None else grid
    area = np.trapezoid(y, grid)
    return None if area <= 0 else y / area
