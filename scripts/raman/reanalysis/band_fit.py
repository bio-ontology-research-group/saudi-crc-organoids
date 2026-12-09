"""Step 7: windowed multi-Voigt band fitting (Methods 'Band fitting').

The component inventory (window, nominal position, assignment) is taken from
Manola's Table 2 (manola_table2_parsed.csv): 14 windows, 49 components. Choices
the Methods leave open are explicit constants below (CENTRE_TOL, SIGMA_BOUNDS,
water width) and are reported as underspecified in REPORT.md.
"""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import argrelextrema, savgol_filter

import raman_common as rc

HERE = Path(__file__).resolve().parent

# Centre tolerance (cm-1). Methods: "+-5 to +-12 depending on how sharply that
# band is defined"; per-band values are not given. Our rule: +-5 for the sharp
# resonance/ring modes, +-12 for broad envelopes (Amide I/III, water, CH
# deformation 1420, ester C=O, 578 tryptophan, 980 beta-sheet), +-8 otherwise.
SHARP = {748, 1003, 1031, 1128, 1586}
BROAD = {578, 980, 1230, 1250, 1265, 1420, 1640, 1654, 1668, 1689, 1726}
# Gaussian standard deviation bounds (cm-1); Methods: "bounded per component"
# (values not given). Water: Methods "Gaussian width of at least 25 cm-1"; read
# as FWHM >= 25, i.e. sigma >= 25 / 2.3548.
SIGMA_DEFAULT = (1.0, 15.0)
SIGMA_BROAD = (3.0, 25.0)
SIGMA_WATER = (25.0 / 2.3548, 60.0)
GAMMA_BOUNDS = (0.1, 30.0)  # Lorentzian HWHM (Methods: 0.1-30 cm-1, unit of width unstated)


def centre_tol(nominal):
    if nominal in SHARP:
        return 5.0
    if nominal in BROAD:
        return 12.0
    return 8.0


def sigma_bounds(nominal, assignment):
    if 'water' in assignment:
        return SIGMA_WATER
    if nominal in BROAD:
        return SIGMA_BROAD
    return SIGMA_DEFAULT


def load_inventory(path=HERE / 'manola_table2_parsed.csv'):
    rows = list(csv.DictReader(open(path)))
    inv, seen = [], set()
    for r in rows:
        key = (r['window'], int(r['band_nominal']))
        if key in seen:
            continue
        seen.add(key)
        lo, hi = map(float, r['window'].split('-'))
        inv.append({'window': r['window'], 'lo': lo, 'hi': hi, 'nominal': int(r['band_nominal']),
                    'assignment': r['assignment']})
    return inv


def windows_from_mean(x, mean, start=500.0, stop=1850.0, depth=0.25, min_sep=45.0, smooth=(9, 3)):
    """Methods: lightly smoothed cohort mean; local minima kept as boundaries when
    >= 25% deep relative to the flanking maxima and >= 45 cm-1 from the previous
    boundary. 'Lightly smoothed' is unspecified: Savitzky-Golay 9/3 here. Depth =
    1 - min / (lower of the two flanking maxima)."""
    y = savgol_filter(mean, *smooth)
    m = (x >= start) & (x <= stop)
    xs, ys = x[m], y[m]
    mins = argrelextrema(ys, np.less_equal, order=1)[0]
    maxs = argrelextrema(ys, np.greater_equal, order=1)[0]
    bounds = [start]
    for i in mins:
        left = maxs[maxs < i]
        right = maxs[maxs > i]
        if left.size == 0 or right.size == 0:
            continue
        flank = min(ys[left[-1]], ys[right[0]])
        if flank <= 0:
            continue
        if 1.0 - ys[i] / flank >= depth and xs[i] - bounds[-1] >= min_sep:
            bounds.append(float(xs[i]))
    return bounds


def fit_window(x, y, comps, constant_baseline):
    """Fit all components of one window simultaneously. Returns per-component
    dict (amp, cen, sigma, gamma, area) plus window residual statistics."""
    lo, hi = comps[0]['lo'], comps[0]['hi']
    m = (x >= lo) & (x <= hi)
    xx, yy = x[m], y[m]
    xc = 0.5 * (lo + hi)
    p0, lb, ub = [], [], []
    base0 = float(min(yy[0], yy[-1]))
    for c in comps:
        tol = centre_tol(c['nominal'])
        sb = sigma_bounds(c['nominal'], c['assignment'])
        h = float(np.interp(c['nominal'], xx, yy) - base0)
        p0 += [max(h, 1e-9) * 0.5, c['nominal'], min(max(4.0, sb[0] * 1.2), sb[1] * 0.9), 2.0]
        lb += [0.0, c['nominal'] - tol, sb[0], GAMMA_BOUNDS[0]]
        ub += [np.inf, c['nominal'] + tol, sb[1], GAMMA_BOUNDS[1]]
    p0 += [base0, 0.0]
    lb += [-np.inf, -np.inf]
    ub += [np.inf, np.inf]
    nb = 1 if constant_baseline else 2
    if constant_baseline:
        p0, lb, ub = p0[:-1], lb[:-1], ub[:-1]
    p0 = np.clip(np.array(p0, float), np.array(lb) + 1e-12, np.array(ub) - 1e-12)

    def model(p):
        out = np.full_like(xx, p[4 * len(comps)])
        if nb == 2:
            out = out + p[4 * len(comps) + 1] * (xx - xc)
        for j in range(len(comps)):
            a, c0, s, g = p[4 * j:4 * j + 4]
            out = out + rc.voigt_profile(xx, a, c0, s, g)
        return out

    r = least_squares(lambda p: model(p) - yy, p0, bounds=(lb, ub), max_nfev=20000)
    res = model(r.x) - yy
    rng = float(yy.max() - yy.min()) or 1.0
    sd = float(np.std(res))
    out = []
    for j, c in enumerate(comps):
        a, c0, s, g = r.x[4 * j:4 * j + 4]
        out.append({'window': c['window'], 'nominal': c['nominal'], 'amp': float(a), 'cen': float(c0),
                    'sigma': float(s), 'gamma': float(g), 'area': float(rc.voigt_area(a, s, g)),
                    'detected': bool(a > 3.0 * sd)})
    return out, {'window': comps[0]['window'], 'rms_pct_range': 100.0 * math.sqrt(np.mean(res ** 2)) / rng,
                 'success': bool(r.success), 'nfev': int(r.nfev)}


def fit_spectrum(x, y, inventory):
    wins = []
    for c in inventory:
        if not wins or wins[-1][0]['window'] != c['window']:
            wins.append([])
        wins[-1].append(c)
    comps, stats = [], []
    for i, w in enumerate(wins):
        cs, st = fit_window(x, y, w, constant_baseline=(i == 0 or i == len(wins) - 1))
        comps += cs
        stats.append(st)
    return comps, stats


AMIDE_I = {1654: 'alpha', 1668: 'beta', 1689: 'coil'}


def measures(comps):
    """Per-spectrum measure vector: Voigt amplitude for every component, except
    the three Amide I components, which are integrated areas (Methods)."""
    out = {}
    for c in comps:
        key = c['nominal']
        out[key] = c['area'] if key in AMIDE_I else c['amp']
        out[('det', key)] = c['detected']
        out[('pos', key)] = c['cen']
    tot = sum(out[k] for k in AMIDE_I)
    for k, name in AMIDE_I.items():
        out[('frac', name)] = out[k] / tot if tot > 0 else float('nan')
    return out
