"""Shared, deterministic building blocks for the independent Raman re-analysis.

Every function here implements one step of M. Moretti's Raman Methods
(from-manola/2026-10-18/"Final 3 paper.txt") or a clearly labelled stand-in for a
step that ran inside WITec Project 7 (cosmic-ray removal, Shape background,
K-means). Choices the Methods leave open are module constants, documented in
README.md / REPORT.md.
"""
import math
import re
from pathlib import Path

import numpy as np
from scipy import ndimage, signal, special, stats

SEED = 20261018

# ----------------------------------------------------------------------------
# Input parsing
# ----------------------------------------------------------------------------


def read_map_txt(path):
    """WITec table export: 1024 rows x (1 wavenumber + Npixels) tab-separated columns.

    Returns (wavenumber float64[1024], intensities float32[1024, N], first-field string).
    The first field is kept verbatim as text: the export carries 6 significant
    digits, so 'bit-identical' session keys can only be judged at that precision.
    """
    with open(path, 'r', encoding='latin-1') as fh:
        first = fh.readline()
    tok0 = first.split('\t')[0].strip()
    skip = 0
    try:
        float(tok0)
    except ValueError:  # header row (not observed in the 2026-10-18 export)
        skip = 1
    arr = np.loadtxt(path, delimiter='\t', dtype=np.float64, skiprows=skip, encoding='latin-1')
    wn = arr[:, 0].copy()
    inten = np.ascontiguousarray(arr[:, 1:], dtype=np.float32)
    return wn, inten, tok0


def parse_info(path):
    """Parse WITec '_info.txt' / 'Information.txt' in either the 'General:' (WITec
    Control 6/7) or 'Main Info' (WITec Suite 7) layout into a flat dict."""
    raw = Path(path).read_bytes().decode('utf-8', 'replace').replace('�', 'u')
    return parse_info_text(raw)


def parse_info_text(raw):
    """Same as parse_info, from text (e.g. a TDText object inside a .wip)."""
    raw = raw.replace('\r', '')
    out = {'info_layout': 'MainInfo' if raw.lstrip().startswith('Main Info') else 'General',
           'scan_interrupted': 'Scan Interrupted' in raw}
    kv = {}
    for line in raw.splitlines():
        if ':\t' in line:
            k, v = line.split(':\t', 1)
        elif ' = ' in line:
            k, v = line.split(' = ', 1)
        else:
            continue
        k = re.sub(r'\s*\[[^\]]*\]', '', k).strip()
        kv.setdefault(k, v.strip())
    pick = lambda *keys: next((kv[k] for k in keys if k in kv), None)
    out['system_id'] = pick('System ID')
    out['sample_name'] = pick('Sample Name')
    out['configuration'] = pick('Configuration', 'Configuration Name')
    out['date_raw'] = pick('Start Date', 'Local Time')
    out['start_time'] = pick('Start Time')
    out['points_per_line'] = pick('Points per Line', 'Pixels X')
    out['lines_per_image'] = pick('Lines per Image', 'Pixels Y')
    out['scan_width_um'] = pick('Scan Width', 'Width')
    out['scan_height_um'] = pick('Scan Height', 'Height')
    out['integration_time_s'] = pick('Integration Time', 'Exposure Time')
    out['excitation_nm'] = pick('Excitation Wavelength')
    out['laser_power_mw'] = pick('Laser Power', 'Power')
    out['grating'] = pick('Grating')
    out['center_wavelength_nm'] = pick('Center Wavelength')
    out['objective'] = pick('Objective Name', 'Name') if 'Objective Name' in kv else _objective_main(raw)
    out['accumulations'] = pick('Number Of Accumulations')
    return out


def _objective_main(raw):
    m = re.search(r'\nObjective\s*\nName = ([^\n]+)', raw)
    return m.group(1).strip() if m else None


def iso_date(date_raw):
    """'Sunday, February 9, 2025' or '21.09.2026 09:39:43' -> '2025-02-09'."""
    import datetime as dt
    if not date_raw:
        return None
    for fmt in ('%A, %B %d, %Y', '%d.%m.%Y %H:%M:%S', '%d.%m.%Y'):
        try:
            return dt.datetime.strptime(date_raw.strip(), fmt).date().isoformat()
        except ValueError:
            pass
    return None


# ----------------------------------------------------------------------------
# Pre-export processing (stand-ins for WITec Project 7)
# ----------------------------------------------------------------------------

CRR_THRESHOLD = 8.0       # robust-sigma multiples
CRR_MEDIAN_WIDTH = 5      # spectral median-filter width (channels)


def cosmic_ray_removal(inten, grid=None, threshold=CRR_THRESHOLD):
    """Remove positive single-pixel spikes.

    A channel of a pixel is flagged when (i) it exceeds a 5-channel spectral
    median filter of the same spectrum by > threshold x robust noise sigma
    (sigma = 1.4826 MAD(first difference)/sqrt(2), per pixel) and, when the
    scan grid is known, (ii) it also exceeds the median of its 8 spatial
    neighbours at that channel by the same margin (true Raman bands are shared
    with neighbours; cosmic rays are not). Flags are dilated by one channel and
    replaced by the spectral median-filter value. Returns (cleaned, n_flagged).
    """
    x = inten.astype(np.float32, copy=True)
    med = ndimage.median_filter(x, size=(CRR_MEDIAN_WIDTH, 1), mode='nearest')
    d = np.diff(x, axis=0)
    mad = np.median(np.abs(d - np.median(d, axis=0)), axis=0)
    sigma = np.maximum(1.4826 * mad / math.sqrt(2.0), 1e-6)
    flag = (x - med) > threshold * sigma
    if grid is not None:
        ppl, nlines = grid
        if ppl * nlines == x.shape[1]:
            cube = x.reshape(x.shape[0], nlines, ppl)
            fp = np.ones((1, 3, 3), bool)
            fp[0, 1, 1] = False
            nb = ndimage.median_filter(cube, footprint=fp, mode='nearest').reshape(x.shape)
            flag &= (x - nb) > threshold * sigma
    flag = ndimage.binary_dilation(flag, structure=np.ones((3, 1), bool))
    n = int(flag.sum())
    x[flag] = med[flag]
    return x, n


SHAPE_SIZE = 140  # WITec Shape filter size in data points (Methods)


def shape_background(inten, size=SHAPE_SIZE):
    """Rolling-circle ('Shape') background, open approximation.

    WITec's Shape filter is proprietary. This uses the Kneen and Annegarn style
    rolling-ball construction along the spectral axis: grey opening (minimum then
    maximum filter) with a flat element of `size` channels, smoothed with a
    `size`/2 moving average, then capped by the spectrum itself so the background
    never exceeds the data. Returns background-subtracted intensities.
    """
    x = inten.astype(np.float32, copy=False)
    op = ndimage.grey_opening(x, size=(size, 1), mode='nearest')
    bg = ndimage.uniform_filter1d(op, size=max(3, size // 2), axis=0, mode='nearest')
    bg = np.minimum(bg, x)
    return x - bg


def normalise_total(inten):
    """Unit total intensity (sum over all detector channels) per pixel."""
    s = inten.sum(axis=0, dtype=np.float64)
    s = np.where(s > 0, s, np.nan)
    return (inten / s).astype(np.float32)


def kmeans_l1(X, k, seed=SEED, n_init=4, max_iter=60, sample=15000):
    """K-means with Manhattan (L1) assignment and mean update.

    X: (n_pixels, n_channels). Deterministic: k-means++ style seeding on L1
    distance with a fixed RNG, fitted on a fixed random subsample of at most
    `sample` pixels, then all pixels assigned to the nearest centroid. Returns
    (labels int16[n], centroids, inertia on the subsample).
    """
    rng = np.random.default_rng(seed + k)
    n = X.shape[0]
    idx = np.sort(rng.choice(n, size=min(n, sample), replace=False))
    S = X[idx]

    def dist(A, C):
        return np.stack([np.abs(A - c).sum(axis=1) for c in C], axis=1)

    best = None
    for _ in range(n_init):
        C = [S[rng.integers(len(S))]]
        for _j in range(1, k):
            dmin = dist(S, C).min(axis=1)
            p = dmin / dmin.sum() if dmin.sum() > 0 else None
            C.append(S[rng.choice(len(S), p=p)])
        C = np.array(C)
        lab = None
        for _it in range(max_iter):
            D = dist(S, C)
            new = D.argmin(axis=1)
            if lab is not None and np.array_equal(new, lab):
                break
            lab = new
            for j in range(k):
                if np.any(lab == j):
                    C[j] = S[lab == j].mean(axis=0)
        inertia = float(dist(S, C).min(axis=1).sum())
        if best is None or inertia < best[1]:
            best = (C.copy(), inertia)
    C = best[0]
    labels = np.empty(n, np.int16)
    for a in range(0, n, 20000):
        labels[a:a + 20000] = dist(X[a:a + 20000], C).argmin(axis=1)
    # canonical order: by descending CH-stretch-free total-independent key (first moment)
    return labels, C, best[1]


def band_sum(wn, spec, lo, hi):
    m = (wn >= lo) & (wn <= hi)
    return float(np.sum(spec[m]))


def local_peak(wn, spec, lo, hi, blo, bhi):
    """Mean intensity in [lo,hi] above a straight line through the means of the
    flanks [blo,lo) and (hi,bhi]."""
    m = (wn >= lo) & (wn <= hi)
    l = (wn >= blo) & (wn < lo)
    r = (wn > hi) & (wn <= bhi)
    if not (m.any() and l.any() and r.any()):
        return float('nan')
    xl, yl = wn[l].mean(), spec[l].mean()
    xr, yr = wn[r].mean(), spec[r].mean()
    base = yl + (yr - yl) * (wn[m] - xl) / (xr - xl)
    return float(np.mean(spec[m] - base))


# ----------------------------------------------------------------------------
# Lineshapes and fitting
# ----------------------------------------------------------------------------


def voigt_profile(x, amp, cen, sigma, gamma):
    """Voigt with peak height `amp` (Re of the Faddeeva function, normalised to
    its maximum at x = cen). sigma: Gaussian standard deviation; gamma:
    Lorentzian half width at half maximum (both cm-1)."""
    sigma = max(float(sigma), 1e-6)
    z = ((np.asarray(x, float) - cen) + 1j * gamma) / (sigma * math.sqrt(2.0))
    z0 = (1j * gamma) / (sigma * math.sqrt(2.0))
    return amp * special.wofz(z).real / special.wofz(z0).real


def voigt_fwhm(sigma, gamma):
    """Olivero and Longbothum approximation (0.02% accuracy)."""
    fg = 2.0 * sigma * math.sqrt(2.0 * math.log(2.0))
    fl = 2.0 * gamma
    return 0.5346 * fl + math.sqrt(0.2166 * fl * fl + fg * fg)


def voigt_area(amp, sigma, gamma):
    """Integrated area of a peak-height-parameterised Voigt."""
    sigma = max(float(sigma), 1e-6)
    z0 = (1j * gamma) / (sigma * math.sqrt(2.0))
    peak_unit = special.wofz(z0).real / (sigma * math.sqrt(2.0 * math.pi))
    return amp / peak_unit


def fit_single_voigt(x, y, cen0, halfwin=12.0, cen_tol=4.0, sigma_bounds=(0.5, 15.0),
                     gamma_bounds=(0.1, 30.0)):
    """Fit one Voigt + linear baseline in [cen0-halfwin, cen0+halfwin]. Returns
    dict(cen, amp, sigma, gamma, resid_sd, ok)."""
    from scipy.optimize import least_squares
    m = (x >= cen0 - halfwin) & (x <= cen0 + halfwin)
    xx, yy = x[m], y[m]
    if xx.size < 6:
        return {'ok': False}
    a0 = max(float(yy.max() - np.median(yy)), 1e-12)
    p0 = [a0, cen0, 3.0, 2.0, float(np.min(yy)), 0.0]
    lo = [0.0, cen0 - cen_tol, sigma_bounds[0], gamma_bounds[0], -np.inf, -np.inf]
    hi = [np.inf, cen0 + cen_tol, sigma_bounds[1], gamma_bounds[1], np.inf, np.inf]
    p0 = np.clip(p0, np.array(lo) + 1e-12, np.array(hi) - 1e-12)

    def res(p):
        return voigt_profile(xx, p[0], p[1], p[2], p[3]) + p[4] + p[5] * (xx - cen0) - yy

    r = least_squares(res, p0, bounds=(lo, hi), max_nfev=20000, x_scale='jac')
    rr = res(r.x)
    return {'ok': bool(r.success), 'amp': float(r.x[0]), 'cen': float(r.x[1]),
            'sigma': float(r.x[2]), 'gamma': float(r.x[3]), 'resid_sd': float(np.std(rr)),
            'at_bound': bool(abs(r.x[1] - lo[1]) < 1e-6 or abs(r.x[1] - hi[1]) < 1e-6)}


# ----------------------------------------------------------------------------
# Preprocessing (Methods 'Preprocessing', applied identically to all spectra)
# ----------------------------------------------------------------------------

GRID = np.arange(350.0, 1850.0 + 1e-9, 2.0)  # 751 points
assert GRID.size == 751


def interpolate_to_grid(wn, spec, grid=GRID):
    order = np.argsort(wn)
    return np.interp(grid, wn[order], spec[order])


def savgol(y, window=7, order=3):
    return signal.savgol_filter(y, window, order)


def iterative_poly_baseline(x, y, degree=5, n_iter=30):
    """Methods: fit degree-5 polynomial, replace spectrum by min(spectrum, poly),
    repeat 30 times; subtract the final polynomial from the ORIGINAL spectrum and
    clip negatives. Returns (corrected, baseline). x is rescaled to [-1, 1] for
    numerical conditioning (does not change the fitted function space)."""
    t = (x - x.mean()) / (0.5 * (x.max() - x.min()))
    work = np.asarray(y, float).copy()
    base = None
    for _ in range(n_iter):
        coef = np.polynomial.polynomial.polyfit(t, work, degree)
        base = np.polynomial.polynomial.polyval(t, coef)
        work = np.minimum(work, base)
    corrected = np.clip(y - base, 0.0, None)
    return corrected, base


def area_normalise(x, y):
    a = np.trapezoid(y, x) if hasattr(np, 'trapezoid') else np.trapz(y, x)
    return y / a if a > 0 else y * np.nan


def preprocess(wn, spec, grid=GRID):
    """Steps 2-5 of Methods 'Preprocessing' (alignment is applied to `wn` before)."""
    y = interpolate_to_grid(wn, spec, grid)
    y = savgol(y, 7, 3)
    y, _ = iterative_poly_baseline(grid, y, 5, 30)
    return area_normalise(grid, y)


# ----------------------------------------------------------------------------
# Statistics
# ----------------------------------------------------------------------------


def cliffs_delta(a, b):
    """P(a > b) - P(a < b) over all pairs (a: cancer, b: normal)."""
    a = np.asarray(a, float)[:, None]
    b = np.asarray(b, float)[None, :]
    return float(((a > b).sum() - (a < b).sum()) / (a.size * b.size))


def bh(p):
    """Benjamini-Hochberg adjusted q values (monotone, capped at 1); NaN kept."""
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = pv.size
    if n == 0:
        return q
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def mwu_p(a, b, method='auto'):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.size == 0 or b.size == 0:
        return float('nan')
    return float(stats.mannwhitneyu(a, b, alternative='two-sided', method=method).pvalue)


def mwu_min_p(n1, n2):
    """Smallest attainable exact two-sided Mann-Whitney p (complete separation, no
    ties): 2 / C(n1 + n2, n1)."""
    return min(1.0, 2.0 / math.comb(n1 + n2, n1))


def kruskal_p(groups):
    groups = [np.asarray(g, float) for g in groups if len(g) > 0]
    if len(groups) < 2:
        return float('nan')
    return float(stats.kruskal(*groups).pvalue)


def gap_to_scatter(a, b):
    """One explicit definition (the Methods give none): (gap between the closest
    points of the two groups, positive if they do not overlap, negative by the
    overlap otherwise) divided by the pooled standard deviation. Orientation:
    higher-median group first."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if np.median(a) < np.median(b):
        a, b = b, a
    gap = a.min() - b.max()
    pooled = math.sqrt(((a.size - 1) * a.var(ddof=1) + (b.size - 1) * b.var(ddof=1)) /
                       max(a.size + b.size - 2, 1))
    return gap / pooled if pooled > 0 else float('nan')
