#!/usr/bin/env python3
"""Steps 3-8: cohort analysis of per-map organoid-cluster mean spectra.

Input: derived/*.npz|json from extract_clusters.py (local, gitignored) and
map_inventory.csv. Output directory (tracked, cohort/map-level only):
summary JSON, per-PC table, per-band table, comparison CSVs, figures.

Deterministic: no random steps beyond the seeded K-means already done upstream.
"""
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import band_fit as bf  # noqa: E402
import raman_common as rc

HERE = Path(__file__).resolve().parent
LINES = ('CRC10', 'CRC13', 'CRC14', 'CRC15')
CYT_TARGETS = (748.30, 1127.53)   # Methods
RAW_START = (745.0, 1124.5)
PS_LINES = (620.4, 795.8, 1001.4, 1031.8, 1154.5, 1450.2, 1602.3)
GRID = rc.GRID
PCA_NOTES = {}


# ----------------------------------------------------------------------------
# loading and organoid-cluster choice
# ----------------------------------------------------------------------------

def organoid_cluster(meta, k, rule='CH'):
    feats = meta['k%d' % k]['features']
    counts = meta['k%d' % k]['counts']
    if rule == 'CH':
        score = [f['CH_2850_2950'] for f in feats]
    elif rule == 'protein':
        score = [f['CH2_1440_1460'] for f in feats]
    else:
        raise ValueError(rule)
    score = [s if c > 0 and np.isfinite(s) else -np.inf for s, c in zip(score, counts)]
    return int(np.argmax(score))


def load(derived, inventory, k=2, rule='CH'):
    inv = {r['map_id']: r for r in csv.DictReader(open(inventory))}
    maps = []
    for j in sorted(Path(derived).glob('*.json')):
        meta = json.loads(j.read_text())
        r = inv[meta['map_id']]
        if r['line'] not in LINES or r['condition'] not in ('cancer', 'normal'):
            continue
        z = np.load(j.with_suffix('.npz'))
        c = organoid_cluster(meta, k, rule)
        maps.append({'id': meta['map_id'], 'line': r['line'], 'cond': r['condition'],
                     'session': r['session_txt'], 'session_wip': r['session_wip'],
                     'system': r['system_id'], 'wn': z['wn'], 'spec': z['k%d_means' % k][c].astype(float),
                     'raw': z['k%d_rawmeans' % k][c].astype(float), 'n_org': int(meta['k%d' % k]['counts'][c]),
                     'n_pix': int(meta['n_pixels']), 'cluster': c, 'meta': meta,
                     'all_means': {kk: z['k%d_means' % kk] for kk in (2, 3, 4, 5)},
                     'bg': z['k2_means'][1 - organoid_cluster(meta, 2, rule)].astype(float),
                     'config': r['configuration'] or '', 'sysid': r['system_id'] or ''})
    return maps


# ----------------------------------------------------------------------------
# step 3: calibration/alignment
# ----------------------------------------------------------------------------

def align(m):
    # Start values are the cohort medians of the raw (instrument-axis) positions
    # (about 3 cm-1 below the targets); +-5 cm-1 tolerance, 12 cm-1 half-window.
    f1 = rc.fit_single_voigt(m['wn'], m['spec'], RAW_START[0], halfwin=12, cen_tol=5)
    f2 = rc.fit_single_voigt(m['wn'], m['spec'], RAW_START[1], halfwin=12, cen_tol=5)
    m['align_at_bound'] = bool(f1.get('at_bound') or f2.get('at_bound'))
    m['fit748'], m['fit1127'] = f1, f2
    if not (f1.get('ok') and f2.get('ok')) or f1['amp'] <= 0 or f2['amp'] <= 0:
        m['aligned_wn'] = m['wn'].copy()
        m['align_ok'] = False
        return
    a = (CYT_TARGETS[1] - CYT_TARGETS[0]) / (f2['cen'] - f1['cen'])
    b = CYT_TARGETS[0] - a * f1['cen']
    m['align_scale'], m['align_offset'] = a, b
    m['aligned_wn'] = a * m['wn'] + b
    m['align_ok'] = True


def ps_score(m):
    """Polystyrene indicator from the organoid spectrum on the native axis:
    aromatic C-H stretch at 3054 cm-1 (PS; weak in cells) above a local line,
    relative to the CH-stretch band 2930. Also the 620 ring mode."""
    w, s = m['aligned_wn'], m['spec']
    m['ps3054'] = rc.local_peak(w, s, 3045, 3062, 3025, 3080) / max(rc.local_peak(w, s, 2920, 2940, 2800, 3020), 1e-12)
    m['ps620'] = rc.local_peak(w, s, 616, 625, 600, 640)


# ----------------------------------------------------------------------------
# step 5: substrate correction (surrogate blank; see REPORT.md)
# ----------------------------------------------------------------------------

def surrogate_blank(maps, n=5):
    """Stand-in for the missing polystyrene Petri-dish blank (data-derived).

    Background (medium) clusters (k = 2, non-organoid) are HBSS over the dish.
    PS-rich = the n background clusters with the strongest PS aromatic C-H band
    (3054 cm-1); PS-free = the n with the weakest. Both preprocessed exactly as
    the organoid spectra. The HBSS/water part is removed by subtracting the
    PS-free mean scaled by least squares on 1615-1720 cm-1 (water bending, no PS
    line), leaving a PS-only blank. Only the WS-2674 system sessions are used.
    Returns (blank, rich_ids, free_ids)."""
    cand = []
    for m in maps:
        if m['session'] == 'S01':          # older CCD2 system: different response
            continue
        if not np.all(np.isfinite(m['bg'])):
            continue
        sc = rc.local_peak(m['wn'], m['bg'], 3045, 3062, 3025, 3080)
        if np.isfinite(sc):
            cand.append((sc, m))
    cand.sort(key=lambda t: -t[0])
    rich, free = cand[:n], cand[-n:]
    R = np.array([rc.preprocess(m['aligned_wn'], m['bg']) for _, m in rich]).mean(axis=0)
    F = np.array([rc.preprocess(m['aligned_wn'], m['bg']) for _, m in free]).mean(axis=0)
    w = (GRID >= 1615) & (GRID <= 1720)
    c = float(np.dot(R[w], F[w]) / np.dot(F[w], F[w]))
    B = R - c * F
    B, _ = rc.iterative_poly_baseline(GRID, B, 5, 30)
    B = rc.area_normalise(GRID, B)
    return B, [m['id'] for _, m in rich], [m['id'] for _, m in free]


SHARP_FEATURES = (414.0, 892.0)
PS_STEPS = np.arange(0.0, 0.5 + 1e-9, 0.004)   # 0-50% in 0.4% steps


GIVEN_REFERENCE = {}   # set by main() for --substrate given: one reference for every map


def dish_free_references(X, maps):
    """Stand-in for Manola's dish-free reference spectra 'of the same organoid
    type' (not provided): for each line x condition, the mean of the spectra in
    the lowest third of that group's PS score (3054 cm-1)."""
    refs = {}
    if 'y' in GIVEN_REFERENCE:
        return {(m['line'], m['cond']): GIVEN_REFERENCE['y'] for m in maps}
    for key in {(m['line'], m['cond']) for m in maps}:
        idx = [i for i, m in enumerate(maps) if (m['line'], m['cond']) == key]
        sc = np.array([maps[i]['ps3054'] for i in idx])
        keep = [idx[j] for j in np.argsort(sc)[:max(1, len(idx) // 3)]]
        refs[key] = X[keep].mean(axis=0)
    return refs


def substrate_correct(X, maps, blank):
    refs = dish_free_references(X, maps)
    amounts, out, sharp_removed = [], [], 0
    for y, m in zip(X, maps):
        ref = refs[(m['line'], m['cond'])]
        best = (-2.0, 0.0)
        for f in PS_STEPS:
            r = float(np.corrcoef(y - f * blank, ref)[0, 1])
            if r > best[0]:
                best = (r, f)
        r0 = float(np.corrcoef(y, ref)[0, 1])
        z = y - best[1] * blank
        for c0 in SHARP_FEATURES:
            fit = rc.fit_single_voigt(GRID, z, c0, halfwin=10, cen_tol=3, sigma_bounds=(0.5, 5.0),
                                      gamma_bounds=(0.1, 5.0))
            if fit.get('ok') and fit['amp'] > 3 * fit['resid_sd']:
                z = z - rc.voigt_profile(GRID, fit['amp'], fit['cen'], fit['sigma'], fit['gamma'])
                sharp_removed += 1
        z, _ = rc.iterative_poly_baseline(GRID, z, 5, 30)
        z = rc.area_normalise(GRID, z)
        amounts.append(best[1])
        m['ps_amount'] = best[1]
        m['ps_corr_gain'] = best[0] - r0
        out.append(z)
    return np.array(out), np.array(amounts), sharp_removed


# ----------------------------------------------------------------------------
# step 6: PCA
# ----------------------------------------------------------------------------

def poly_basis(x, deg=5):
    t = (x - x.mean()) / (0.5 * (x.max() - x.min()))
    V = np.vstack([t ** d for d in range(deg + 1)]).T
    Q, _ = np.linalg.qr(V)
    return Q


def pca(X, x, remove_poly=True, ps_vec=None):
    Y = X.copy()
    if remove_poly:
        Q = poly_basis(x)
        Y = Y - (Y @ Q) @ Q.T
        # Methods: "renormalised to unit area". After removing the degree-0 term the
        # signed area of every residual is ~0, so unit signed area is undefined. We
        # renormalise to unit L1 area (integral of |y|); flagged in REPORT.md.
        Y = np.array([y / np.trapezoid(np.abs(y), x) for y in Y])
        signed = [abs(float(np.trapezoid(y, x))) for y in (X - (X @ Q) @ Q.T)]
        PCA_NOTES['max_abs_signed_area_after_projection'] = max(signed)
    if ps_vec is not None:
        if remove_poly:
            ps_vec = ps_vec - Q @ (Q.T @ ps_vec)
        u = ps_vec / np.linalg.norm(ps_vec)
        Y = Y - np.outer(Y @ u, u)
    mu = Y.mean(axis=0)
    U, S, Vt = np.linalg.svd(Y - mu, full_matrices=False)
    var = S ** 2 / np.sum(S ** 2)
    scores = U * S
    return scores, Vt, var


def curvature_fraction(Vt, x, n=2):
    Q = poly_basis(x)
    return [float(np.sum((Q.T @ v) ** 2) / np.sum(v ** 2)) for v in Vt[:n]]


def top_bands(v, x, n=6, sep=10.0):
    order = np.argsort(-np.abs(v))
    out = []
    for i in order:
        if all(abs(x[i] - x[j]) >= sep for j in out):
            out.append(i)
        if len(out) == n:
            break
    return '  '.join('%d(%s)' % (x[i], '+' if v[i] > 0 else '-') for i in out)


def pc_stats(scores, var, maps, ps_amount=None, ncomp=None):
    cond = np.array([m['cond'] for m in maps])
    line = np.array([m['line'] for m in maps])
    rows = []
    cum = np.cumsum(var)
    if ncomp is None:
        ncomp = int(np.searchsorted(cum, 0.95) + 1)
    for j in range(ncomp):
        s = scores[:, j]
        r = {'component': 'PC%d' % (j + 1), 'variance_percent': 100 * var[j], 'cumulative_percent': 100 * cum[j],
             'cliffs_delta': rc.cliffs_delta(s[cond == 'cancer'], s[cond == 'normal']),
             'p_cancer_vs_normal': rc.mwu_p(s[cond == 'cancer'], s[cond == 'normal'], 'asymptotic'),
             'p_between_lines': rc.kruskal_p([s[line == L] for L in LINES])}
        if ps_amount is not None:
            from scipy.stats import spearmanr
            r['spearman_ps'] = float(spearmanr(s, ps_amount).statistic)
        rows.append(r)
    for key, qk in (('p_cancer_vs_normal', 'q_cancer_vs_normal'), ('p_between_lines', 'q_between_lines')):
        q = rc.bh([r[key] for r in rows])
        for r, qq in zip(rows, q):
            r[qk] = float(qq)
    return rows, ncomp


def per_line_best(scores, maps, ncomp):
    out = {}
    for L in LINES:
        idx = [i for i, m in enumerate(maps) if m['line'] == L]
        c = np.array([maps[i]['cond'] for i in idx])
        best = None
        if (c == 'cancer').sum() < 2 or (c == 'normal').sum() < 2:
            out[L] = None
            continue
        for j in range(ncomp):
            s = scores[idx, j]
            d = rc.cliffs_delta(s[c == 'cancer'], s[c == 'normal'])
            p = rc.mwu_p(s[c == 'cancer'], s[c == 'normal'], 'exact')
            g = rc.gap_to_scatter(s[c == 'cancer'], s[c == 'normal'])
            if best is None or abs(d) > abs(best['delta']) or (abs(d) == abs(best['delta']) and p < best['p']):
                best = {'pc': j + 1, 'delta': d, 'p': p, 'gap_to_scatter': g,
                        'n_cancer': int((c == 'cancer').sum()), 'n_normal': int((c == 'normal').sum())}
        out[L] = best
    return out


# ----------------------------------------------------------------------------
# step 7: band statistics
# ----------------------------------------------------------------------------

def band_stats(maps, M, inventory):
    rows = []
    nominals = [c['nominal'] for c in inventory]
    for L in LINES:
        idx = [i for i, m in enumerate(maps) if m['line'] == L]
        cond = np.array([maps[i]['cond'] for i in idx])
        lrows = []
        if (cond == 'cancer').sum() < 2 or (cond == 'normal').sum() < 2:
            continue
        for c in inventory:
            k = c['nominal']
            v = np.array([M[i][k] for i in idx])
            det = np.array([M[i][('det', k)] for i in idx])
            pos = np.array([M[i][('pos', k)] for i in idx])
            ca, no = v[cond == 'cancer'], v[cond == 'normal']
            ties = len(np.unique(v)) < len(v)
            p = rc.mwu_p(ca, no, 'asymptotic' if ties else 'exact')
            lrows.append({'line': L, 'window': c['window'], 'band_nominal': k, 'assignment': c['assignment'],
                          'fitted_position_median': float(np.median(pos)),
                          'cancer_median': float(np.median(ca)), 'normal_median': float(np.median(no)),
                          'ratio_cancer_over_normal': float(np.median(ca) / np.median(no)) if np.median(no) > 0 else float('nan'),
                          'cliffs_delta': rc.cliffs_delta(ca, no), 'p': p,
                          'percent_detected': 100.0 * det.mean(), 'n_cancer': int(ca.size), 'n_normal': int(no.size)})
        q = rc.bh([r['p'] for r in lrows])
        for r, qq in zip(lrows, q):
            r['q_BH'] = float(qq)
        rows += lrows
    return rows


def amide_fractions(maps, M):
    out = {}
    for L in LINES:
        for cnd in ('normal', 'cancer'):
            idx = [i for i, m in enumerate(maps) if m['line'] == L and m['cond'] == cnd]
            # fractions of the summed median areas (Manola's construction is unstated)
            med = {n: float(np.median([M[i][k] for i in idx])) for k, n in bf.AMIDE_I.items()}
            tot = sum(med.values())
            out[(L, cnd)] = {n: 100 * v / tot for n, v in med.items()}
            out[(L, cnd, 'median_of_fractions')] = {n: 100 * float(np.median([M[i][('frac', n)] for i in idx]))
                                                    for n in bf.AMIDE_I.values()}
    return out


# ----------------------------------------------------------------------------
# step 8: session confounding
# ----------------------------------------------------------------------------

def session_checks(scores, maps, ncomp, key='session'):
    out = {'crc10_shared_session': None, 'within_session_contrasts': []}
    sess = defaultdict(list)
    for i, m in enumerate(maps):
        sess[m[key]].append(i)
    for s, idx in sorted(sess.items()):
        lines = defaultdict(lambda: defaultdict(int))
        for i in idx:
            lines[maps[i]['line']][maps[i]['cond']] += 1
        for L, d in lines.items():
            if d.get('cancer', 0) >= 2 and d.get('normal', 0) >= 2:
                ii = [i for i in idx if maps[i]['line'] == L]
                c = np.array([maps[i]['cond'] for i in ii])
                out['within_session_contrasts'].append({
                    'session': s, 'line': L, 'n_cancer': d['cancer'], 'n_normal': d['normal'],
                    'delta_by_pc': [round(rc.cliffs_delta(scores[ii, j][c == 'cancer'], scores[ii, j][c == 'normal']), 3)
                                    for j in range(ncomp)]})
    # CRC10: cancer maps sharing the normal session vs other cancer maps
    c10 = [i for i, m in enumerate(maps) if m['line'] == 'CRC10']
    norm_sess = {maps[i][key] for i in c10 if maps[i]['cond'] == 'normal'}
    shared = [i for i in c10 if maps[i]['cond'] == 'cancer' and maps[i][key] in norm_sess]
    other = [i for i in c10 if maps[i]['cond'] == 'cancer' and maps[i][key] not in norm_sess]
    if shared and other:
        out['crc10_shared_session'] = {
            'normal_sessions': sorted(norm_sess), 'n_shared_cancer': len(shared), 'n_other_cancer': len(other),
            'shared_ids': [maps[i]['id'] for i in shared],
            'delta_shared_vs_other_by_pc': [round(rc.cliffs_delta(scores[shared, j], scores[other, j]), 3)
                                            for j in range(ncomp)]}
    return out


# ----------------------------------------------------------------------------

def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (('%.6g' % v) if isinstance(v, float) else v) for k, v in r.items()})


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--derived', required=True)
    ap.add_argument('--inventory', default=str(HERE / 'map_inventory.csv'))
    ap.add_argument('--out', required=True)
    ap.add_argument('--k', type=int, default=2)
    ap.add_argument('--rule', default='CH')
    ap.add_argument('--exclude', help='file with map_ids to exclude (one per line)')
    ap.add_argument('--no-bands', action='store_true')
    ap.add_argument('--substrate', choices=('none', 'surrogate', 'given'), default='surrogate')
    ap.add_argument('--include', help='file with map_ids to keep (one per line); applied before --exclude')
    ap.add_argument('--blank', help="--substrate given: blank on GRID as .npy (e.g. Manola's out/blank.npy)")
    ap.add_argument('--reference', help='--substrate given: map_id of the single dish-free reference map')
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    maps = load(a.derived, a.inventory, a.k, a.rule)
    if a.include:
        keep = {l.strip() for l in open(a.include) if l.strip()}
        maps = [m for m in maps if m['id'] in keep]
    if a.exclude:
        ex = {l.strip() for l in open(a.exclude) if l.strip()}
        maps = [m for m in maps if m['id'] not in ex]
    summary = {'k': a.k, 'rule': a.rule, 'n_maps': len(maps),
               'design': {L: {c: sum(1 for m in maps if m['line'] == L and m['cond'] == c) for c in ('cancer', 'normal')}
                          for L in LINES}}
    for m in maps:
        align(m)
        ps_score(m)
    ok = [m for m in maps if m['align_ok']]
    summary['n_aligned'] = len(ok)
    summary['n_alignment_fit_at_bound'] = sum(1 for m in maps if m.get('align_at_bound'))
    summary['align_scale'] = [float(np.percentile([m['align_scale'] for m in ok], q)) for q in (0, 50, 100)]
    summary['align_offset'] = [float(np.percentile([m['align_offset'] for m in ok], q)) for q in (0, 50, 100)]
    summary['raw_cyt_positions_median'] = [float(np.median([m['fit748']['cen'] for m in ok])),
                                           float(np.median([m['fit1127']['cen'] for m in ok]))]
    # preprocessing
    X = np.array([rc.preprocess(m['aligned_wn'], m['spec']) for m in maps])
    # post-alignment checks (phenylalanine and anchors refitted on preprocessed grid spectra)
    chk = []
    for m, y in zip(maps, X):
        f = {t: rc.fit_single_voigt(GRID, y, t, halfwin=14, cen_tol=6) for t in (748.3, 1003.0, 1127.5)}
        chk.append({'id': m['id'], 'ps3054': m['ps3054'], **{'pos_%d' % int(t): f[t].get('cen', float('nan')) for t in f}})
        # also on the aligned native axis
        fn = rc.fit_single_voigt(m['aligned_wn'], m['spec'], 1003.0, halfwin=14, cen_tol=6)
        chk[-1]['pos_1003_native'] = fn.get('cen', float('nan'))
        fa = rc.fit_single_voigt(m['aligned_wn'], m['spec'], 748.3, halfwin=16, cen_tol=6)
        chk[-1]['pos_748_native'] = fa.get('cen', float('nan'))
    ps = np.array([m['ps3054'] for m in maps])
    thr = np.percentile(ps, 66)
    low = [c for c in chk if c['ps3054'] <= thr]

    def med_iqr(v):
        v = np.asarray([x for x in v if np.isfinite(x)])
        return [float(np.median(v)), float(np.percentile(v, 75) - np.percentile(v, 25)), int(v.size)]
    summary['alignment_check'] = {
        'low_PS_subset_rule': 'ps3054 <= 66th percentile (stand-in for Manola\'s 62 uncontaminated spectra)',
        'n_low_ps': len(low),
        'phe1003_grid_median_iqr_n': med_iqr([c['pos_1003'] for c in low]),
        'phe1003_native_median_iqr_n': med_iqr([c['pos_1003_native'] for c in low]),
        'anchor748_grid_median_iqr_n': med_iqr([c['pos_748'] for c in low]),
        'anchor1127_grid_median_iqr_n': med_iqr([c['pos_1127'] for c in low]),
        'anchor748_native_median_iqr_n': med_iqr([c['pos_748_native'] for c in low]),
    }
    # substrate correction
    ps_res = ps
    blank = None
    if a.substrate in ('surrogate', 'given'):
        from scipy.stats import mannwhitneyu
        if a.substrate == 'given':
            blank = np.load(a.blank)
            assert blank.shape == GRID.shape
            ref_i = [i for i, m in enumerate(maps) if m['id'] == a.reference]
            assert len(ref_i) == 1, a.reference
            GIVEN_REFERENCE['y'] = X[ref_i[0]]
            blank_ids, free_ids = [a.blank], [a.reference]
        else:
            blank, blank_ids, free_ids = surrogate_blank(maps)
        top = np.argsort(-blank)
        peaks = []
        for i in top:
            if all(abs(GRID[i] - GRID[j]) > 12 for j in peaks):
                peaks.append(i)
            if len(peaks) == 10:
                break
        summary['surrogate_blank_top_bands'] = sorted(float(GRID[i]) for i in peaks)
        u = blank / np.linalg.norm(blank)
        proj_before = X @ u
        Xc, amounts, nsharp = substrate_correct(X, maps, blank)
        proj_after = Xc @ u
        cond = np.array([m['cond'] for m in maps])
        cen = Xc - Xc.mean(axis=0)
        summary['substrate'] = {
            'blank': ('GIVEN: ' + blank_ids[0]) if a.substrate == 'given' else 'SURROGATE (PS-rich minus scaled PS-free background clusters): rich ' + ', '.join(blank_ids) + ' | free ' + ', '.join(free_ids),
            'reference': ('GIVEN: single map ' + free_ids[0]) if a.substrate == 'given' else 'SURROGATE: per line x condition, mean of lowest-PS third',
            'removed_amount_fraction_of_blank_median_min_max': [float(np.median(amounts)), float(amounts.min()), float(amounts.max())],
            'n_zero_amount': int((amounts == 0).sum()),
            'p_removed_amount_cancer_vs_normal': float(mannwhitneyu(amounts[cond == 'cancer'], amounts[cond == 'normal']).pvalue),
            'p_projection_before_cancer_vs_normal': float(mannwhitneyu(proj_before[cond == 'cancer'], proj_before[cond == 'normal']).pvalue),
            'p_projection_after_cancer_vs_normal': float(mannwhitneyu(proj_after[cond == 'cancer'], proj_after[cond == 'normal']).pvalue),
            'median_removed_cancer_normal': [float(np.median(amounts[cond == 'cancer'])), float(np.median(amounts[cond == 'normal']))],
            'residual_ps_share_of_centred_variance': float(np.sum((cen @ u) ** 2) / np.sum(cen ** 2)),
            'sharp_414_892_profiles_removed': nsharp,
            'corr_gain_median_min': [float(np.median([m['ps_corr_gain'] for m in maps])), float(min(m['ps_corr_gain'] for m in maps))],
            }
        ph_b = [rc.fit_single_voigt(GRID, y, 1003.0, halfwin=12, cen_tol=4)['amp'] for y in X]
        ph_a = [rc.fit_single_voigt(GRID, y, 1003.0, halfwin=12, cen_tol=4)['amp'] for y in Xc]
        summary['substrate']['phe_height_before_after_p5_p95'] = [[float(np.percentile(ph_b, 5)), float(np.percentile(ph_b, 95))],
                                                                  [float(np.percentile(ph_a, 5)), float(np.percentile(ph_a, 95))]]
        summary['substrate']['phe_height_median_lowest_ps_third_before'] = float(np.median([ph_b[i] for i in np.argsort(ps)[:len(ps) // 3]]))
        X = Xc
        ps_res = proj_after
    # PCA
    scores0, Vt0, var0 = pca(X, GRID, remove_poly=False)
    summary['curvature_fraction_PC1_PC2_before_projection'] = curvature_fraction(Vt0, GRID, 2)
    summary['ncomp95_without_projection'] = int(np.searchsorted(np.cumsum(var0), 0.95) + 1)
    scores, Vt, var = pca(X, GRID, remove_poly=True, ps_vec=blank)
    rows, ncomp = pc_stats(scores, var, maps, ps_amount=ps_res)
    for r, v in zip(rows, Vt):
        r['principal_bands'] = top_bands(v, GRID)
    summary['ncomp95'] = ncomp
    summary['pca_notes'] = dict(PCA_NOTES)
    summary['bh_sig_cancer_normal_q<0.05'] = [r['component'] for r in rows if r['q_cancer_vs_normal'] < 0.05]
    summary['bh_sig_between_lines_q<0.05'] = [r['component'] for r in rows if r['q_between_lines'] < 0.05]
    summary['bh_sig_cancer_normal_q<0.10'] = [r['component'] for r in rows if r['q_cancer_vs_normal'] < 0.10]
    summary['bh_sig_between_lines_q<0.10'] = [r['component'] for r in rows if r['q_between_lines'] < 0.10]
    summary['per_line_best_pc'] = per_line_best(scores, maps, ncomp)
    summary['session_checks_txt'] = session_checks(scores, maps, ncomp, 'session')
    write_csv(out / 'pca_components.csv', rows)
    # cohort mean and windows
    mean = X.mean(axis=0)
    summary['windows_from_cohort_mean'] = bf.windows_from_mean(GRID, mean)
    if not a.no_bands:
        inv = bf.load_inventory()
        M, wstats = [], []
        for y in X:
            comps, st = bf.fit_spectrum(GRID, y, inv)
            M.append(bf.measures(comps))
            wstats.append(st)
        brows = band_stats(maps, M, inv)
        write_csv(out / 'band_stats.csv', brows)
        wr = defaultdict(list)
        for st in wstats:
            for s in st:
                wr[s['window']].append(s['rms_pct_range'])
        summary['window_median_rms_pct'] = {w: float(np.median(v)) for w, v in wr.items()}
        af = amide_fractions(maps, M)
        summary['amide_I_fractions'] = {'%s %s' % k[:2] + (' ' + k[2] if len(k) > 2 else ''): v for k, v in af.items()}
        summary['n_sig_q<0.10_det>50'] = {L: sum(1 for r in brows if r['line'] == L and r['q_BH'] < 0.10 and r['percent_detected'] > 50)
                                          for L in LINES}
    # per-map table (map-level, no spectra)
    write_csv(out / 'per_map_alignment.csv', [
        {'map_id': m['id'], 'line': m['line'], 'condition': m['cond'], 'session_txt': m['session'],
         'organoid_cluster_pixels': m['n_org'], 'map_pixels': m['n_pix'],
         'fit748_native': m['fit748'].get('cen'), 'fit1127_native': m['fit1127'].get('cen'),
         'align_scale': m.get('align_scale'), 'align_offset': m.get('align_offset'),
         'align_fit_at_bound': m.get('align_at_bound'),
         'ps3054_ratio': m['ps3054'], 'ps620_height': m['ps620'],
         'pos1003_after_alignment_grid': c['pos_1003'], 'pos748_after_alignment_grid': c['pos_748'],
         'pos1127_after_alignment_grid': c['pos_1127']} for m, c in zip(maps, chk)])
    (out / 'summary.json').write_text(json.dumps(summary, indent=1, default=float))
    print(json.dumps({k: summary[k] for k in ('n_maps', 'design', 'ncomp95', 'bh_sig_cancer_normal_q<0.05',
                                              'bh_sig_between_lines_q<0.05')}, default=float))


if __name__ == '__main__':
    main()
