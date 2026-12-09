"""
Statistics.

Rank-based throughout, because group sizes are small (as few as three) and
no distributional assumption is defensible at that size.

A note on p-value floors. With n_a against n_b observations the smallest
two-sided Mann-Whitney p value attainable is fixed by the group sizes alone:
3 vs 4 can never go below 0.057, 3 vs 3 below 0.10. A result sitting at that
floor means the groups do not overlap at all, which is the strongest evidence
the design can produce - and no stronger. `smallest_attainable_p` returns it
so the floor can be stated rather than implied.
"""
import numpy as np
from scipy.stats import mannwhitneyu, kruskal, spearmanr
from math import comb

import config as cfg


def cliffs_delta(a, b):
    """Rank-based effect size in [-1, +1]. +-1 means no overlap at all."""
    a = np.asarray([v for v in a if np.isfinite(v)], float)
    b = np.asarray([v for v in b if np.isfinite(v)], float)
    if a.size == 0 or b.size == 0:
        return np.nan
    greater = sum(x > y for x in a for y in b)
    lesser = sum(x < y for x in a for y in b)
    return (greater - lesser) / (a.size * b.size)


def mann_whitney(a, b):
    a = np.asarray([v for v in a if np.isfinite(v)], float)
    b = np.asarray([v for v in b if np.isfinite(v)], float)
    if a.size < 2 or b.size < 2:
        return np.nan
    try:
        return float(mannwhitneyu(a, b, alternative='two-sided')[1])
    except ValueError:
        return np.nan


def smallest_attainable_p(n_a, n_b):
    """The p-value floor imposed by the group sizes alone."""
    if n_a < 1 or n_b < 1:
        return np.nan
    return min(1.0, 2.0 / comb(n_a + n_b, n_a))


def benjamini_hochberg(p_values):
    """BH step-up. Returns q values in the input order.

    At q < 0.10 roughly one in ten reported results is expected to be a false
    positive. That is deliberately permissive for exploratory work and is
    only defensible when effect sizes are reported alongside.
    """
    p = np.asarray(p_values, float)
    n = p.size
    order = np.argsort(p)
    q = np.empty(n)
    running = 1.0
    for rank, idx in enumerate(order[::-1]):
        r = n - rank
        running = min(running, p[idx] * n / r)
        q[idx] = running
    return q


def kruskal_wallis(groups):
    groups = [np.asarray([v for v in g if np.isfinite(v)], float)
              for g in groups]
    groups = [g for g in groups if g.size > 0]
    if len(groups) < 2:
        return np.nan
    try:
        return float(kruskal(*groups)[1])
    except ValueError:
        return np.nan


def spearman(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        return np.nan
    return float(spearmanr(a[ok], b[ok])[0])


def gap_to_scatter(a, b):
    """Separation between the nearest members of two groups, in pooled SDs.

    Reported alongside the effect size because an effect size of 1 with a gap
    near zero means consistent ordering, not discrimination, and should not
    be described as separation.
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.size < 2 or b.size < 2:
        return np.nan
    pooled = np.sqrt(((a.size - 1) * a.var(ddof=1) +
                      (b.size - 1) * b.var(ddof=1)) / (a.size + b.size - 2))
    if pooled <= 0:
        return np.nan
    return float(max(a.min() - b.max(), b.min() - a.max()) / pooled)


# ------------------------------------------------------ confound checks ----
def session_confound(values, line_mask, condition, group, verbose=True):
    """Separate the condition contrast from the acquisition-session contrast.

    For a line whose cancer and normal spectra were not all measured
    together, recompute the condition contrast WITHIN the one shared session,
    and the session contrast WITHIN one condition. A measure is informative
    about condition only if the first survives and the second does not.
    """
    cancer = line_mask & (condition == 'cancer')
    normal = line_mask & (condition == 'normal')
    normal_groups = set(np.asarray(group)[normal])
    shared = cancer & np.isin(group, list(normal_groups))
    other = cancer & ~np.isin(group, list(normal_groups))

    out = dict(n_cancer_shared=int(shared.sum()), n_cancer_other=int(other.sum()),
               n_normal=int(normal.sum()))
    out['delta_all'] = cliffs_delta(values[cancer], values[normal])
    out['p_all'] = mann_whitney(values[cancer], values[normal])
    if shared.sum() >= 2 and normal.sum() >= 2:
        out['delta_within_session'] = cliffs_delta(values[shared], values[normal])
        out['p_within_session'] = mann_whitney(values[shared], values[normal])
        out['p_floor_within_session'] = smallest_attainable_p(
            int(shared.sum()), int(normal.sum()))
    if shared.sum() >= 2 and other.sum() >= 2:
        out['delta_between_sessions'] = cliffs_delta(values[shared], values[other])
    if verbose:
        print(f'    all cancer vs normal        delta {out["delta_all"]:+.2f}')
        if 'delta_within_session' in out:
            print(f'    within the shared session   delta '
                  f'{out["delta_within_session"]:+.2f} '
                  f'(n={out["n_cancer_shared"]} vs {out["n_normal"]}, '
                  f'p floor {out["p_floor_within_session"]:.4f})')
        if 'delta_between_sessions' in out:
            print(f'    cancer sessions vs each other delta '
                  f'{out["delta_between_sessions"]:+.2f} (should be small)')
    return out
