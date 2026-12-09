"""
Principal component analysis with two fixed deflations.

Known non-biological directions are removed BEFORE the decomposition rather
than being left for the algorithm to discover:

  1. the polynomial subspace up to degree 5, QR-orthogonalised. This is
     residual baseline curvature left by the instrument's rolling-circle
     subtraction. Removing it took the slowly varying fraction of the first
     component's loading from 0.43 to 0.00 - without it, the leading
     component is baseline shape rather than band structure.

  2. the substrate blank, processed identically and reduced to a unit
     vector. Its projection becomes a per-spectrum substrate amount, which is
     then reported against every component: a component whose loading
     contains no substrate bands can still track substrate burden
     indirectly, through dilution under area normalisation.

Component rotation is not applied; see PCA_ROTATE in config.py for why.
"""
import numpy as np

import config as cfg
import stats


def polynomial_subspace(grid=None, degree=None):
    """Orthonormal basis for polynomials up to `degree` on the grid."""
    grid = cfg.GRID if grid is None else grid
    degree = cfg.PCA_POLY_DEGREE if degree is None else degree
    basis = np.vstack([grid ** d for d in range(degree + 1)]).T
    q, _ = np.linalg.qr(basis)
    return q


def deflate(matrix, blank, grid=None):
    """Remove the polynomial subspace and the substrate axis.

    Returns (residual, substrate_amount, substrate_axis, deflated_matrix).
    """
    grid = cfg.GRID if grid is None else grid
    q = polynomial_subspace(grid)

    deflated = matrix - (matrix @ q) @ q.T
    deflated = np.vstack([
        v / np.trapezoid(np.clip(v - v.min(), 0, None), grid) for v in deflated])

    axis = blank - (blank @ q) @ q.T
    axis = axis / np.linalg.norm(axis)

    centred = deflated - deflated.mean(0)
    amount = centred @ axis
    residual = centred - np.outer(amount, axis)
    return residual, amount, axis, deflated


def decompose(residual):
    """SVD of the deflated, centred matrix."""
    u, s, vt = np.linalg.svd(residual, full_matrices=False)
    scores = u * s
    variance = 100 * s ** 2 / np.sum(s ** 2)
    return scores, vt, variance


def n_components_for(variance, target=None):
    target = cfg.PCA_VARIANCE_TARGET if target is None else target
    return int(np.argmax(np.cumsum(variance) >= target)) + 1


def principal_bands(loading, grid=None, n=6, separation=26):
    """The n largest-magnitude loading positions, at least `separation` apart."""
    grid = cfg.GRID if grid is None else grid
    chosen = []
    for i in np.argsort(-np.abs(loading)):
        if all(abs(grid[i] - grid[j]) > separation for j in chosen):
            chosen.append(i)
        if len(chosen) == n:
            break
    return chosen


def smooth_fraction(loading, grid=None, degree=None):
    """Fraction of a loading's energy that a degree-5 polynomial explains.

    A diagnostic for residual baseline curvature masquerading as structure.
    After the polynomial deflation this should be near zero.
    """
    grid = cfg.GRID if grid is None else grid
    degree = cfg.PCA_POLY_DEGREE if degree is None else degree
    fit = np.polyval(np.polyfit(grid, loading, degree), grid)
    return float(np.sum(fit ** 2) / np.sum(loading ** 2))


def component_table(scores, loadings, variance, amount, line, condition,
                    n_components=None, grid=None):
    """Per-component effect sizes, p values, q values and substrate rho."""
    grid = cfg.GRID if grid is None else grid
    n_components = (n_components_for(variance) if n_components is None
                    else n_components)
    cancer, normal = condition == 'cancer', condition == 'normal'

    p_condition, p_line = [], []
    for k in range(n_components):
        p_condition.append(stats.mann_whitney(scores[cancer, k], scores[normal, k]))
        p_line.append(stats.kruskal_wallis(
            [scores[line == l, k] for l in cfg.LINES]))
    q_condition = stats.benjamini_hochberg(p_condition)
    q_line = stats.benjamini_hochberg(p_line)

    rows = []
    cumulative = np.cumsum(variance)
    for k in range(n_components):
        bands = '  '.join(
            f"{grid[i]:.0f}({'+' if loadings[k][i] > 0 else '-'})"
            for i in principal_bands(loadings[k], grid))
        rows.append(dict(
            component=f'PC{k + 1}',
            variance_percent=round(float(variance[k]), 1),
            cumulative_percent=round(float(cumulative[k]), 1),
            cliffs_delta_cancer_vs_normal=
                f'{stats.cliffs_delta(scores[cancer, k], scores[normal, k]):+.2f}',
            p_cancer_vs_normal=f'{p_condition[k]:.4f}',
            q_BH_cancer_vs_normal=f'{q_condition[k]:.3f}',
            p_between_lines=f'{p_line[k]:.2e}',
            q_BH_between_lines=f'{q_line[k]:.3f}',
            spearman_rho_with_residual_polystyrene=
                f'{stats.spearman(scores[:, k], amount):+.2f}',
            **{'principal_bands_cm-1': bands}))
    return rows


def pick_discriminating_components(scores, amount, line_mask, condition,
                                   n=2):
    """The components separating cancer from normal best within one line.

    Components associated with the substrate amount are skipped. NOTE these
    components are chosen using the same spectra that then measure the
    separation, so statistics computed on them are descriptive, not
    inferential. Only results on components not selected this way are free
    of that bias.
    """
    cancer = line_mask & (condition == 'cancer')
    normal = line_mask & (condition == 'normal')
    ranked = []
    for k in range(min(cfg.PCA_PICK_FROM_FIRST, scores.shape[1])):
        if abs(stats.spearman(scores[:, k], amount)) > cfg.PCA_MAX_DISH_RHO:
            continue
        d = stats.cliffs_delta(scores[cancer, k], scores[normal, k])
        p = stats.mann_whitney(scores[cancer, k], scores[normal, k])
        ranked.append((abs(d), -p, k, d, p))
    ranked.sort(reverse=True)
    return [(k, d, p) for _, _, k, d, p in ranked[:n]]
