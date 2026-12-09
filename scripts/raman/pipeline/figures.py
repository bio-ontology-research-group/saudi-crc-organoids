"""
Manuscript figures, each as a separate PDF.

Conventions: one sans-serif face at 12 pt, a navy / teal / slate palette with
red reserved for warnings, no brown or green, type 42 (editable) fonts.

Group spectra are shown as MEAN with a standard-deviation band, not median.
The median conceals a single aberrant spectrum, which is exactly what you
need to see when judging a group.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import config as cfg
import pca
import stats

NAVY, TEAL, SLATE = '#1f3864', '#1f6f78', '#5a6b7d'
GREY, RED = '#9aa5b1', '#b3252c'

plt.rcParams.update({
    'font.family': 'Liberation Sans', 'font.size': 12, 'pdf.fonttype': 42,
    'axes.linewidth': 0.8, 'axes.labelsize': 12, 'xtick.labelsize': 12,
    'ytick.labelsize': 12, 'legend.fontsize': 12})

MARKER_BANDS = [748, 784, 1003, 1128, 1250, 1314, 1450, 1586, 1655]


def scree(variance, path, n=15):
    fig, ax = plt.subplots(figsize=(7.0, 4.8))
    ax.bar(np.arange(1, n + 1), variance[:n], color=NAVY, width=0.62,
           label='individual')
    ax2 = ax.twinx()
    ax2.plot(np.arange(1, n + 1), np.cumsum(variance[:n]), color=TEAL,
             marker='o', ms=5, lw=1.4, label='cumulative')
    ax2.axhline(cfg.PCA_VARIANCE_TARGET, color=RED, lw=0.9, ls=':')
    ax2.text(n, cfg.PCA_VARIANCE_TARGET + 1, f'{cfg.PCA_VARIANCE_TARGET:.0f}%',
             color=RED, fontsize=11, ha='right', va='bottom')
    ax.set_xlabel('principal component')
    ax.set_ylabel('variance explained (%)')
    ax2.set_ylabel('cumulative variance (%)')
    ax2.set_ylim(0, 102)
    ax.set_xticks(np.arange(1, n + 1))
    ax.spines[['top']].set_visible(False)
    ax2.spines[['top']].set_visible(False)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, frameon=False, loc='center right')
    fig.savefig(path, bbox_inches='tight')
    plt.close(fig)


def loadings(loadings_matrix, variance, path, n=10, grid=None):
    """Loadings with labelled, numeric y axes."""
    grid = cfg.GRID if grid is None else grid
    fig, ax = plt.subplots(5, 2, figsize=(13, 12.5), sharex=True)
    for k, a in enumerate(ax.ravel()[:n]):
        a.plot(grid, loadings_matrix[k], color=NAVY, lw=1.0)
        a.axhline(0, color=GREY, lw=0.5)
        for i in pca.principal_bands(loadings_matrix[k], grid, n=8):
            a.annotate(f'{grid[i]:.0f}', (grid[i], loadings_matrix[k][i]),
                       fontsize=9, color=SLATE, ha='center',
                       va='bottom' if loadings_matrix[k][i] > 0 else 'top')
        a.set_title(f'PC{k + 1}   {variance[k]:.1f}%', fontsize=12, loc='left')
        a.set_xlim(cfg.GRID_START, cfg.GRID[-1])
        lim = 1.15 * np.max(np.abs(loadings_matrix[k]))
        a.set_ylim(-lim, lim)
        a.yaxis.set_major_locator(plt.MaxNLocator(5))
        a.ticklabel_format(axis='y', style='sci', scilimits=(-2, 2),
                           useMathText=True)
        a.spines[['top', 'right']].set_visible(False)
    for a in ax[-1]:
        a.set_xlabel('Raman shift (cm$^{-1}$)')
    for column in (ax[:, 0], ax[:, 1]):
        for a in column:
            a.set_ylabel('loading')
    fig.tight_layout()
    fig.savefig(path, bbox_inches='tight')
    plt.close(fig)


def mean_spectra(matrix, line, condition, path, grid=None):
    grid = cfg.GRID if grid is None else grid
    fig, ax = plt.subplots(2, 2, figsize=(13, 8.5), sharex=True)
    for a, name in zip(ax.ravel(), cfg.LINES):
        for cond, colour in [('cancer', TEAL), ('normal', NAVY)]:
            sel = (line == name) & (condition == cond)
            mu = matrix[sel].mean(0)
            sd = (matrix[sel].std(0, ddof=1) if sel.sum() > 1
                  else np.zeros_like(mu))
            a.fill_between(grid, mu - sd, mu + sd, color=colour, alpha=0.18, lw=0)
            a.plot(grid, mu, color=colour, lw=1.4,
                   label=f'{cond} (n={sel.sum()})')
        for c in MARKER_BANDS:
            a.axvline(c, color=GREY, lw=0.4, ls=':', zorder=0)
        a.set_title(name, fontsize=13, loc='left')
        a.set_yticks([])
        a.set_xlim(cfg.GRID_START, grid[-1])
        a.legend(frameon=False)
        a.spines[['top', 'right', 'left']].set_visible(False)
    for a in ax[-1]:
        a.set_xlabel('Raman shift (cm$^{-1}$)')
    ax[0, 0].set_ylabel('normalised intensity')
    ax[1, 0].set_ylabel('normalised intensity')
    fig.tight_layout()
    fig.savefig(path, bbox_inches='tight')
    plt.close(fig)


def score_plots(scores, variance, amount, line, condition, path, verbose=True):
    """Two best-separating components per line, unrotated."""
    fig, ax = plt.subplots(2, 2, figsize=(11.5, 10))
    chosen = {}
    if verbose:
        print(f'  {"line":>7}{"components":>16}{"delta x":>10}{"p x":>9}'
              f'{"delta y":>10}{"p y":>9}')
    for a, name in zip(ax.ravel(), cfg.LINES):
        mask = line == name
        picks = pca.pick_discriminating_components(scores, amount, mask,
                                                   condition, n=2)
        (k1, d1, p1), (k2, d2, p2) = picks[0], picks[1]
        chosen[name] = (k1, k2)
        if verbose:
            print(f'  {name:>7}{f"PC{k1 + 1} / PC{k2 + 1}":>16}'
                  f'{d1:+10.2f}{p1:9.4f}{d2:+10.2f}{p2:9.4f}')
        for cond, colour, marker in [('cancer', TEAL, 'o'), ('normal', NAVY, 's')]:
            sel = mask & (condition == cond)
            a.scatter(scores[sel, k1], scores[sel, k2], c=colour, marker=marker,
                      s=95, edgecolors='none', label=cond, zorder=3)
        a.axhline(0, color=GREY, lw=0.5, zorder=0)
        a.axvline(0, color=GREY, lw=0.5, zorder=0)
        a.set_xlabel(f'PC{k1 + 1}  ({variance[k1]:.1f}%)')
        a.set_ylabel(f'PC{k2 + 1}  ({variance[k2]:.1f}%)')
        a.set_title(name, fontsize=13, loc='left')
        a.legend(frameon=False)
        a.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, bbox_inches='tight')
    plt.close(fig)
    return chosen


def fit_panels(matrix, line, condition, path_template, grid=None):
    """One page per line: every window, with components, baseline, residual.

    The representative spectrum is the cancer spectrum closest to its group
    median. Laid out 7 x 2 so there is no empty box.
    """
    import voigt
    grid = cfg.GRID if grid is None else grid
    n_windows = len(cfg.VOIGT_WINDOWS)
    rows = (n_windows + 1) // 2
    written = []
    for name in cfg.LINES:
        sel = np.where((line == name) & (condition == 'cancer'))[0]
        median = np.median(matrix[sel], axis=0)
        i = sel[int(np.argmin([np.sum((matrix[j] - median) ** 2) for j in sel]))]

        fig, ax = plt.subplots(rows, 2, figsize=(14, 2.5 * rows))
        for a, (label, lo, hi, components) in zip(ax.ravel(), cfg.VOIGT_WINDOWS):
            params, _, _ = voigt.fit_window(matrix[i], lo, hi, components, grid)
            mask = (grid >= lo) & (grid <= hi)
            x, y = grid[mask], matrix[i][mask]
            a.plot(x, y, color=GREY, lw=0, marker='o', ms=2.8, label='data')
            if params is not None:
                a.plot(x, voigt.window_model(x, *params), color=RED, lw=1.5,
                       label='total fit')
                base = params[-2] + params[-1] * (x - x.mean())
                a.plot(x, base, color=SLATE, lw=0.9, ls='--', label='baseline')
                for k, (centre, _, _, _) in enumerate(components):
                    comp = core_voigt(x, params, k)
                    a.fill_between(x, base, base + comp, color=TEAL, alpha=0.20,
                                   lw=0)
                    a.plot(x, base + comp, color=NAVY, lw=0.8)
                    j = int(np.argmin(abs(x - params[4 * k + 1])))
                    a.annotate(f'{params[4 * k + 1]:.0f}',
                               (params[4 * k + 1], base[j] + params[4 * k]),
                               fontsize=8, color=NAVY, ha='center', va='bottom')
                residual = y - voigt.window_model(x, *params)
                a.plot(x, base - 0.15 * (y.max() - y.min()) + residual,
                       color=SLATE, lw=0.6)
            a.set_title(label, fontsize=10, loc='left')
            a.set_yticks([])
            a.set_xlabel('Raman shift (cm$^{-1}$)')
            a.spines[['top', 'right', 'left']].set_visible(False)
        for a in ax.ravel()[n_windows:]:
            a.set_visible(False)
        ax.ravel()[0].legend(frameon=False, fontsize=9)
        fig.suptitle(f'{name}      thin line under each fit = residual',
                     fontsize=12, y=1.0)
        fig.tight_layout()
        out = path_template.format(line=name)
        fig.savefig(out, bbox_inches='tight')
        plt.close(fig)
        written.append(out)
    return written


def core_voigt(x, params, k):
    import core
    return core.voigt(x, *params[4 * k:4 * k + 4])
