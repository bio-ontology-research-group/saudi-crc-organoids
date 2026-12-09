"""
Stage two: PCA, Voigt band fitting, statistics, figures.

Run:  python3 run_stage2.py     (after run_stage1.py)

Writes to OUT_DIR:
    Table1_PCA.csv          components with effect sizes, q values, substrate rho
    voigt_band_table.csv    every band, per line
    FigA_scree.pdf  FigB_loadings.pdf  FigC_mean_spectra.pdf  FigD_scores.pdf
    fitpanels_<line>.pdf
"""
import csv
import json
import numpy as np

import config as cfg
import stats
import pca
import voigt
import figures


def main():
    matrix = np.load(cfg.OUT_DIR + 'spectra_matrix.npy')
    blank = np.load(cfg.OUT_DIR + 'blank.npy')
    names = json.load(open(cfg.OUT_DIR + 'spectra_names.json'))
    meta = json.load(open(cfg.OUT_DIR + 'spectra_meta.json'))
    line = np.array([meta[n][0] for n in names])
    condition = np.array([meta[n][1] for n in names])
    group = np.array([meta[n][2] for n in names])

    print('=' * 72)
    print('5. PRINCIPAL COMPONENT ANALYSIS')
    print('=' * 72)
    residual, amount, axis, deflated = pca.deflate(matrix, blank)
    scores, loadings, variance = pca.decompose(residual)
    n_keep = pca.n_components_for(variance)
    centred = deflated - deflated.mean(0)
    print(f'  polystyrene axis carried '
          f'{100 * np.sum(amount ** 2) / np.sum(centred ** 2):.1f}% of the '
          f'centred variance')
    print(f'  its amount by condition: p '
          f'{stats.mann_whitney(amount[condition == "cancer"], amount[condition == "normal"]):.4f}'
          f'   (the dish/condition confound is broken when this is not small)')
    print(f'  slowly varying fraction of PC1 loading: '
          f'{pca.smooth_fraction(loadings[0]):.2f} '
          f'(near zero means the polynomial deflation worked)')
    print(f'  {n_keep} components reach {cfg.PCA_VARIANCE_TARGET:.0f}% of variance')

    rows = pca.component_table(scores, loadings, variance, amount, line,
                               condition, n_components=n_keep)
    with open(cfg.OUT_DIR + 'Table1_PCA.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f'\n  {"comp":>6}{"var%":>7}{"c vs n":>9}{"q":>8}{"line q":>9}'
          f'{"rho PS":>9}   principal bands')
    for r in rows[:cfg.PCA_MAX_COMPONENTS_REPORTED]:
        print(f'  {r["component"]:>6}{r["variance_percent"]:7.1f}'
              f'{r["cliffs_delta_cancer_vs_normal"]:>9}'
              f'{r["q_BH_cancer_vs_normal"]:>8}{r["q_BH_between_lines"]:>9}'
              f'{r["spearman_rho_with_residual_polystyrene"]:>9}   '
              f'{r["principal_bands_cm-1"]}')

    print()
    print('=' * 72)
    print('6. CONFOUND CHECK: CRC10, WHERE CONDITION AND SESSION OVERLAP')
    print('=' * 72)
    for k in range(min(4, scores.shape[1])):
        print(f'  PC{k + 1}:')
        stats.session_confound(scores[:, k], line == 'CRC10', condition, group)

    print()
    print('=' * 72)
    print('7. VOIGT BAND FITTING')
    print('=' * 72)
    print(f'  {len(cfg.VOIGT_WINDOWS)} windows, '
          f'{sum(len(w[3]) for w in cfg.VOIGT_WINDOWS)} components, '
          f'{matrix.shape[0]} spectra')
    values, positions, sn, rms = voigt.fit_all(matrix)
    keys, labels = voigt.component_keys()

    print('\n  residual per window, as % of the window intensity range:')
    for label in rms:
        median = 100 * np.nanmedian(rms[label])
        flag = '   <-- investigate' if median > 5 else ''
        print(f'    {label:>12}: {median:5.2f}%{flag}')

    band_rows = []
    for name in cfg.LINES:
        cancer = (line == name) & (condition == 'cancer')
        normal = (line == name) & (condition == 'normal')
        deltas, ps = [], []
        for key in keys:
            a, b = values[key][cancer], values[key][normal]
            if np.isfinite(a).sum() < 3 or np.isfinite(b).sum() < 2:
                deltas.append(np.nan)
                ps.append(1.0)
                continue
            deltas.append(stats.cliffs_delta(a, b))
            ps.append(stats.mann_whitney(a, b))
        qs = stats.benjamini_hochberg(ps)
        for key, d, p, q in zip(keys, deltas, ps, qs):
            a, b = values[key][cancer], values[key][normal]
            median_normal = np.nanmedian(b)
            band_rows.append(dict(
                line=name, window=key[0], band_nominal=key[1],
                assignment=labels[key],
                measure='area' if key[1] in cfg.VOIGT_AREA_BANDS else 'height',
                fitted_position_median=f'{np.nanmedian(positions[key][line == name]):.1f}',
                cancer_median=f'{np.nanmedian(a):.3e}',
                normal_median=f'{median_normal:.3e}',
                ratio_cancer_over_normal=(f'{np.nanmedian(a) / median_normal:.2f}'
                                          if median_normal > 0 else ''),
                cliffs_delta=f'{d:+.2f}' if np.isfinite(d) else '',
                p=f'{p:.4f}', q_BH=f'{q:.3f}',
                percent_detected_SN_gt3=
                    f'{voigt.detection_percent(sn[key], line == name):.0f}'))
    with open(cfg.OUT_DIR + 'voigt_band_table.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(band_rows[0].keys()))
        w.writeheader()
        w.writerows(band_rows)

    print(f'\n  bands at q < {cfg.FDR_Q} and detected in over '
          f'{cfg.VOIGT_MIN_DETECTION_PERCENT:.0f}% of spectra:')
    print(f'  {"line":>7}{"band":>6}{"pos":>8}{"meas":>7}{"ratio":>7}'
          f'{"delta":>7}{"q":>7}{"det%":>6}  assignment')
    for r in band_rows:
        if (r['q_BH'] and float(r['q_BH']) < cfg.FDR_Q
                and float(r['percent_detected_SN_gt3'])
                > cfg.VOIGT_MIN_DETECTION_PERCENT):
            print(f'  {r["line"]:>7}{r["band_nominal"]:>6}'
                  f'{r["fitted_position_median"]:>8}{r["measure"]:>7}'
                  f'{r["ratio_cancer_over_normal"]:>7}{r["cliffs_delta"]:>7}'
                  f'{r["q_BH"]:>7}{r["percent_detected_SN_gt3"]:>6}  '
                  f'{r["assignment"]}')

    print()
    print('=' * 72)
    print('8. FIGURES')
    print('=' * 72)
    figures.scree(variance, cfg.OUT_DIR + 'FigA_scree.pdf')
    figures.loadings(loadings, variance, cfg.OUT_DIR + 'FigB_loadings.pdf')
    figures.mean_spectra(matrix, line, condition,
                         cfg.OUT_DIR + 'FigC_mean_spectra.pdf')
    figures.score_plots(scores, variance, amount, line, condition,
                        cfg.OUT_DIR + 'FigD_scores.pdf')
    written = figures.fit_panels(matrix, line, condition,
                                 cfg.OUT_DIR + 'fitpanels_{line}.pdf')
    print(f'  written FigA-FigD and {len(written)} fit-panel PDFs')
    print(f'\nwritten to {cfg.OUT_DIR}')


if __name__ == '__main__':
    main()
