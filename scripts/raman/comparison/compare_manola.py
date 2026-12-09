#!/usr/bin/env python3
"""Compare the outputs of Manola's 27 Oct pipeline with what she reported.

Reported values come from
  * her 18 Oct preliminary manuscript ('Final 3 paper'): Table 1 and Table 2
    (../manola_table1_parsed.csv, ../manola_table2_parsed.csv) and the numbers
    quoted in its Methods and Results text (TEXT_CLAIMS below);
  * her 19 Oct Table S of spectra used (from-manola/2026-10-19/Table_S_spectra_used.csv);
  * her 27 Oct xlsx sheets 2 and 3 (processed matrix and processing log).

Cell classes (written to the CSVs):
  exact    equal at the precision she printed (her value is rounded the same way);
  close    within tolerance: position +-2 cm-1; ratio within a factor 1.25;
           Cliff's delta +-0.15; variance +-1 pp; Spearman rho +-0.15;
           p and q on the same side of the threshold (0.05 Table 1, 0.10 Table 2);
           medians within a factor 1.25; detection +-15 pp;
  differs  otherwise.
PC signs are arbitrary in an SVD, so each of our PCs is flipped where that
makes its principal-band signs agree with hers (the flip is reported).

Writes compare_summary.json, table1_vs_manola_<run>.csv, table2_vs_manola_<run>.csv
for each run in RUNS, stage1_vs_manola.csv (run_rawblank) and
stage1_vs_manola_normdelivered.csv (run_normdelivered, her code unmodified with
the 'Norm_' blank of 1 Nov; skipped if that run is absent), and
stage1_rawblank_vs_normdelivered.csv (dish amount per spectrum in both runs).
"""
import csv
import hashlib
import json
import re
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PIPE = ROOT / 'from-manola/2026-10-27/pipeline/raman_paper_pipeline'
ZIP = ROOT / 'from-manola/2026-10-27/raman_paper_pipeline.zip'
RUNS = ('run_rawblank', 'run_hermatrix', 'run_normdelivered')
STAGE1_CSV = {'run_rawblank': 'stage1_vs_manola.csv',
              'run_normdelivered': 'stage1_vs_manola_normdelivered.csv'}
LINES = ('CRC10', 'CRC13', 'CRC14', 'CRC15')

TEXT_CLAIMS = {
    # Methods / Results of the 18 Oct document
    'blank_calibration_rms_cm-1': 0.50,
    'dish_removed_median_percent': 1.2,
    'dish_removed_max_percent': 39.6,
    'residual_ps_share_of_centred_variance_percent': 1.6,
    'ps_amount_cancer_vs_normal_p_after': 0.35,
    'ps_amount_cancer_vs_normal_p_before': 0.0002,
    'phe1003_after_alignment_median': 1003.22,
    'phe1003_after_alignment_iqr': 0.43,
    'phe1003_after_alignment_n': 62,
    'phe_height_reference_x1e-3': 1.65,
    'n_components_95': 17,
    'window_residual_min_percent_amideI': 0.92,
    'window_residual_max_percent_586_656': 6.85,
    'windows_below_4_percent': 11,
    'n_significant_measures': 52,
    'n_significant_by_line': {'CRC15': 25, 'CRC10': 18, 'CRC14': 7, 'CRC13': 2},
    'raised_reduced_by_line': {'CRC15': [10, 15], 'CRC10': [5, 13], 'CRC14': [2, 5]},
    'per_line_component': {'CRC10': ['PC2', 0.94, 0.0017], 'CRC13': ['PC10', 0.97, 0.0001],
                           'CRC14': ['PC4', 1.00, 0.0029], 'CRC15': ['PC1', 0.99, 0.0001]},
    'amide_I_percent_alpha_beta_coil': {
        'CRC15 normal': [49.4, 48.5, 2.1], 'CRC15 cancer': [23.4, 53.3, 23.3],
        'CRC10 normal alpha,coil': [31.1, None, 12.5], 'CRC10 cancer alpha,coil': [26.4, None, 13.6],
        'CRC14 normal': [24.4, 69.5, None], 'CRC14 cancer': [30.1, 57.5, None],
        'CRC13 normal coil': [None, None, 23.6], 'CRC13 cancer coil': [None, None, 7.5]},
    'ester_1726': {'CRC10': [1728.6, 0.27, 0.032, 90], 'CRC15': [1724.2, 0.31, 0.014, 55]},
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def num(x):
    try:
        return float(str(x).replace('<', '').replace('+', '').strip())
    except ValueError:
        return float('nan')


def decimals(s):
    s = str(s).strip()
    if 'e' in s.lower():
        mant = s.lower().split('e')[0]
        return ('sig', len(mant.replace('-', '').replace('.', '').lstrip('0')) or 1)
    return ('dp', len(s.split('.')[1]) if '.' in s else 0)


def same_printed(ours, hers_str):
    """True if `ours` rounds to Manola's printed value at her precision."""
    h = num(hers_str)
    if not np.isfinite(h) or not np.isfinite(ours):
        return False
    kind, n = decimals(hers_str)
    if kind == 'dp':
        return abs(round(ours, n) - h) < 10 ** (-n) / 2 + 1e-12
    return float('%.*e' % (n - 1, ours)) == float('%.*e' % (n - 1, h))


def classify(ours, hers_str, kind, thr=None):
    if same_printed(ours, hers_str):
        return 'exact'
    h = num(hers_str)
    if not (np.isfinite(h) and np.isfinite(ours)):
        return 'differs'
    if kind == 'abs':
        ok = abs(ours - h) <= thr
    elif kind == 'factor':
        ok = h > 0 and ours > 0 and max(ours / h, h / ours) <= thr
    elif kind == 'side':
        ok = (ours < thr) == (h < thr)
    else:
        raise ValueError(kind)
    return 'close' if ok else 'differs'


def bands(s):
    return [(int(p), 1 if g == '+' else -1) for p, g in re.findall(r'(\d+)\(([+-])\)', s)]


def pc_flip(ours, hers, tol=6):
    score = 0
    for p, g in bands(hers):
        for q, h in bands(ours):
            if abs(p - q) <= tol:
                score += g * h
                break
    return -1 if score < 0 else 1


# ---------------------------------------------------------------- stage 1 ----
def stage1(run):
    out = HERE / run / 'out'
    names = json.load(open(out / 'spectra_names.json'))
    M = np.load(out / 'spectra_matrix.npy')
    z = np.load(HERE / 'inputs' / 'her_processed_matrix.npz')
    hn = [str(n) for n in z['names']]
    H = z['matrix'][[hn.index(n) for n in names]]
    log = {r['file']: r for r in csv.DictReader(open(out / 'processing_log.csv'))}
    her = {r['file']: r for r in csv.DictReader(open(HERE / 'inputs' / 'her_metadata.csv'))}
    ts = {r['file']: r for r in csv.DictReader(open(ROOT / 'from-manola/2026-10-19/Table_S_spectra_used.csv'))}
    rows = []
    for i, n in enumerate(names):
        a, b, t = log[n], her[n], ts[n]
        d = np.abs(M[i] - H[i])
        rows.append({
            'file': n, 'line': a['line'], 'condition': a['condition'],
            'matrix_max_abs_diff': '%.3g' % d.max(),
            'matrix_max_rel_diff': '%.3g' % (d.max() / H[i].max()),
            'matrix_pearson_r': '%.7f' % np.corrcoef(M[i], H[i])[0, 1],
            'dish_percent_ours': a['amount_percent'], 'dish_percent_xlsx': b['dish_percent_of_blank'],
            'dish_percent_tableS': t['dish_percent_of_blank'],
            'shape_r_before_ours': a['shape_r_before'], 'shape_r_before_xlsx': b['shape_r_before'],
            'shape_r_after_ours': a['shape_r_after'], 'shape_r_after_xlsx': b['shape_r_after'],
            'features_ours': a['features_removed'], 'features_xlsx': b['substrate_bands_removed'],
            'features_tableS': t['substrate_bands_removed_cm-1'],
            'group_ours': a['acquisition_group'], 'group_xlsx': b['acquisition_group'],
            'group_tableS': t['acquisition_group']})
    with open(HERE / STAGE1_CSV[run], 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    eq = lambda k1, k2: sum(1 for r in rows if num(r[k1]) == num(r[k2]))
    eqs = lambda k1, k2: sum(1 for r in rows if r[k1] == r[k2])
    # acquisition groups: same partition?
    part = lambda k: sorted(sorted(r['file'] for r in rows if r[k] == g) for g in {r[k] for r in rows})
    rel = np.array([num(r['matrix_max_rel_diff']) for r in rows])
    zero_amount = [r for r in rows if num(r['dish_percent_ours']) == 0]
    same_amount = [r for r in rows if num(r['dish_percent_ours']) == num(r['dish_percent_xlsx'])]
    off = [r for r in rows if num(r['dish_percent_ours']) != num(r['dish_percent_xlsx'])]
    return {
        'n': len(rows),
        'matrix_max_abs_diff': float(max(num(r['matrix_max_abs_diff']) for r in rows)),
        'matrix_max_rel_diff_max_median': [float(rel.max()), float(np.median(rel))],
        'matrix_min_pearson_r': float(min(num(r['matrix_pearson_r']) for r in rows)),
        'n_spectra_identical_rel_lt_1e-6': int((rel < 1e-6).sum()),
        'n_zero_dish_ours': len(zero_amount),
        'zero_dish_max_rel_diff': float(max(num(r['matrix_max_rel_diff']) for r in zero_amount)),
        'same_dish_amount_max_rel_diff': float(max(num(r['matrix_max_rel_diff']) for r in same_amount)),
        'dish_amount_equal_xlsx': eq('dish_percent_ours', 'dish_percent_xlsx'),
        'dish_amount_equal_tableS': eq('dish_percent_ours', 'dish_percent_tableS'),
        'xlsx_equal_tableS_dish': eq('dish_percent_xlsx', 'dish_percent_tableS'),
        'dish_amount_differences_ours_minus_xlsx': sorted({round(num(r['dish_percent_ours']) - num(r['dish_percent_xlsx']), 1) for r in off}),
        'dish_amount_differs_files': [r['file'] for r in off],
        'shape_r_before_equal': eq('shape_r_before_ours', 'shape_r_before_xlsx'),
        'shape_r_after_equal': eq('shape_r_after_ours', 'shape_r_after_xlsx'),
        'features_equal_xlsx': eqs('features_ours', 'features_xlsx'),
        'features_equal_tableS': sum(1 for r in rows if r['features_ours'] == r['features_tableS'].replace(' ', '')),
        'acquisition_groups_equal_xlsx': eqs('group_ours', 'group_xlsx'),
        'acquisition_partition_equal_tableS': part('group_ours') == part('group_tableS'),
        'n_acquisition_groups': len({r['group_ours'] for r in rows}),
    }


# ---------------------------------------------------------------- table 1 ----
def table1(run):
    hers = list(csv.DictReader(open(HERE.parent / 'manola_table1_parsed.csv')))
    ours = {r['component']: r for r in csv.DictReader(open(HERE / run / 'out' / 'Table1_PCA.csv'))}
    rows, counts = [], {}
    for h in hers:
        o = ours.get(h['component'])
        if o is None:
            continue
        f = pc_flip(o['principal_bands_cm-1'], h['principal_bands_cm-1'])
        cells = {
            'variance_percent': classify(num(o['variance_percent']), h['variance_percent'], 'abs', 1.0),
            'cumulative_percent': classify(num(o['cumulative_percent']), h['cumulative_percent'], 'abs', 1.0),
            'cliffs_delta_cancer_vs_normal': classify(f * num(o['cliffs_delta_cancer_vs_normal']), h['cliffs_delta_cancer_vs_normal'], 'abs', 0.15),
            'p_cancer_vs_normal': classify(num(o['p_cancer_vs_normal']), h['p_cancer_vs_normal'], 'side', 0.05),
            'q_BH_cancer_vs_normal': classify(num(o['q_BH_cancer_vs_normal']), h['q_BH_cancer_vs_normal'], 'side', 0.05),
            'p_between_lines': classify(num(o['p_between_lines']), h['p_between_lines'], 'side', 0.05),
            'q_BH_between_lines': classify(num(o['q_BH_between_lines']), h['q_BH_between_lines'], 'side', 0.05),
            'spearman_rho_with_residual_polystyrene': classify(f * num(o['spearman_rho_with_residual_polystyrene']), h['spearman_rho_with_residual_polystyrene'], 'abs', 0.15),
        }
        hb, ob = bands(h['principal_bands_cm-1']), bands(o['principal_bands_cm-1'])
        same_bands = sum(1 for p, g in hb if any(abs(p - q) <= 2 and g == f * s for q, s in ob))
        cells['principal_bands_cm-1'] = 'exact' if same_bands == len(hb) == len(ob) else ('close' if same_bands >= 4 else 'differs')
        row = {'component': h['component'], 'sign_flip': f}
        for k, c in cells.items():
            row[k + '_hers'] = h[k]
            row[k + '_ours'] = o[k]
            row[k + '_class'] = c
            counts[c] = counts.get(c, 0) + 1
        rows.append(row)
    sig = lambda tab, key: [r['component'] for r in tab if num(r[key]) < 0.05]
    ours_l = list(ours.values())
    return rows, {'cells': counts, 'n_cells': sum(counts.values()),
                  'n_components_ours': len(ours_l),
                  'q<0.05_cancer_normal_ours': sig(ours_l, 'q_BH_cancer_vs_normal'),
                  'q<0.05_cancer_normal_hers': sig(hers, 'q_BH_cancer_vs_normal'),
                  'q<0.05_between_lines_ours': sig(ours_l, 'q_BH_between_lines'),
                  'q<0.05_between_lines_hers': sig(hers, 'q_BH_between_lines')}


# ---------------------------------------------------------------- table 2 ----
T2_CELLS = (('fitted_position_median', 'abs', 2.0), ('cancer_median', 'factor', 1.25),
            ('normal_median', 'factor', 1.25), ('ratio_cancer_over_normal', 'factor', 1.25),
            ('cliffs_delta', 'abs', 0.15), ('p', 'side', 0.10), ('q_BH', 'side', 0.10),
            ('percent_detected_SN_gt3', 'abs', 15.0))


def table2(run):
    hers = {(r['line'], r['band_nominal']): r for r in csv.DictReader(open(HERE.parent / 'manola_table2_parsed.csv'))}
    ours = {(r['line'], r['band_nominal']): r for r in csv.DictReader(open(HERE / run / 'out' / 'voigt_band_table.csv'))}
    rows, counts, per_line = [], {}, {}
    for key, h in hers.items():
        o = ours[key]
        row = {'line': key[0], 'band_nominal': key[1], 'assignment': h['assignment']}
        for col, kind, thr in T2_CELLS:
            c = classify(num(o[col]), h[col], kind, thr)
            row[col + '_hers'], row[col + '_ours'], row[col + '_class'] = h[col], o[col], c
            counts[c] = counts.get(c, 0) + 1
            per_line.setdefault(key[0], {}).setdefault(c, 0)
            per_line[key[0]][c] += 1
        sh = num(h['q_BH']) < 0.10 and num(h['percent_detected_SN_gt3']) > 50
        so = num(o['q_BH']) < 0.10 and num(o['percent_detected_SN_gt3']) > 50
        row['significant_hers'], row['significant_ours'] = sh, so
        rows.append(row)
    sig = {}
    for L in LINES:
        rr = [r for r in rows if r['line'] == L]
        so = [r for r in rr if r['significant_ours']]
        sig[L] = {'hers': sum(r['significant_hers'] for r in rr), 'ours': len(so),
                  'both': sum(r['significant_hers'] and r['significant_ours'] for r in rr),
                  'ours_raised_reduced': [sum(num(r['cliffs_delta_ours']) > 0 for r in so),
                                          sum(num(r['cliffs_delta_ours']) < 0 for r in so)],
                  'only_hers': [r['band_nominal'] for r in rr if r['significant_hers'] and not r['significant_ours']],
                  'only_ours': [r['band_nominal'] for r in rr if r['significant_ours'] and not r['significant_hers']]}
    # Amide I fractions: fraction of the summed MEDIAN areas, the construction that reproduces her text
    am = {}
    for L in LINES:
        for cond, col in (('normal', 'normal_median'), ('cancer', 'cancer_median')):
            v = [num(ours[(L, b)][col]) for b in ('1654', '1668', '1689')]
            vh = [num(hers[(L, b)][col]) for b in ('1654', '1668', '1689')]
            am['%s %s' % (L, cond)] = {'ours': [round(100 * x / sum(v), 1) for x in v],
                                       'from_her_table2': [round(100 * x / sum(vh), 1) for x in vh]}
    return rows, {'cells': counts, 'n_cells': sum(counts.values()), 'by_line': per_line,
                  'significant': sig, 'n_significant_total_ours': sum(s['ours'] for s in sig.values()),
                  'amide_I_percent_alpha_beta_coil_from_summed_medians': am}


def log_numbers(run):
    """Numbers her code prints, for the Methods/Results claims."""
    out = {}
    f1 = HERE / 'logs' / ('%s_stage1.log' % run.replace('run_', ''))
    s1 = f1.read_text() if f1.exists() else ''
    s2 = (HERE / 'logs' / ('%s_stage2.log' % run.replace('run_', ''))).read_text()
    m = re.search(r'calibration rms ([\d.]+)', s1)
    if m:
        out['blank_calibration_rms_cm-1'] = float(m.group(1))
    m = re.search(r'substrate removed: median ([\d.]+)%, range ([\d.]+)-([\d.]+)%', s1)
    if m:
        out['dish_removed_median_min_max_percent'] = [float(g) for g in m.groups()]
    m = re.search(r'fitted ([\d.]+) cm-1 \(error ([+-][\d.]+)\), IQR ([\d.]+), n = (\d+)', s1)
    if m:
        out['phe1003_after_alignment_median_error_iqr_n'] = [float(m.group(1)), float(m.group(2)), float(m.group(3)), int(m.group(4))]
    m = re.search(r'reference value ([\d.e+-]+)\n\s+median before ([\d.e+-]+), after ([\d.e+-]+)', s1)
    if m:
        out['phe_height_reference_median_before_after'] = [float(g) for g in m.groups()]
    m = re.search(r'polystyrene axis carried ([\d.]+)%', s2)
    out['residual_ps_share_percent'] = float(m.group(1))
    m = re.search(r'its amount by condition: p ([\d.]+)', s2)
    out['ps_amount_cancer_vs_normal_p'] = float(m.group(1))
    out['n_components_95'] = int(re.search(r'(\d+) components reach', s2).group(1))
    res = dict(re.findall(r'^\s+([\d]+-[\d]+):\s+([\d.]+)%', s2, re.M))
    out['window_residual_percent'] = {k: float(v) for k, v in res.items()}
    out['windows_below_4_percent'] = sum(float(v) < 4 for v in res.values())
    pl = re.findall(r'^\s+(CRC\d+)\s+PC(\d+) / PC(\d+)\s+([+-][\d.]+)\s+([\d.]+)\s+([+-][\d.]+)\s+([\d.]+)', s2, re.M)
    out['per_line_components'] = {L: {'x': ['PC' + a, float(d1), float(p1)], 'y': ['PC' + b, float(d2), float(p2)]}
                                  for L, a, b, d1, p1, d2, p2 in pl}
    sc = re.findall(r'PC(\d+):\n\s+all cancer vs normal\s+delta ([+-][\d.]+)\n\s+within the shared session\s+delta ([+-][\d.]+).*\n\s+cancer sessions vs each other delta ([+-][\d.]+)', s2)
    out['crc10_session_check_delta_all_within_between'] = {'PC' + k: [float(a), float(b), float(c)] for k, a, b, c in sc}
    return out


def integrity():
    """The delivered zip and the committed extracted folder hold the same code."""
    out = {}
    with zipfile.ZipFile(ZIP) as z:
        for n in z.namelist():
            if n.endswith('/'):
                continue
            p = PIPE / Path(n).name
            out[Path(n).name] = (p.exists() and hashlib.sha256(z.read(n)).hexdigest() == sha(p))
    return {'files_in_zip': len(out), 'identical_to_extracted': sum(out.values()),
            'mismatched': [k for k, v in out.items() if not v]}


def stage1_two_runs(a='run_rawblank', b='run_normdelivered'):
    """Per-spectrum dish amount and matrix difference between two stage-1 runs."""
    ra = {r['file']: r for r in csv.DictReader(open(HERE / a / 'out' / 'processing_log.csv'))}
    rb = {r['file']: r for r in csv.DictReader(open(HERE / b / 'out' / 'processing_log.csv'))}
    her = {r['file']: r for r in csv.DictReader(open(HERE / 'inputs' / 'her_metadata.csv'))}
    na = json.load(open(HERE / a / 'out' / 'spectra_names.json'))
    nb = json.load(open(HERE / b / 'out' / 'spectra_names.json'))
    Ma, Mb = np.load(HERE / a / 'out' / 'spectra_matrix.npy'), np.load(HERE / b / 'out' / 'spectra_matrix.npy')
    rows = []
    for n in na:
        d = np.abs(Ma[na.index(n)] - Mb[nb.index(n)])
        rows.append({'file': n, 'line': ra[n]['line'], 'condition': ra[n]['condition'],
                     'dish_percent_' + a: ra[n]['amount_percent'], 'dish_percent_' + b: rb[n]['amount_percent'],
                     'dish_percent_xlsx': her[n]['dish_percent_of_blank'],
                     'matrix_max_rel_diff': '%.3g' % (d.max() / Ma[na.index(n)].max())})
    with open(HERE / 'stage1_rawblank_vs_normdelivered.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    ka, kb = 'dish_percent_' + a, 'dish_percent_' + b
    return {'n_same_amount': sum(num(r[ka]) == num(r[kb]) for r in rows),
            'changed_amount': {r['file']: [r[ka], r[kb], r['dish_percent_xlsx']] for r in rows if num(r[ka]) != num(r[kb])},
            'matrix_max_rel_diff_max_median': [float(max(num(r['matrix_max_rel_diff']) for r in rows)),
                                               float(np.median([num(r['matrix_max_rel_diff']) for r in rows]))]}


def main():
    summary = {'integrity': integrity(), 'text_claims': TEXT_CLAIMS,
               'stage1_vs_xlsx_and_tableS': stage1('run_rawblank')}
    runs = [r for r in RUNS if (HERE / r / 'out' / 'Table1_PCA.csv').exists()]
    if 'run_normdelivered' in runs:
        summary['stage1_vs_xlsx_and_tableS_normdelivered'] = stage1('run_normdelivered')
        summary['stage1_rawblank_vs_normdelivered'] = stage1_two_runs()
    for run in runs:
        t1, s1 = table1(run)
        t2, s2 = table2(run)
        summary[run] = {'table1': s1, 'table2': s2, 'printed': log_numbers(run)}
        for name, rows in (('table1', t1), ('table2', t2)):
            with open(HERE / ('%s_vs_manola_%s.csv' % (name, run.replace('run_', ''))), 'w', newline='') as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
    (HERE / 'compare_summary.json').write_text(json.dumps(summary, indent=1))
    for run in runs:
        print(run, 'Table 1', summary[run]['table1']['cells'], '| Table 2', summary[run]['table2']['cells'])
    for k in ('stage1_vs_xlsx_and_tableS', 'stage1_vs_xlsx_and_tableS_normdelivered'):
        if k in summary:
            print(k, {a: v for a, v in summary[k].items() if a != 'dish_amount_differs_files'})


if __name__ == '__main__':
    main()
