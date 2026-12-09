"""
Stage one: calibration, preprocessing, substrate correction.

Run:  python3 run_stage1.py

Writes to OUT_DIR:
    spectra_matrix.npy      the 94 x 751 processed matrix
    spectra_names.json      row order
    spectra_meta.json       {name: [line, condition, acquisition_group]}
    processing_log.csv      per-spectrum substrate amount and validations
    blank.npy               the calibrated, normalised substrate blank
"""
import glob
import json
import os
import csv
import numpy as np

import config as cfg
import core
import calibrate
import preprocess
import substrate


def main():
    os.makedirs(cfg.OUT_DIR, exist_ok=True)

    print('=' * 72)
    print('1. WAVENUMBER CALIBRATION OF THE SUBSTRATE BLANK')
    print('=' * 72)
    _, _, rms, blank = calibrate.calibrate_blank()

    print()
    print('=' * 72)
    print('2. REFERENCE SPECTRUM')
    print('=' * 72)
    ref_path = calibrate.find_one(cfg.REFERENCE_GLOB)
    rx, ry = calibrate.load_spectrum(ref_path)
    calibrate.check_already_processed(ry, os.path.basename(ref_path))
    reference, _ = preprocess.preprocess(rx, ry)
    if reference is None:
        raise RuntimeError('the substrate-free reference failed preprocessing')
    print(f'  {os.path.basename(ref_path)[cfg.FILENAME_PREFIX_LEN:]}')

    print()
    print('=' * 72)
    print('3. PREPROCESSING AND SUBSTRATE CORRECTION')
    print('=' * 72)
    all_rows, included = preprocess.read_manifest()
    wanted = {r['file']: r for r in included}
    print(f'  manifest: {len(all_rows)} spectra, {len(included)} to include')
    if not cfg.INCLUDE_024:
        print(f'  note: {cfg.SPECTRUM_024} excluded by config switch')

    names, matrix, meta, logs, before, failures = [], [], {}, [], [], []
    for path in sorted(glob.glob(cfg.RAW_DIR + '*.txt')):
        name = os.path.basename(path)[cfg.FILENAME_PREFIX_LEN:].replace('.txt', '')
        if name not in wanted:
            continue
        x, y = calibrate.load_spectrum(path)
        calibrate.check_already_processed(y, name)
        group = preprocess.acquisition_group(x)
        spectrum, info = preprocess.preprocess(x, y)
        if spectrum is None:
            failures.append((name, info.get('reason', 'unknown')))
            continue
        corrected, log = substrate.correct(spectrum, blank, reference)
        before.append(spectrum)
        names.append(name)
        matrix.append(corrected)
        meta[name] = [wanted[name]['line'], wanted[name]['condition'], group]
        logs.append(dict(file=name, line=wanted[name]['line'],
                         condition=wanted[name]['condition'],
                         acquisition_group=group, **log))

    matrix = np.vstack(matrix)
    print(f'  processed {len(names)} spectra onto a '
          f'{matrix.shape[0]} x {matrix.shape[1]} grid')
    for name, reason in failures:
        print(f'  EXCLUDED {name}: {reason}')

    groups = sorted({m[2] for m in meta.values()})
    print(f'\n  {"line":>7}{"cancer":>9}{"normal":>9}{"groups":>9}')
    for line in cfg.LINES:
        sel = [m for m in meta.values() if m[0] == line]
        print(f'  {line:>7}{sum(1 for m in sel if m[1] == "cancer"):9d}'
              f'{sum(1 for m in sel if m[1] == "normal"):9d}'
              f'{len({m[2] for m in sel}):9d}')
    print(f'  {"total":>7}{sum(1 for m in meta.values() if m[1] == "cancer"):9d}'
          f'{sum(1 for m in meta.values() if m[1] == "normal"):9d}'
          f'{len(groups):9d}')

    amounts = np.array([l['amount_percent'] for l in logs])
    print(f'\n  substrate removed: median {np.median(amounts):.1f}%, '
          f'range {amounts.min():.1f}-{amounts.max():.1f}%')

    print()
    print('=' * 72)
    print('4. VALIDATION')
    print('=' * 72)
    calibrate.validate(list(matrix))
    print()
    substrate.validate_shape(logs)
    print()
    substrate.validate_overlapping_band(before, list(matrix), reference)

    np.save(cfg.OUT_DIR + 'spectra_matrix.npy', matrix)
    np.save(cfg.OUT_DIR + 'blank.npy', blank)
    json.dump(names, open(cfg.OUT_DIR + 'spectra_names.json', 'w'))
    json.dump(meta, open(cfg.OUT_DIR + 'spectra_meta.json', 'w'))
    with open(cfg.OUT_DIR + 'processing_log.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(logs[0].keys()))
        w.writeheader()
        w.writerows(logs)
    print(f'\nwritten to {cfg.OUT_DIR}')


if __name__ == '__main__':
    main()
