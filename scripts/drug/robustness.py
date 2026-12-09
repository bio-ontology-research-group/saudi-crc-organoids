"""Sensitivity of the Table 2 cells to the choice of the 100% viability reference.

Reads curves.csv written by drug_screen.py and, for every Table 2 cell, recomputes the
median IC50 as reported (vehicle for EXP1-3, mean of three lowest doses for EXP6.1, curve
maximum otherwise) and under each of the three references used somewhere in the reported analysis (curve
maximum, vehicle wells, mean of the three lowest doses). NR is treated as right-censored
(above the top dose) and a value below the lowest dose as left-censored. A cell is
classed as robust when all four medians lie within a factor of two of one another and
no reference turns a finite median into NR. Writes table2_robustness.csv and prints the
fold spreads between lines at Day 5 under each reference.

Usage: python3 -E -P robustness.py [--curves curves.csv] [--out table2_robustness.csv]
"""
import argparse
import csv
import math
import statistics

REFS = {
    'reported': 'ic50',
    'curve_max': 'ic50[ref=curve maximum]',
    'vehicle': 'ic50[ref=vehicle]',
    'low3': 'ic50[ref=mean of 3 lowest doses]',
}


def value(rec, col, primary_flag):
    """Return a sortable IC50: inf for NR, 0 for below the lowest dose."""
    if col == 'ic50':
        raw = rec['ic50'] if primary_flag == '' else primary_flag
    else:
        raw = rec[col] if rec[col] != '' else (rec['ic50'] if primary_flag == '' else primary_flag)
    if raw == 'NR':
        return math.inf
    if raw == 'below_range':
        return 0.0
    return float(raw)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curves', default='curves.csv')
    ap.add_argument('--out', default='table2_robustness.csv')
    a = ap.parse_args()
    rows = [r for r in csv.DictReader(open(a.curves)) if r['table2_selected'] == 'True']
    cells = {}
    for r in rows:
        cells.setdefault((r['line'], r['drug'], int(r['day'])), []).append(r)
    out = []
    for key in sorted(cells):
        recs = cells[key]
        meds = {}
        for name, col in REFS.items():
            # The EXP1-3 rows were normalised to vehicle in the reported analysis; their
            # curve-maximum column is the alternative for those rows.
            vals = [value(r, col, r['ic50_flag']) for r in recs]
            meds[name] = statistics.median(vals)
        finite = [m for m in meds.values() if math.isfinite(m) and m > 0]
        nr_switch = any(math.isinf(m) for m in meds.values()) and len(finite) > 0
        spread = max(finite) / min(finite) if len(finite) >= 2 else math.nan
        robust = (not nr_switch) and len(finite) == len(REFS) and spread <= 2.0
        if all(math.isinf(m) for m in meds.values()):
            robust = True
        zp = [float(r['z_prime']) if r['z_prime'] else math.nan for r in recs]
        out.append({
            'line': key[0], 'drug': key[1], 'day': key[2], 'n': len(recs),
            **{f'median_{k}': ('NR' if math.isinf(v) else f'{v:.3g}') for k, v in meds.items()},
            'spread_across_refs': '' if math.isnan(spread) else f'{spread:.2f}',
            'n_arms_z_lt_0.5': sum(1 for z in zp if not z >= 0.5),
            'robust': robust,
        })
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    for r in out:
        print(r)
    for drug in ('5-FU', 'gefitinib', 'irinotecan'):
        for ref in REFS:
            vals = [float(r[f'median_{ref}']) for r in out
                    if r['drug'] == drug and r['day'] == 5 and r[f'median_{ref}'] != 'NR']
            print(drug, 'Day 5', ref, 'max/min of line medians =',
                  f'{max(vals) / min(vals):.1f}' if vals else 'NA')


if __name__ == '__main__':
    main()
