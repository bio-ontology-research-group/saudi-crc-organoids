#!/usr/bin/env python3
"""Raw-plate reprocessing of the CRC organoid drug screen (CellTiter-Glo 3D, BMG PHERAstar).

Usage:
    python3 -E -P drug_screen.py --plates DIR --out DIR

DIR is the extracted ``CRC_drug_screening_plates`` folder (85 xlsx exports). The plate files are
treated as untrusted data: they are only parsed with openpyxl (values only, no formulas, no macros).

Everything is deterministic. The script writes only derived summaries (per-plate QC, per-curve
IC50/GR values, proliferation fold changes, an inventory); it never writes per-well raw values.

Layout knowledge (which wells are drug, vehicle, staurosporine, paracetamol, blank, Day 0) is
encoded explicitly in LAYOUT below, from the README plate designs and inspection of each file.
Where the README design does not fit the file, the departure is recorded in the inventory notes.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import statistics
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------------------------
# Concentration series (uM), highest to lowest, as in README section 2 / Methods 4.8
# ---------------------------------------------------------------------------------------------
SERIES = {
    '5-FU': [100, 50, 25, 12, 5, 2, 1, 0.5, 0.25, 0.05, 0.02],
    'gefitinib': [25, 12, 5, 2, 1, 0.5, 0.2, 0.05, 0.02, 0.005, 0.002],
    'irinotecan_full': [100, 75, 50, 25, 12, 5, 2, 1, 0.5, 0.25, 0.05],
    'irinotecan_half': [25, 12.5, 5, 2.5, 1.25, 0.5, 0.25, 0.05, 0.025, 0.005, 0.0025],
    'oxaliplatin': [None] * 11,  # series not provided (held back); never analysed
    '5-FU+leucovorin': [None] * 11,
}
ROWS = 'ABCDEFGH'
OVERFLOW = 2_000_000  # PHERAstar luminescence ceiling seen in the EXP1 gefitinib export (gain 3000)


def wells(rows, cols):
    return [(r, c) for r in rows for c in cols]


def rng(a, b):
    return list(range(a, b + 1))


# ---------------------------------------------------------------------------------------------
# Plate parsing
# ---------------------------------------------------------------------------------------------
@dataclass
class Plate:
    path: str
    rel: str
    meta: dict
    protocol: dict
    values: dict            # (row, col) -> float
    text: dict              # (row, col) -> str (labels written into the grid)
    header_labels: list     # text written above/below the grid (e.g. 'V.ctrl')
    sheets: list
    extra_tables: list      # names of further tables (e.g. 'Average over replicates')


def parse_plate(path: Path, root: Path) -> Plate:
    import openpyxl
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    meta, protocol = {}, {}
    grid_values, grid_text, header_labels, extra = None, None, [], []
    sheets = [ws.title for ws in wb.worksheets]
    for ws in wb.worksheets:
        rows = [list(r) for r in ws.iter_rows(values_only=True)]
        for r in rows:
            if not r:
                continue
            a = r[0]
            if isinstance(a, str):
                for k in ('Test ID', 'Test Name', 'Date', 'Time', 'ID1', 'User'):
                    if a.startswith(k + ':'):
                        meta.setdefault(k, a.split(':', 1)[1].strip())
                if a.endswith(':') and len(r) > 1 and r[1] is not None:
                    protocol.setdefault(a[:-1].strip(), r[1])
        for i, r in enumerate(rows):
            # a grid header row is [<label or None>, 1, 2, ..., 12]
            if len(r) >= 13 and r[1] == 1 and r[12] == 12 and i + 8 < len(rows) + 1:
                title = None
                for back in (1, 2):
                    if i - back >= 0:
                        rr = rows[i - back]
                        txt = [x for x in rr if isinstance(x, str)]
                        if txt:
                            title = ' '.join(txt)
                            break
                is_avg = bool(title and 'Average' in title)
                if is_avg:
                    extra.append(title)
                    continue
                if grid_values is not None:
                    extra.append(title or 'additional grid')
                    continue
                grid_values, grid_text = {}, {}
                for j in range(8):
                    if i + 1 + j >= len(rows):
                        break
                    rr = rows[i + 1 + j]
                    letter = rr[0]
                    for c in range(1, 13):
                        v = rr[c] if c < len(rr) else None
                        if isinstance(v, bool):
                            v = None
                        if isinstance(v, (int, float)):
                            grid_values[(letter, c)] = float(v)
                        elif isinstance(v, str) and v.strip():
                            grid_text[(letter, c)] = v.strip()
                    for c in range(13, len(rr)):
                        if isinstance(rr[c], str) and rr[c].strip():
                            grid_text[(letter, c)] = rr[c].strip()
                if title and 'Raw' not in title:
                    header_labels.append(title)
                if i + 9 < len(rows):
                    below = [x for x in rows[i + 9] if isinstance(x, str)]
                    if below:
                        header_labels.append(' '.join(below))
    return Plate(str(path), str(path.relative_to(root)), meta, protocol, grid_values or {},
                 grid_text or {}, header_labels, sheets, extra)


def load_plates(root: Path) -> dict:
    out = {}
    for p in sorted(root.rglob('*.xlsx')):
        pl = parse_plate(p, root)
        out[pl.rel] = pl
    return out


# ---------------------------------------------------------------------------------------------
# Layout specification
# ---------------------------------------------------------------------------------------------
@dataclass
class CurveSpec:
    exp: str
    line: str
    medium: str
    drug: str
    day: int
    rows: str
    cols: list                 # dose columns, highest concentration first
    vehicle: list
    stauro: list
    para: list = field(default_factory=list)
    blank: list = field(default_factory=list)
    vehicle_alt: list = field(default_factory=list)   # README-template vehicle wells, if different
    series: str = ''
    day0: tuple = None          # (file, wells)
    reported: bool = True       # agent reported in manuscript (False for oxaliplatin / leucovorin)
    note: str = ''


D25 = '01_Drug_2025/'
D26 = '02_Drug_2026/'
PRO = '04_Proliferation/'
E1 = D25 + 'EXP1_CRC-10_ENA_vs_ENAS_May2025/'
E2 = D25 + 'EXP2_CRC-10_May2025/'
E3 = D25 + 'EXP3_CRC-10_CRC-13_ENA_vs_ENAS_Jul2025/'
E4 = D25 + 'EXP4_CRC-13_CRC-14_ENA_Jul2025/'
E5 = D25 + 'EXP5_CRC-13_ENA_Sep2025/'
E6 = D25 + 'EXP6-1_CRC-14_ENA_vs_ENAS_Oct2025/'
M26 = D26 + '2026-03_CRC-10_CRC-15/'
A13 = D26 + '2026-04-13_CRC-15/'
A15 = D26 + '2026-04-15_CRC-10_CRC-14/'
M14 = D26 + '2026-05-14_CRC-13_CRC-14/'
M17 = D26 + '2026-05-17_CRC-10_CRC-15/'

# Day 0 reference wells per experiment/line/medium
DAY0 = {
    ('EXP1', 'CRC-10', 'ENA'): None,   # Day 0 plate read at gain 3000; incompatible (README exclusion)
    ('EXP3', 'CRC-10', 'ENA'): (E3 + 'Drug_screening_EXP_3_-_Day_Zero_CTRL_gain_1500.xlsx', wells('A', rng(3, 9))),
    ('EXP3', 'CRC-10', 'ENAS'): (E3 + 'Drug_screening_EXP_3_-_Day_Zero_CTRL_gain_1500.xlsx', wells('B', rng(3, 9))),
    ('EXP3', 'CRC-13', 'ENA'): (E3 + 'Drug_screening_EXP_3_-_Day_Zero_CTRL_gain_1500.xlsx', wells('C', rng(3, 10))),
    ('EXP3', 'CRC-13', 'ENAS'): (E3 + 'Drug_screening_EXP_3_-_Day_Zero_CTRL_gain_1500.xlsx', wells('D', rng(3, 10))),
    ('EXP4', 'CRC-13', 'ENA'): (E4 + 'Drug_EXP4_Day_Zero_CRC-1314_-_Gain_1500.xlsx', wells('B', rng(2, 7))),
    ('EXP4', 'CRC-14', 'ENA'): (E4 + 'Drug_EXP4_Day_Zero_CRC-1314_-_Gain_1500.xlsx', wells('C', rng(2, 7))),
    ('EXP5', 'CRC-13', 'ENA'): (E5 + 'EXP5_-_CRC-13_Day_0_Ctrl_gain_1500.xlsx', wells('C', rng(2, 7))),
    ('EXP6.1', 'CRC-14', 'ENA'): (E6 + 'EXP_6.1_CRC-14_ENA__ENAS_Day_Zero_-_gain_1500.xlsx', wells('C', rng(3, 8))),
    ('EXP6.1', 'CRC-14', 'ENAS'): (E6 + 'EXP_6.1_CRC-14_ENA__ENAS_Day_Zero_-_gain_1500.xlsx', wells('D', rng(3, 8))),
    ('2026-03', 'CRC-10', 'ENA'): (M26 + 'Esxp5March26_Gain1500_DFay_zero.xlsx', wells('C', rng(2, 10))),
    ('2026-03', 'CRC-15', 'ENAS'): (M26 + 'Esxp5March26_Gain1500_DFay_zero.xlsx', wells('D', rng(2, 10))),
    ('2026-04-13', 'CRC-15', 'ENAS'): (A13 + 'Day_zero_CRC-15_cancer_13April26.xlsx', wells('D', rng(2, 9))),
    ('2026-04-15', 'CRC-10', 'ENA'): (A15 + 'Day0_CRC10_AND_CRC14_15april2026.xlsx', wells('C', rng(3, 10))),
    ('2026-04-15', 'CRC-14', 'ENA'): (A15 + 'Day0_CRC10_AND_CRC14_15april2026.xlsx', wells('E', rng(3, 9))),
    ('2026-05-14', 'CRC-13', 'ENA'): (M14 + 'Day_zero_CRC-13_AND_14_EXP_14May26.xlsx', wells('C', rng(2, 11))),
    ('2026-05-14', 'CRC-14', 'ENA'): (M14 + 'Day_zero_CRC-13_AND_14_EXP_14May26.xlsx', wells('E', rng(2, 11))),
    ('2026-05-17', 'CRC-10', 'ENA'): (M17 + 'CRC-10_15_DAY_0_17MAY26.xlsx', wells('C', rng(2, 11))),
    ('2026-05-17', 'CRC-15', 'ENAS'): (M17 + 'CRC-10_15_DAY_0_17MAY26.xlsx', wells('F', rng(2, 11))),
}


def _designA(exp, day, line, drug, series, ena_veh, enas_veh, ena_alt=None, enas_alt=None,
             ena_st=rng(1, 3), enas_st=rng(1, 3), blank_col=12, media=('ENA', 'ENAS'), reported=True,
             note=''):
    blank = wells('ABCDEFGH', [blank_col]) if blank_col else []
    out = []
    for medium, rows, crow, veh, alt, st in ((media[0], 'ABC', 'G', ena_veh, ena_alt, ena_st),
                                             (media[1], 'DEF', 'H', enas_veh, enas_alt, enas_st)):
        if medium is None:
            continue
        out.append(CurveSpec(exp, line, medium, drug, day, rows, rng(1, 11), wells(crow, veh),
                             wells(crow, st), blank=blank, vehicle_alt=wells(crow, alt or veh),
                             series=series, day0=DAY0.get((exp, line, medium)), reported=reported,
                             note=note))
    return out


def _c1(exp, day, line, medium, cols, veh, st, para, ctrl_row='H', drugs=('5-FU', 'gefitinib'),
        rows=('BCD', 'EFG'), blank=None, note=''):
    """Design C1: two drugs on one line, drug 1 rows B-D, drug 2 rows E-G, controls in one row."""
    out = []
    for d, r in zip(drugs, rows):
        out.append(CurveSpec(exp, line, medium, d, day, r, cols, wells(ctrl_row, veh), wells(ctrl_row, st),
                             para=wells(ctrl_row, para), blank=blank or [], series=d,
                             day0=DAY0.get((exp, line, medium)), note=note))
    return out


def _c2(exp, day, lines, cols, veh, st, para, ctrl_rows=('A', 'H'), drug='irinotecan', blank=None, note=''):
    """Design C2: one drug on two lines; line 1 rows B-D (controls row A), line 2 rows E-G (row H)."""
    out = []
    for (line, medium), r, cr in zip(lines, ('BCD', 'EFG'), ctrl_rows):
        out.append(CurveSpec(exp, line, medium, drug, day, r, cols, wells(cr, veh), wells(cr, st),
                             para=wells(cr, para), blank=blank or [], series='irinotecan_full',
                             day0=DAY0.get((exp, line, medium)), note=note))
    return out


def build_layout():
    L = {}
    # ---- EXP1, 5 May 2025, Day 5 (Day 0 30 Apr), CRC-10 ENA rows A-C / ENAS rows D-F ----
    note1 = 'col 12 carries signal (not background); design A background column absent'
    L[E1 + '5-FU_CRC010_gain1500.xlsx'] = _designA('EXP1', 5, 'CRC-10', '5-FU', '5-FU', rng(4, 6), rng(4, 6),
                                                   rng(4, 11), rng(4, 11), blank_col=None, note=note1)
    L[E1 + 'Irinotecan_CRC-010_gain_1500.xlsx'] = _designA('EXP1', 5, 'CRC-10', 'irinotecan', 'irinotecan_half',
                                                           rng(4, 6), rng(4, 6), rng(4, 11), rng(4, 11),
                                                           blank_col=None, note=note1)
    L[E1 + 'Gefitinib_CrC-010.xlsx'] = []  # gain 3000, overflow; excluded (README)
    # ---- EXP2, 24 May 2025, Day 5, no Day 0 ----
    for f, d, s, rep in (('EXP2-5FU-CRC10-cancer-Day5-gain1500.xlsx', '5-FU', '5-FU', True),
                         ('EXP2-5FULeu-CRC10-cancer-Day5-gain1500.xlsx', '5-FU+leucovorin', '5-FU+leucovorin', False),
                         ('EXP2-Gifetinib-CRC10-cancer-Day5-gain1500.xlsx', 'gefitinib', 'gefitinib', True),
                         ('EXP2-Irinotecan-CRC10-cancer-Day5-gain1500.xlsx', 'irinotecan', 'irinotecan_half', True)):
        L[E2 + f] = _designA('EXP2', 5, 'CRC-10', d, s, rng(4, 6), rng(4, 6), rng(4, 11), rng(4, 11), reported=rep)
    # ---- EXP3, 6 July 2025, Day 3 (Day 0 3 July) ----
    n3 = 'design A: vehicle wells G4-11/H4-11 per README; H9-11 read near background'
    for f, d, s, rep in (('5-FU_-_CRC-10_-_EXP3_gain_1500.xlsx', '5-FU', '5-FU', True),
                         ('Gefitinib_-_CRC-10_-_EXP3_gain_1500.xlsx', 'gefitinib', 'gefitinib', True),
                         ('Ireinotecan_-_CRC-10_EXP3_gain_1500.xlsx', 'irinotecan', 'irinotecan_half', True),
                         ('Oxaloplatin_-_CRC-10_-_EXP3_gain_1500.xlsx', 'oxaliplatin', 'oxaliplatin', False)):
        L[E3 + f] = _designA('EXP3', 3, 'CRC-10', d, s, rng(4, 6), rng(4, 6), rng(4, 11), rng(4, 8),
                             reported=rep, note=n3)
    for f, d, s in (('5-FU_-_CRC-13_-_EXP3_gain_1500.xlsx', '5-FU', '5-FU'),
                    ('Gefitinib_-_CRC-13_-_EXP_3_gain_1500.xlsx', 'gefitinib', 'gefitinib')):
        L[E3 + f] = _designA('EXP3', 3, 'CRC-13', d, s, rng(4, 6), rng(4, 6), rng(4, 11), rng(4, 11))
    # irinotecan + oxaliplatin on one CRC-13 plate: README design does not fit
    f = E3 + 'Irinotecan__Oxaloplatin_-_CRC-13_EXP_3_gain_1500.xlsx'
    L[f] = [CurveSpec('EXP3', 'CRC-13', 'ENA', 'irinotecan', 3, 'ABC', rng(1, 11), wells('G', rng(4, 6)),
                      wells('G', rng(1, 3)), blank=wells('ABCDEFGH', [12]), vehicle_alt=wells('G', rng(4, 8)),
                      series='irinotecan_half', day0=DAY0[('EXP3', 'CRC-13', 'ENA')],
                      note='rows A-C irinotecan, D-F oxaliplatin (assumed ENA); row H near background (no ENAS controls)'),
            CurveSpec('EXP3', 'CRC-13', 'ENA', 'oxaliplatin', 3, 'DEF', rng(1, 11), wells('G', rng(4, 6)),
                      wells('G', rng(1, 3)), series='oxaliplatin', reported=False)]
    # ---- EXP4, 27 July 2025, Day 3 (Day 0 24 July), CRC-13 rows A-C, CRC-14 rows D-F, ENA ----
    n4 = 'not design A: lines in A-C/D-F; control rows G (CRC-13) and H (CRC-14) = stauro 1-3, vehicle 4-8, near-background 9-11'

    def exp4(drug, series, rep=True):
        out = []
        for line, rows, cr in (('CRC-13', 'ABC', 'G'), ('CRC-14', 'DEF', 'H')):
            out.append(CurveSpec('EXP4', line, 'ENA', drug, 3, rows, rng(1, 11), wells(cr, rng(4, 6)),
                                 wells(cr, rng(1, 3)), blank=wells('ABCDEFGH', [12]),
                                 vehicle_alt=wells(cr, rng(4, 8)), series=series,
                                 day0=DAY0[('EXP4', line, 'ENA')], reported=rep, note=n4))
        return out
    L[E4 + 'Drug_EXP4_5FU_-_CRC-1314_ENA_-_gain_1500_copy2.xlsx'] = exp4('5-FU', '5-FU')
    L[E4 + 'Drug_EXP4_Gefitinib_-_CRC-1314_ENA_-_gain_1500.xlsx'] = exp4('gefitinib', 'gefitinib')
    L[E4 + 'Drug_EXP4_Irinotecan_-_CRC-1314_ENA_-_gain_1500.xlsx'] = exp4('irinotecan', 'irinotecan_full')
    L[E4 + 'Drug_EXP4_Oxaloplatin_-_CRC-1314_ENA_-_gain_1500_1.xlsx'] = exp4('oxaliplatin', 'oxaliplatin', False)
    # ---- EXP5, Sept 2025, CRC-13 ENA, Day 3 (17 Sep) and Day 5 (19 Sep), Day 0 14 Sep ----
    n5 = 'not design A: one line; 5-FU rows A-C, gefitinib rows D-F; G and H both stauro 1-3, vehicle 4-11'
    for f, day in (('Drug_EXP5_CRC-13_ENA_5-FU__Gefitinib_Day_3_gain_1500.xlsx', 3),
                   ('Drug_EXP5_CRC-13_ENA_5-FU__Gefitinib_Day_5_gain_1500.xlsx', 5)):
        veh = wells('GH', rng(4, 6))
        L[E5 + f] = [CurveSpec('EXP5', 'CRC-13', 'ENA', d, day, r, rng(1, 11), veh, wells('GH', rng(1, 3)),
                               vehicle_alt=wells('GH', rng(4, 11)), series=d,
                               day0=DAY0[('EXP5', 'CRC-13', 'ENA')], note=n5)
                     for d, r in (('5-FU', 'ABC'), ('gefitinib', 'DEF'))]
    n5i = 'irinotecan rows A-C, oxaliplatin rows D-F; controls G (stauro 1-3, vehicle 4-9); row H content unclear'
    for f, day in (('Drug_EXP5_CRC-13_ENA_Irinotecan__Oxaliplatin_Day_3_gain_1500.xlsx', 3),
                   ('Drug_EXP5_CRC-13_ENA_Irinotecan__Oxaliplatin_Day_5_gain_1500.xlsx', 5)):
        L[E5 + f] = [CurveSpec('EXP5', 'CRC-13', 'ENA', 'irinotecan', day, 'ABC', rng(1, 11), wells('G', rng(4, 6)),
                               wells('G', rng(1, 3)), vehicle_alt=wells('G', rng(4, 9)), series='irinotecan_full',
                               day0=DAY0[('EXP5', 'CRC-13', 'ENA')], note=n5i),
                     CurveSpec('EXP5', 'CRC-13', 'ENA', 'oxaliplatin', day, 'DEF', rng(1, 11), wells('G', rng(4, 6)),
                               wells('G', rng(1, 3)), series='oxaliplatin', reported=False)]
    # ---- EXP6.1, 12 Oct 2025, Day 5 (Day 0 7 Oct), CRC-14 ENA A-C / ENAS D-F, design B ----
    for f, d, s, rep in (('EXP_6.1_5-FU_CRC-14_ENA__ENAS_gain_1500.xlsx', '5-FU', '5-FU', True),
                         ('EXP_6.1_Gefitinib_CRC-14_ENA__ENAS_gain_1500.xlsx', 'gefitinib', 'gefitinib', True),
                         ('EXP_6.1_Irinotecan_CRC-14_ENA__ENAS_gain_1500.xlsx', 'irinotecan', 'irinotecan_full', True),
                         ('EXP_6.1_Oxaliplatin_CRC-14_ENA__ENAS_gain_1500.xlsx', 'oxaliplatin', 'oxaliplatin', False)):
        L[E6 + f] = _designA('EXP6.1', 5, 'CRC-14', d, s, rng(5, 11), rng(5, 11), ena_st=rng(1, 4),
                             enas_st=rng(1, 4), reported=rep, note='design B')
    # ---- 2026-03 (Day 0 5 Mar; Day 3 8 Mar; Day 5 10 Mar), CRC-10 ENA and CRC-15 ENAS ----
    blank_m = wells('A', rng(1, 12)) + wells('BCDEFG', [1])
    n_m = 'row A and column 1 read at blank level; controls H1-3 vehicle, H4-6 staurosporine, H7-12 paracetamol'
    L[M26 + 'Experiment_3March26_CRC10_day__3_drug_1_and_2_gain_1500.xlsx'] = _c1(
        '2026-03', 3, 'CRC-10', 'ENA', rng(2, 11), rng(1, 3), rng(4, 6), rng(7, 12), rows=('BCD', 'EF'),
        blank=blank_m + wells('G', rng(1, 12)), note=n_m + '; gefitinib only rows E-F (row G at blank level)')
    L[M26 + 'Experiment_3March26_CRC10_day_5_drug_1_and_2_gain_1500.xlsx'] = _c1(
        '2026-03', 5, 'CRC-10', 'ENA', rng(2, 11), rng(1, 3), rng(4, 6), rng(7, 12), blank=blank_m, note=n_m)
    L[M26 + 'March5Exp_CRC-15_Day_3_Plare_3_gain_1500.xlsx'] = _c1(
        '2026-03', 3, 'CRC-15', 'ENAS', rng(2, 11), rng(1, 3), rng(4, 6), rng(7, 12), blank=blank_m, note=n_m)
    L[M26 + 'Experiment_3March26_CRC15_day_5_drug_1_and_2_gain_1500.xlsx'] = _c1(
        '2026-03', 5, 'CRC-15', 'ENAS', rng(2, 11), rng(1, 3), rng(4, 6), rng(7, 12), blank=blank_m, note=n_m)
    n_m2 = 'C2: controls A (CRC-10) and H (CRC-15) labelled V.ctrl 1-3, positive ctrl 4-6, negative ctrl 7-12; column 1 blank'
    for f, day in (('March5Exp_CRC-10_-CRC-15_Day_3_Plare_2_gain_1500.xlsx', 3),
                   ('Exp_5March26_Plate_2_day_5_CRC-1015_cancer_organoids_gain1500.xlsx', 5)):
        L[M26 + f] = _c2('2026-03', day, (('CRC-10', 'ENA'), ('CRC-15', 'ENAS')), rng(2, 11), rng(1, 3),
                         rng(4, 6), rng(7, 12), blank=wells('BCDEFG', [1]), note=n_m2)
    # ---- 2026-04-13 CRC-15 ENAS (Day 0 13 Apr; Day 3 16 Apr; Day 5 18 Apr) ----
    na = 'C1; controls H1-3 vehicle, H4-6 staurosporine, H7-9 paracetamol'
    L[A13 + 'CRC-15_Day_3_5FU-Gef_13April26.xlsx'] = _c1('2026-04-13', 3, 'CRC-15', 'ENAS', rng(2, 11),
                                                          rng(1, 3), rng(4, 6), rng(7, 9), note=na)
    L[A13 + 'Day_5_CRC-15_2-FU_Gef_13Apr26.xlsx'] = _c1('2026-04-13', 5, 'CRC-15', 'ENAS', rng(2, 11),
                                                         rng(1, 3), rng(4, 6), rng(7, 9), note=na + '; filename says 2-FU')
    ni = 'single-line irinotecan: rows B-D, controls row E (1-3 vehicle, 4-6 staurosporine, 7-9 paracetamol)'
    L[A13 + 'CRC-15_Day_3_Irrino_13April26.xlsx'] = [CurveSpec(
        '2026-04-13', 'CRC-15', 'ENAS', 'irinotecan', 3, 'BCD', rng(2, 11), wells('E', rng(1, 3)),
        wells('E', rng(4, 6)), para=wells('E', rng(7, 9)), series='irinotecan_full',
        day0=DAY0[('2026-04-13', 'CRC-15', 'ENAS')], note=ni + '; row F holds text (Vctr, #NAME?)')]
    L[A13 + 'Day_5_CRC-15_Irrino_13Apr26.xlsx'] = [CurveSpec(
        '2026-04-13', 'CRC-15', 'ENAS', 'irinotecan', 5, 'BCD', rng(2, 10), wells('E', rng(1, 3)),
        wells('E', rng(4, 6)), para=wells('E', rng(7, 9)), series='irinotecan_full',
        day0=DAY0[('2026-04-13', 'CRC-15', 'ENAS')], note=ni + '; only nine dose columns (2-10)')]
    # ---- 2026-04-15 CRC-10 / CRC-14 ENA (Day 0 15 Apr; Day 3 18 Apr; Day 5 20 Apr) ----
    for f, day, line in (('Day_3_CRC-10_2-FU_Gef_15Apr26.xlsx', 3, 'CRC-10'),
                         ('Day_3_CRC-14_2-FU_Gef_15Apr26.xlsx', 3, 'CRC-14'),
                         ('Day_5_CRC-10_5-FU_GEF_15Apr26.xlsx', 5, 'CRC-10'),
                         ('Day_5_CRC-14_5-FU_Gef_15Apr26.xlsx', 5, 'CRC-14')):
        L[A15 + f] = _c1('2026-04-15', day, line, 'ENA', rng(2, 11), rng(1, 3), rng(4, 6), rng(7, 9), note=na)
    nc2 = 'C2 with controls shifted one column: A/H 2-4 vehicle, 5-7 staurosporine, 8-10 paracetamol'
    for f, day in (('Day_3_CRC-10_14_irrinof_15Apr26.xlsx', 3), ('Day5_CRC-10_CRC-14_Irino_15Apr26.xlsx', 5)):
        L[A15 + f] = _c2('2026-04-15', day, (('CRC-10', 'ENA'), ('CRC-14', 'ENA')), rng(2, 11), rng(2, 4),
                         rng(5, 7), rng(8, 10), note=nc2)
    # ---- 2026-05-14 CRC-13 / CRC-14 ENA (Day 0 14 May; Day 3 17 May; Day 5 19 May) ----
    nm = 'C1 with controls H2-4 vehicle, H5-7 staurosporine, H8-10 paracetamol'
    for f, day, line in (('CRC-13_5-FU_GEF_DAY_3_14MAY26.xlsx', 3, 'CRC-13'),
                         ('CRC-14_5-FU_GEF_DAY_3_14MAY26.xlsx', 3, 'CRC-14'),
                         ('Day_5_CRC-13_5-FU_GEF_14_May26.xlsx', 5, 'CRC-13'),
                         ('Day_5_CRC-14_5-FU_GEF_14_May26.xlsx', 5, 'CRC-14')):
        L[M14 + f] = _c1('2026-05-14', day, line, 'ENA', rng(2, 11), rng(2, 4), rng(5, 7), rng(8, 10), note=nm)
    L[M14 + 'Day_5_CRC-13_5-FU_GEF_14_May26_2ND_READ.xlsx'] = []  # repeat read; used only for read-agreement
    for f, day in (('CRC-13__14_IRRINO_DAY_3_14MAY26.xlsx', 3), ('Day_5_CRC-13_14_IRRINO_14_May26.xlsx', 5)):
        L[M14 + f] = _c2('2026-05-14', day, (('CRC-13', 'ENA'), ('CRC-14', 'ENA')), rng(2, 11), rng(2, 4),
                         rng(5, 7), rng(8, 10), note=nc2)
    # ---- 2026-05-17 CRC-10 ENA / CRC-15 ENAS (Day 0 17 May; Day 3 20 May; Day 5 22 May) ----
    for f, day, line, med in (('Day3_CRC10_5FU__GEF_17_May_26.xlsx', 3, 'CRC-10', 'ENA'),
                              ('Day3_CRC15_5FUGEF_17_May_26.xlsx', 3, 'CRC-15', 'ENAS'),
                              ('Day5_CRC10_5FUANDGef_17_may_26.xlsx', 5, 'CRC-10', 'ENA'),
                              ('Day5_CRC15_5FUANDGEF_17_MAY_26.xlsx', 5, 'CRC-15', 'ENAS')):
        L[M17 + f] = _c1('2026-05-17', day, line, med, rng(2, 11), rng(2, 4), rng(5, 7), rng(8, 10),
                         note=nm + '; no drug labels on plate (5-FU assumed rows B-D)')
    for f, day in (('Day3_Irino_CRC10_AND_CRC15_17_May_26.xlsx', 3), ('Day5_IRINO_CRC10CRC15_17_MAY_26.xlsx', 5)):
        L[M17 + f] = _c2('2026-05-17', day, (('CRC-10', 'ENA'), ('CRC-15', 'ENAS')), rng(2, 11), rng(2, 4),
                         rng(5, 7), rng(8, 10), note=nc2 + '; CRC-10 rows B-D columns 2-4 read at vehicle level (undosed?)')
    return L


LAYOUT = build_layout()

# Duplicate exports (identical well values) and their role
DUPLICATES = {
    E4 + 'Drug_EXP4_5FU_-_CRC-1314_ENA_-_gain_1500.xlsx': E4 + 'Drug_EXP4_5FU_-_CRC-1314_ENA_-_gain_1500_copy2.xlsx',
    E4 + 'Drug_EXP4_Day_Zero_CRC-1314_-_Gain_1500_1.xlsx': E4 + 'Drug_EXP4_Day_Zero_CRC-1314_-_Gain_1500.xlsx',
    E4 + 'Drug_EXP4_Gefitinib_-_CRC-1314_ENA_-_gain_1500_1.xlsx': E4 + 'Drug_EXP4_Gefitinib_-_CRC-1314_ENA_-_gain_1500.xlsx',
    E4 + 'Drug_EXP4_Irinotecan_-_CRC-1314_ENA_-_gain_1500_1.xlsx': E4 + 'Drug_EXP4_Irinotecan_-_CRC-1314_ENA_-_gain_1500.xlsx',
    E6 + 'EXP_6.1_5-FU_CRC-14_ENA__ENAS_gain_1500_copy2.xlsx': E6 + 'EXP_6.1_5-FU_CRC-14_ENA__ENAS_gain_1500.xlsx',
    E6 + 'EXP_6.1_CRC-14_ENA__ENAS_Day_Zero_-_gain_1500_copy2.xlsx': E6 + 'EXP_6.1_CRC-14_ENA__ENAS_Day_Zero_-_gain_1500.xlsx',
    E6 + 'EXP_6.1_Gefitinib_CRC-14_ENA__ENAS_gain_1500_copy2.xlsx': E6 + 'EXP_6.1_Gefitinib_CRC-14_ENA__ENAS_gain_1500.xlsx',
    E6 + 'EXP_6.1_Irinotecan_CRC-14_ENA__ENAS_gain_1500_copy2.xlsx': E6 + 'EXP_6.1_Irinotecan_CRC-14_ENA__ENAS_gain_1500.xlsx',
}

# File-specific anomalies found by inspection (filename vs header/ID1, typed edits, layout surprises)
ANOMALIES = {
    E5 + 'Drug_EXP5_CRC-13_ENA_Irinotecan__Oxaliplatin_Day_5_gain_1500.xlsx': 'ID1 says "Day 3" but filename and reader date (19 Sep) are Day 5',
    E5 + 'Drug_EXP5_CRC-13_ENA_Irinotecan__Oxaliplatin_Day_3_gain_1500.xlsx': 'row H holds a descending series (not controls) at Day 3 but control-like values at Day 5',
    M26 + 'Exp_5March26_Plate_2_day_5_CRC-1015_cancer_organoids_gain1500.xlsx': 'filename "Plate 2" but ID1 "Plate 1"; Test ID 589 also used by the 20 Apr 2026 irinotecan plate (out of sequence for 10 Mar)',
    M26 + 'Experiment_3March26_CRC10_day_5_drug_1_and_2_gain_1500.xlsx': 'Test ID 590 also used by a 20 Apr 2026 plate (out of sequence for 10 Mar); filename says 3 March, experiment Day 0 was 5 March',
    M26 + 'Experiment_3March26_CRC15_day_5_drug_1_and_2_gain_1500.xlsx': 'Test ID 591 also used by a 20 Apr 2026 plate (out of sequence for 10 Mar)',
    M26 + 'Experiment_3March26_CRC10_day__3_drug_1_and_2_gain_1500.xlsx': 'filename "Experiment_3March26" but ID1 "March5Exp_CRC-10 Day 3 Plare 1"',
    M26 + 'Esxp5March26_Gain1500_DFay_zero.xlsx': 'typos in filename/ID1 (Esxp, DFay)',
    M14 + 'Day_5_CRC-13_5-FU_GEF_14_May26.xlsx': 'vehicle wells H2-4 are identical to A2-4 of Day_5_CRC-13_14_IRRINO_14_May26 (copied in); in the 2ND_READ these wells read 3.7-7.1x lower, unlike all other wells (~1.15x)',
    A15 + 'Day_3_CRC-10_2-FU_Gef_15Apr26.xlsx': 'filename says 2-FU',
    A15 + 'Day_3_CRC-14_2-FU_Gef_15Apr26.xlsx': 'filename says 2-FU',
    A15 + 'Day5_CRC-10_CRC-14_Irino_15Apr26.xlsx': 'label "CRR-10" typed in A12',
    A15 + 'Day_3_CRC-10_14_irrinof_15Apr26.xlsx': 'label "CRR-10" typed in A12',
    PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/Proliferation_EXP2_-_CRC-1013-_Day_3_Gain_1500.xlsx': 'ID1 lacks "EXP2" (reads "Proliferation EXP - ...")',
    PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/Proliferation_EXP_CRC-1013-Day0_gain_1500.xlsx': 'June 2025 series (README "Proliferation EXP1") stored in the EXP2 folder without an EXP1 label',
    E4 + 'Drug_EXP4_5FU_-_CRC-1314_ENA_-_gain_1500.xlsx': 'column 12 numbers replaced by typed labels (CRC-13/CRC-14) relative to the copy2 export',
}
REPEAT_READ = (M14 + 'Day_5_CRC-13_5-FU_GEF_14_May26.xlsx', M14 + 'Day_5_CRC-13_5-FU_GEF_14_May26_2ND_READ.xlsx')

# Proliferation plates: (series, day) -> file; conditions -> wells
PROLIF = {
    'EXP1-Jun2025': {
        'files': {0: PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/Proliferation_EXP_CRC-1013-Day0_gain_1500.xlsx',
                  3: PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/Proliferation_EXP_CRC-1013-_Day3_gain_1500.xlsx',
                  6: PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/Proliferation_EXP-CRC-1013-_Day6_Gain_1500.xlsx',
                  10: PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/EXP_-_CRC-1013-_Day10_Gain_1500.xlsx'},
        'conditions': {'row C (CRC-10 ENA?)': wells('C', rng(4, 9)), 'row D (unlabelled)': wells('D', rng(4, 9)),
                       'row E (CRC-10 ENAS?)': wells('E', rng(4, 9)), 'row F (unlabelled)': wells('F', rng(4, 9))},
        'excluded': 'README: Day 0 signal already saturated, no growth'},
    'EXP2-JunJul2025': {
        'files': {0: PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/Proliferation_EXP2_CRC-1013-_Day_0_Gain_1500.xlsx',
                  3: PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/Proliferation_EXP2_-_CRC-1013-_Day_3_Gain_1500.xlsx',
                  6: PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/Proliferation_EXP2_-_CRC-1013_-_Day_6_Gain_1500.xlsx',
                  10: PRO + 'EXP2_CRC-10_CRC-13_Jun-Jul2025/Proliferation_EXP2_-_CRC-1013_-_Day_10_Gain_1500.xlsx'},
        'conditions': {'CRC-10 ENA (row C)': wells('C', rng(4, 9)), 'row D (unlabelled; CRC-13?)': wells('D', rng(4, 9)),
                       'CRC-10 ENAS (row E)': wells('E', rng(4, 9)), 'row F (unlabelled; CRC-13?)': wells('F', rng(4, 9))},
        'excluded': ''},
    'EXP3-Oct2025': {
        'files': {0: PRO + 'EXP3_CRC-14_ENA_vs_ENAS_Oct2025/Proliferatio_EXP3_CRC-14_ENA__ENAS_Day_0_gain_1500.xlsx',
                  3: PRO + 'EXP3_CRC-14_ENA_vs_ENAS_Oct2025/Proliferation_EXP3_CRC-14_ENA__ENAS_Day_3_gain_1500.xlsx',
                  6: PRO + 'EXP3_CRC-14_ENA_vs_ENAS_Oct2025/Proliferation_EXP3_CRC-14_ENA__ENAS_Day_6_gain_1500.xlsx',
                  10: PRO + 'EXP3_CRC-14_ENA_vs_ENAS_Oct2025/Proliferation_EXP3_CRC-14_ENA__ENAS_Day_10_gain-1500.xlsx'},
        'conditions': {'CRC-14 ENA (row C)': wells('C', rng(3, 8)), 'CRC-14 ENAS (row D)': wells('D', rng(3, 8))},
        'excluded': ''},
}

# ---------------------------------------------------------------------------------------------
# Core numerical functions (tested in reproducibility/tests/test_drug.py)
# ---------------------------------------------------------------------------------------------

def mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else float('nan')


def sd(xs):
    xs = [x for x in xs if x is not None]
    return statistics.stdev(xs) if len(xs) > 1 else float('nan')


def z_prime(pos, neg):
    """Zhang et al. 1999: 1 - 3(sd_pos + sd_neg)/|mean_pos - mean_neg| (sample SD)."""
    mp, mn = mean(pos), mean(neg)
    if not (len(pos) > 1 and len(neg) > 1) or mp == mn:
        return float('nan')
    return 1 - 3 * (sd(pos) + sd(neg)) / abs(mp - mn)


def cv(xs):
    return sd(xs) / mean(xs) if xs else float('nan')


def interpolate_crossing(conc, resp, level, mode='first'):
    """Concentration where ``resp`` crosses ``level`` (falling with dose), log-linear interpolation.

    conc, resp: same length, any order. Returns (value, flag) with flag in
    {'', 'NR', 'below_range'}. mode='first' scans upward from the lowest dose and takes the first
    fall below ``level``; mode='last' takes the crossing nearest the highest dose (the highest
    concentration with resp >= level, interpolated to the next higher dose); NR is then reported
    whenever the top dose is at or above ``level``.
    """
    pts = sorted((c, r) for c, r in zip(conc, resp) if c is not None and r is not None and not math.isnan(r))
    if not pts:
        return float('nan'), 'no_data'
    cs = [p[0] for p in pts]
    rs = [p[1] for p in pts]
    if all(r < level for r in rs):
        return cs[0], 'below_range'
    if mode == 'first':
        for i in range(1, len(rs)):
            if rs[i] < level <= rs[i - 1]:
                return _loginterp(cs[i - 1], rs[i - 1], cs[i], rs[i], level), ''
        if rs[0] < level:   # starts below, rises above later and never falls again
            return cs[0], 'below_range'
        return float('nan'), 'NR'
    if mode == 'last':
        if rs[-1] >= level:
            return float('nan'), 'NR'
        for i in range(len(rs) - 1, 0, -1):
            if rs[i - 1] >= level > rs[i]:
                return _loginterp(cs[i - 1], rs[i - 1], cs[i], rs[i], level), ''
        return cs[0], 'below_range'
    raise ValueError(mode)


def _loginterp(c1, r1, c2, r2, level):
    l1, l2 = math.log10(c1), math.log10(c2)
    if r1 == r2:
        return 10 ** ((l1 + l2) / 2)
    return 10 ** (l1 + (level - r1) * (l2 - l1) / (r2 - r1))


def gr_value(x, x0, xctrl):
    """Hafner et al. 2016: GR = 2^(log2(x/x0)/log2(xctrl/x0)) - 1."""
    if x is None or x0 is None or xctrl is None or x <= 0 or x0 <= 0 or xctrl <= 0 or xctrl == x0:
        return float('nan')
    return 2 ** (math.log2(x / x0) / math.log2(xctrl / x0)) - 1


def spearman(x, y):
    from scipy.stats import spearmanr
    ok = [(a, b) for a, b in zip(x, y) if a is not None and b is not None and not math.isnan(b)]
    if len(ok) < 3:
        return float('nan')
    r = spearmanr([a for a, _ in ok], [b for _, b in ok]).statistic
    return float(r)


def fit_4pl(conc, resp, lower_free=True):
    """Four-parameter logistic in log10 dose: bottom + (top-bottom)/(1+10^(h*(log c - log ec50))).

    Returns dict(top, bottom, ec50, hill, ok). Bounds keep the fit finite; ec50 constrained to
    within 100-fold of the tested range."""
    from scipy.optimize import curve_fit
    c = np.array([a for a, b in zip(conc, resp) if b is not None and not math.isnan(b)], float)
    r = np.array([b for b in resp if b is not None and not math.isnan(b)], float)
    if len(c) < 5:
        return {'ok': False}
    lc = np.log10(c)

    def f(x, top, bottom, lec, h):
        return bottom + (top - bottom) / (1 + 10 ** (h * (x - lec)))
    p0 = [max(r.max(), 1e-6), min(r.min(), 0), float(np.median(lc)), 1.0]
    lo = [r.min() - abs(r.min()) - 1, -2 if lower_free else -1e-9, lc.min() - 2, 0.1]
    hi = [r.max() * 2 + 1, r.max(), lc.max() + 2, 10]
    p0 = [min(max(p, a + 1e-9), b - 1e-9) for p, a, b in zip(p0, lo, hi)]
    try:
        popt, _ = curve_fit(f, lc, r, p0=p0, bounds=(lo, hi), maxfev=20000)
    except Exception:
        return {'ok': False}
    top, bottom, lec, h = popt
    return {'ok': True, 'top': float(top), 'bottom': float(bottom), 'ec50': float(10 ** lec), 'hill': float(h),
            'f': lambda x: bottom + (top - bottom) / (1 + 10 ** (h * (np.log10(x) - lec)))}


def fit_crossing(fit, level, cmin, cmax):
    """Concentration where a fitted 4PL crosses ``level`` within [cmin, cmax]; else NR/below."""
    if not fit.get('ok'):
        return float('nan'), 'fit_failed'
    grid = np.logspace(math.log10(cmin), math.log10(cmax), 2001)
    vals = fit['f'](grid)
    if vals[-1] >= level:
        return float('nan'), 'NR'
    if vals[0] < level:
        return cmin, 'below_range'
    i = int(np.argmax(vals < level))
    return float(grid[i]), ''


# ---------------------------------------------------------------------------------------------
# Curve processing
# ---------------------------------------------------------------------------------------------

def series_for(spec: CurveSpec, mapping: str):
    s = SERIES[spec.series]
    n = len(spec.cols)
    if n == 11:
        return list(s)
    if mapping == 'top_omitted':          # columns hold the lowest n doses (right-aligned)
        return list(s[-n:])
    if mapping == 'start_col2':           # columns hold the highest n doses (series starts in col 2)
        return list(s[:n])
    raise ValueError(mapping)


def vals(plate: Plate, ws):
    return [plate.values[w] for w in ws if w in plate.values]


def reference(spec, plate, conc, dose_means, ref):
    if ref == 'vehicle':
        return mean(vals(plate, spec.vehicle))
    if ref == 'vehicle_readme':
        return mean(vals(plate, spec.vehicle_alt or spec.vehicle))
    if ref == 'low3':
        idx = sorted(range(len(conc)), key=lambda i: conc[i])[:3]
        allw = []
        for i in idx:
            allw += vals(plate, [(r, spec.cols[i]) for r in spec.rows])
        return mean(allw)
    if ref == 'max':
        return max(m for m in dose_means if not math.isnan(m))
    if ref == 'lowest':
        i = min(range(len(conc)), key=lambda i: conc[i])
        return dose_means[i]
    raise ValueError(ref)


def process_curve(spec, plate, plates, mapping='top_omitted', ref='low3', cross='first', day0_stat='median',
                  gr_ref=None, exclude=None):
    """Return a dict of per-curve results for one variant."""
    exclude = set(exclude or [])
    conc = series_for(spec, mapping)
    dose_wells = [[w for w in [(r, c) for r in spec.rows] if w not in exclude] for c in spec.cols]
    dose_means = [mean(vals(plate, ws)) for ws in dose_wells]
    st = vals(plate, [w for w in spec.stauro if w not in exclude])
    veh = vals(plate, [w for w in spec.vehicle if w not in exclude])
    S = mean(st)
    R = reference(spec, plate, conc, dose_means, ref)
    via = [(m - S) / (R - S) * 100 if R != S else float('nan') for m in dose_means]
    ic50, flag = interpolate_crossing(conc, via, 50, cross)
    rho = spearman([math.log10(c) for c in conc], via)
    out = {'ic50': ic50, 'ic50_flag': flag, 'rho': rho, 'ref': R, 'stauro_mean': S,
           'vehicle_mean': mean(veh), 'z_prime': z_prime(veh, st), 'vehicle_cv': cv(veh),
           'via_top': via[0], 'via_low': via[-1], 'conc_top': conc[0], 'conc_low': conc[-1]}
    # well-level viability for 4PL
    wc, wv = [], []
    for c, ws in zip(conc, dose_wells):
        for v in vals(plate, ws):
            wc.append(c)
            wv.append((v - S) / (R - S) * 100)
    fit = fit_4pl(wc, wv)
    out['ic50_4pl_abs'], out['ic50_4pl_flag'] = fit_crossing(fit, 50, min(conc), max(conc))
    out['ec50_4pl_rel'] = fit.get('ec50', float('nan'))
    out['rho_wells'] = spearman([math.log10(c) for c in wc], wv)
    # GR
    out.update({'gr50': float('nan'), 'gr50_flag': 'no_day0', 'grmax': float('nan'), 'grinf_4pl': float('nan'),
                'gr50_4pl': float('nan'), 'x0': float('nan'), 'doublings': float('nan')})
    if spec.day0:
        f0, w0 = spec.day0
        d0 = vals(plates[f0], w0)
        x0 = statistics.median(d0) if day0_stat == 'median' else mean(d0)
        xc = R if gr_ref is None else reference(spec, plate, conc, dose_means, gr_ref)
        gr = [gr_value(m, x0, xc) for m in dose_means]
        g50, gflag = interpolate_crossing(conc, gr, 0.5, cross)
        gfit = fit_4pl(conc, gr)
        out.update({'gr50': g50, 'gr50_flag': gflag, 'grmax': gr[0], 'x0': x0,
                    'doublings': math.log2(xc / x0) if xc > 0 and x0 > 0 else float('nan'),
                    'grinf_4pl': gfit.get('bottom', float('nan')) if gfit.get('ok') else float('nan')})
        out['gr50_4pl'], _ = fit_crossing(gfit, 0.5, min(conc), max(conc))
    return out


def curve_key(spec):
    return f"{spec.exp}|{spec.line}|{spec.medium}|{spec.drug}|D{spec.day}"


# ---------------------------------------------------------------------------------------------
# Primary method (reconstructed) and sensitivity variants
# ---------------------------------------------------------------------------------------------
def all_curves(plates=None):
    return [(f, s) for f, specs in LAYOUT.items() for s in specs]


MINIMAL_MEDIUM = {'CRC-10': 'ENA', 'CRC-13': 'ENA', 'CRC-14': 'ENA', 'CRC-15': 'ENAS'}
EARLY_2025 = ('EXP1', 'EXP2', 'EXP3')     # halved irinotecan series; Z' gate applied by the authors


def primary_kwargs(spec):
    """Processing that reproduces the manuscript values (see REPORT.md, 'Processing decisions').

    * EXP1-EXP3: 100% = vehicle mean (control-row wells 4-6), 0% = staurosporine (wells 1-3).
    * EXP6.1: 100% = mean of all wells at the three lowest concentrations (Methods S6, Table S27c).
    * EXP4, EXP5 and all 2026 plates: 100% = maximum of the triplicate-mean dose-response
      ("curve plateau"), 0% = staurosporine.
    * Everywhere: IC50 = log-linear interpolation at the 50% crossing nearest the top dose; NR when
      the top dose is >= 50%. 2026 ten-column plates: the series starts in column 2 (doses 1-10;
      the lowest dose is not plated), nine-column plate: doses 1-9.
    """
    if spec.exp in EARLY_2025:
        return dict(ref='vehicle', cross='last', mapping='start_col2')
    if spec.exp == 'EXP6.1':
        return dict(ref='low3', cross='last', mapping='start_col2')
    return dict(ref='max', cross='last', mapping='start_col2')


SENSITIVITY = {
    'ref=vehicle': dict(ref='vehicle'),
    'ref=vehicle(README wells)': dict(ref='vehicle_readme'),
    'ref=mean of 3 lowest doses': dict(ref='low3'),
    'ref=curve maximum': dict(ref='max'),
    'crossing=first from low dose': dict(cross='first'),
    'mapping=top dose omitted': dict(mapping='top_omitted'),
}


def table2_selected(spec, res, qc_z):
    """Selection rule that reproduces the composition of every Table 2 cell."""
    if not spec.reported or spec.exp == 'EXP6.1' or spec.medium != MINIMAL_MEDIUM[spec.line]:
        return False, 'not minimal-medium arm / EXP6.1 / not reported'
    if spec.exp in EARLY_2025 and not (qc_z >= 0.5):
        return False, f"2025 plate Z'={qc_z:.2f} < 0.5"
    if not (res['rho'] <= -0.4):
        return False, f'Spearman rho={res["rho"]:.2f} > -0.4'
    return True, ''


def analyse(plates):
    rows = []
    for f, s in all_curves(plates):
        if not s.reported:
            continue
        pl = plates[f]
        kw = primary_kwargs(s)
        r = process_curve(s, pl, plates, day0_stat='mean', **kw)
        rec = {'key': curve_key(s), 'file': f, 'exp': s.exp, 'line': s.line, 'medium': s.medium, 'drug': s.drug,
               'day': s.day, 'series': s.series, 'drug_rows': s.rows, 'dose_cols': f'{s.cols[0]}-{s.cols[-1]}',
               'n_doses': len(s.cols), 'conc_top': r['conc_top'], 'conc_low': r['conc_low'],
               'ref_method': kw['ref'], 'ic50': r['ic50'], 'ic50_flag': r['ic50_flag'], 'rho': r['rho'],
               'z_prime': r['z_prime'], 'vehicle_cv': r['vehicle_cv'],
               'ic50_4pl_abs': r['ic50_4pl_abs'], 'ic50_4pl_flag': r['ic50_4pl_flag'],
               'ec50_4pl_rel': r['ec50_4pl_rel'],
               'gr50': r['gr50'], 'gr50_flag': r['gr50_flag'], 'gr_at_top': r['grmax'],
               'grinf_4pl': r['grinf_4pl'], 'gr50_4pl': r['gr50_4pl'], 'doublings_vs_day0': r['doublings']}
        rm = process_curve(s, pl, plates, day0_stat='median', **kw)
        rec['gr50[day0 median]'] = rm['gr50'] if rm['gr50_flag'] == '' else rm['gr50_flag']
        rec['gr_at_top[day0 median]'] = rm['grmax']
        sel, why = table2_selected(s, r, r['z_prime'])
        rec['table2_selected'] = sel
        rec['excluded_because'] = why
        for name, over in SENSITIVITY.items():
            k2 = dict(kw)
            k2.update(over)
            if len(s.cols) == 11 and 'mapping' in over:
                rec['ic50[' + name + ']'] = ''
                continue
            rr = process_curve(s, pl, plates, day0_stat='mean', **k2)
            rec['ic50[' + name + ']'] = rr['ic50'] if rr['ic50_flag'] == '' else rr['ic50_flag']
        if s.exp == 'EXP6.1' and s.drug == 'irinotecan':
            s2 = CurveSpec(**{**s.__dict__, 'series': 'irinotecan_half'})
            rr = process_curve(s2, pl, plates, day0_stat='mean', **kw)
            rec['ic50[EXP6.1 halved irinotecan series]'] = rr['ic50']
        rows.append(rec)
    return rows


def censored_median(vals):
    """Median treating NR as larger than any number (right-censored)."""
    if not vals:
        return float('nan'), ''
    big = [math.inf if v is None else v for v in vals]
    big.sort()
    n = len(big)
    if n % 2:
        m = big[n // 2]
    else:
        a, b = big[n // 2 - 1], big[n // 2]
        m = math.inf if math.isinf(b) else (a + b) / 2
    return (float('nan'), 'NR') if math.isinf(m) else (m, '')


def table2(curves):
    cells = {}
    for c in curves:
        if not c['table2_selected']:
            continue
        k = (c['line'], c['drug'], c['day'])
        cells.setdefault(k, []).append(c)
    out = []
    for k in sorted(cells):
        cs = sorted(cells[k], key=lambda c: (c['ic50'] if c['ic50_flag'] == '' else math.inf))
        vals = [None if c['ic50_flag'] == 'NR' else c['ic50'] for c in cs]
        num = [v for v in vals if v is not None]
        med_drop = statistics.median(num) if num else float('nan')
        med_cens, flag = censored_median(vals)
        rec = {'line': k[0], 'drug': k[1], 'day': k[2], 'n_experiments': len(cs),
               'individual': ', '.join('NR' if v is None else f'{v:.2f}' for v in vals),
               'experiments': ', '.join(c['exp'] for c in cs),
               'median_NR_dropped': med_drop, 'median_NR_censored': med_cens if not flag else 'NR',
               'max_over_min_numeric': (max(num) / min(num)) if len(num) > 1 else float('nan')}
        if k[2] == 5:
            g = [c for c in cs if c['gr50_flag'] != 'no_day0' and c['doublings_vs_day0'] == c['doublings_vs_day0']]
            g50 = [c['gr50'] for c in g if c['gr50_flag'] == '']
            rec['gr50_median'] = statistics.median(g50) if g50 else float('nan')
            rec['gr_at_top_median'] = statistics.median([c['gr_at_top'] for c in g]) if g else float('nan')
            g50m = [c['gr50[day0 median]'] for c in g if isinstance(c['gr50[day0 median]'], float)]
            rec['gr50_median[day0 median]'] = statistics.median(g50m) if g50m else float('nan')
            rec['gr_at_top_median[day0 median]'] = statistics.median([c['gr_at_top[day0 median]'] for c in g]) if g else float('nan')
            rec['gr_experiments'] = ', '.join(f"{c['exp']}:{c['gr50']:.2f}/{c['gr_at_top']:+.2f}" for c in g)
        out.append(rec)
    return out


# ---------------------------------------------------------------------------------------------
# Table S27d: growth of vehicle-treated cultures (2026 experiments)
# ---------------------------------------------------------------------------------------------
S27D = [  # experiment, line, Day 5 irinotecan plate, vehicle wells, Day 0 key, outlier excluded
    ('2026-05-14', 'CRC-13', M14 + 'Day_5_CRC-13_14_IRRINO_14_May26.xlsx', wells('A', rng(2, 4)), None),
    ('2026-04-15', 'CRC-10', A15 + 'Day5_CRC-10_CRC-14_Irino_15Apr26.xlsx', wells('A', rng(2, 4)), None),
    ('2026-05-17', 'CRC-10', M17 + 'Day5_IRINO_CRC10CRC15_17_MAY_26.xlsx', wells('A', rng(2, 4)), None),
    ('2026-04-15', 'CRC-14', A15 + 'Day5_CRC-10_CRC-14_Irino_15Apr26.xlsx', wells('H', rng(2, 4)), None),
    ('2026-05-14', 'CRC-14', M14 + 'Day_5_CRC-13_14_IRRINO_14_May26.xlsx', wells('H', rng(2, 4)), None),
    ('2026-05-17', 'CRC-15', M17 + 'Day5_IRINO_CRC10CRC15_17_MAY_26.xlsx', wells('H', rng(2, 4)), ('H', 4)),
    ('2026-04-13', 'CRC-15', A13 + 'Day_5_CRC-15_Irrino_13Apr26.xlsx', wells('E', rng(1, 3)), ('E', 3)),
    ('2026-03', 'CRC-10', M26 + 'Exp_5March26_Plate_2_day_5_CRC-1015_cancer_organoids_gain1500.xlsx', wells('A', rng(1, 3)), None),
    ('2026-03', 'CRC-15', M26 + 'Exp_5March26_Plate_2_day_5_CRC-1015_cancer_organoids_gain1500.xlsx', wells('H', rng(1, 3)), None),
]
APR13_LOWER_CLUSTER = [('D', c) for c in (4, 5, 6, 7, 9)]


def vehicle_growth(plates):
    out = []
    for exp, line, f, vw, outlier in S27D:
        f0, w0 = DAY0[(exp, line, MINIMAL_MEDIUM[line])]
        d0_all = vals(plates[f0], w0)
        d0_used = vals(plates[f0], APR13_LOWER_CLUSTER) if exp == '2026-04-13' else d0_all
        x0 = statistics.mean(d0_used) if exp == '2026-04-13' else statistics.median(d0_used)
        v_all = vals(plates[f], vw)
        v_used = [plates[f].values[w] for w in vw if w != outlier]
        out.append({'experiment': exp, 'line': line, 'in_manuscript_table': exp != '2026-03',
                    'day0_value_used': x0,
                    'day0_rule': 'mean of lower cluster (n=5)' if exp == '2026-04-13' else 'median of Day 0 wells',
                    'day0_median_all_wells': statistics.median(d0_all), 'day5_vehicle_mean_used': statistics.mean(v_used),
                    'day5_vehicle_mean_all3': statistics.mean(v_all),
                    'excluded_vehicle_value': plates[f].values[outlier] if outlier else '',
                    'doublings_used': math.log2(statistics.mean(v_used) / x0),
                    'doublings_no_exclusions': math.log2(statistics.mean(v_all) / statistics.median(d0_all))})
    return out


# ---------------------------------------------------------------------------------------------
# Selected supplementary quantities
# ---------------------------------------------------------------------------------------------

def crc13_exp3_growth(plates):
    """Table S27c note: CRC-13 EXP3 Day 3 vehicle vs Day 0 (medians), ENA and ENAS."""
    out = {}
    d0 = plates[DAY0[('EXP3', 'CRC-13', 'ENA')][0]]
    x_ena = statistics.median(vals(d0, DAY0[('EXP3', 'CRC-13', 'ENA')][1]))
    x_enas = statistics.median(vals(d0, DAY0[('EXP3', 'CRC-13', 'ENAS')][1]))
    for f in (E3 + '5-FU_-_CRC-13_-_EXP3_gain_1500.xlsx', E3 + 'Gefitinib_-_CRC-13_-_EXP_3_gain_1500.xlsx'):
        pl = plates[f]
        g = statistics.median(vals(pl, wells('G', rng(4, 11))))
        h = statistics.median(vals(pl, wells('H', rng(4, 11))))
        out[os.path.basename(f)] = {'ENA_doublings': math.log2(g / x_ena), 'ENAS_day3_vehicle_median': h}
    out['day0_median_ENAS'] = x_enas
    out['day0_median_ENA'] = x_ena
    return out


def exp61_qc(plates):
    out = {}
    for f, specs in LAYOUT.items():
        for s in specs:
            if s.exp != 'EXP6.1' or not s.reported:
                continue
            pl = plates[f]
            cvs = [cv(vals(pl, [(r, c) for r in s.rows])) for c in s.cols]
            conc = series_for(s, 'start_col2')
            dm = [mean(vals(pl, [(r, c) for r in s.rows])) for c in s.cols]
            out[f'{s.medium} {s.drug}'] = {
                'mean_replicate_cv': float(np.mean(cvs)),
                'vehicle_over_low3_mean': mean(vals(pl, s.vehicle)) / reference(s, pl, conc, dm, 'low3'),
                'z_prime': z_prime(vals(pl, s.vehicle), vals(pl, s.stauro))}
    return out


def curve_counts(curves):
    out = {}
    for label, cond in (
            ('2026 only', lambda c: c['exp'].startswith('2026')),
            ('2026 + EXP4 + EXP5', lambda c: c['exp'].startswith('2026') or c['exp'] in ('EXP4', 'EXP5')),
            ('all experiments except EXP6.1', lambda c: c['exp'] != 'EXP6.1')):
        cs = [c for c in curves if cond(c) and c['medium'] == MINIMAL_MEDIUM[c['line']]]
        out[label] = {'curves': len(cs), 'pass_rho': sum(1 for c in cs if c['rho'] <= -0.4),
                      'failed': [c['key'] for c in cs if not c['rho'] <= -0.4]}
    return out


def duplicate_identity(plates):
    out = {}
    for a, b in DUPLICATES.items():
        pa, pb = plates[a], plates[b]
        common = set(pa.values) & set(pb.values)
        diff = [k for k in common if pa.values[k] != pb.values[k]]
        only = sorted(set(pa.values) ^ set(pb.values))
        out[os.path.basename(a)] = {'duplicate_of': os.path.basename(b), 'common_wells': len(common),
                                    'differing_values': len(diff),
                                    'wells_numeric_in_one_only': ['%s%d' % w for w in only]}
    return out


# ---------------------------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------------------------
EXP_STYLE = {  # 2025 in greys with distinct markers, 2026 in fixed categorical order
    'EXP1': ('#52514e', 'o'), 'EXP2': ('#52514e', 's'), 'EXP3': ('#52514e', '^'), 'EXP4': ('#52514e', 'v'),
    'EXP5': ('#52514e', 'D'), '2026-03': ('#2a78d6', 'o'), '2026-04-13': ('#eb6834', 'o'),
    '2026-04-15': ('#1baf7a', 'o'), '2026-05-14': ('#eda100', 'o'), '2026-05-17': ('#e87ba4', 'o')}


def figures(plates, curves, t2, growth, outdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    outdir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.edgecolor': '#52514e', 'axes.labelcolor': '#0b0b0b'})
    lines = ['CRC-10', 'CRC-13', 'CRC-14', 'CRC-15']
    drugs = ['5-FU', 'gefitinib', 'irinotecan']
    for day in (3, 5):
        fig, axes = plt.subplots(3, 4, figsize=(10, 7), sharey=True)
        used = set()
        for i, d in enumerate(drugs):
            for j, ln in enumerate(lines):
                ax = axes[i, j]
                for f, s in all_curves(plates):
                    if (s.line, s.drug, s.day) != (ln, d, day) or not s.reported:
                        continue
                    c = next(c for c in curves if c['file'] == f and c['key'] == curve_key(s))
                    if not c['table2_selected']:
                        continue
                    kw = primary_kwargs(s)
                    conc = series_for(s, kw['mapping'])
                    pl = plates[f]
                    dm = [mean(vals(pl, [(r, cc) for r in s.rows])) for cc in s.cols]
                    S = mean(vals(pl, s.stauro))
                    R = reference(s, pl, conc, dm, kw['ref'])
                    v = [(m - S) / (R - S) * 100 for m in dm]
                    col, mk = EXP_STYLE[s.exp]
                    ax.plot(conc, v, color=col, marker=mk, ms=3.5, lw=1.2, label=s.exp)
                    used.add(s.exp)
                ax.axhline(50, color='#c3c2b7', lw=0.8, zorder=0)
                ax.set_xscale('log')
                ax.set_ylim(-20, 150)
                if i == 0:
                    ax.set_title(ln)
                if j == 0:
                    ax.set_ylabel(f'{d}\nviability (%)')
                if i == 2:
                    ax.set_xlabel('concentration (µM)')
        handles = [plt.Line2D([], [], color=EXP_STYLE[e][0], marker=EXP_STYLE[e][1], lw=1.2, label=e)
                   for e in EXP_STYLE if e in used]
        fig.legend(handles=handles, loc='lower center', ncol=len(handles), frameon=False)
        fig.suptitle(f'Day {day} dose-response, experiments retained for Table 2 (reprocessed from raw plates)')
        fig.tight_layout(rect=(0, 0.05, 1, 0.97))
        fig.savefig(outdir / f'fig5A_like_day{day}.png', dpi=150)
        plt.close(fig)
    # GR figure: S6A-like (irinotecan GR50 Day 5) and S6B-like (doublings)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8, 3.2))
    for j, ln in enumerate(lines):
        col = '#eb6834' if ln == 'CRC-15' else '#8c8b86'
        cell = next((r for r in t2 if (r['line'], r['drug'], r['day']) == (ln, 'irinotecan', 5)), None)
        pts = [c['gr50'] for c in curves if c['table2_selected'] and (c['line'], c['drug'], c['day']) == (ln, 'irinotecan', 5)
               and c['gr50_flag'] == '' and c['doublings_vs_day0'] == c['doublings_vs_day0']]
        a1.scatter([j] * len(pts), pts, color=col, s=18, zorder=3)
        if cell and cell.get('gr50_median') == cell.get('gr50_median'):
            a1.hlines(cell['gr50_median'], j - 0.3, j + 0.3, color=col, lw=2)
        g = [r['doublings_used'] for r in growth if r['line'] == ln and r['in_manuscript_table']]
        a2.bar(j, statistics.mean(g), color=col, width=0.6)
        a2.scatter([j] * len(g), g, color='#0b0b0b', s=12, zorder=3)
    a1.set_yscale('log')
    a1.set_xticks(range(4), lines)
    a1.set_ylabel('irinotecan GR50, Day 5 (µM)')
    a1.set_title('A  GR50 (points: experiments; bar: median)')
    a2.set_xticks(range(4), lines)
    a2.set_ylabel('population doublings, Day 0-5 (vehicle)')
    a2.set_title('B  vehicle growth, 2026 experiments')
    fig.tight_layout()
    fig.savefig(outdir / 'figS6AB_like_gr.png', dpi=150)
    plt.close(fig)
    # Proliferation figure: S5-like
    pro = proliferation(plates)
    fig, axes = plt.subplots(1, 2, figsize=(8, 3))
    for ax, sname, conds in ((axes[0], 'EXP2-JunJul2025', ('CRC-10 ENA (row C)', 'CRC-10 ENAS (row E)')),
                             (axes[1], 'EXP3-Oct2025', ('CRC-14 ENA (row C)', 'CRC-14 ENAS (row D)'))):
        for k, (cond, col) in enumerate(zip(conds, ('#2a78d6', '#eb6834'))):
            rr = [r for r in pro if r['series'] == sname and r['condition'] == cond and r['day'] != 10]
            ax.plot([r['day'] for r in rr], [r['fold_vs_day0'] for r in rr], marker='o', color=col, lw=2, label=cond)
        ax.set_xlabel('day')
        ax.set_ylabel('ATP signal / Day 0')
        ax.set_title(sname)
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(outdir / 'figS5_like_proliferation.png', dpi=150)
    plt.close(fig)

# ---------------------------------------------------------------------------------------------
# Inventory
# ---------------------------------------------------------------------------------------------
FOLDER_EXP = {
    'EXP1_CRC-10_ENA_vs_ENAS_May2025': 'EXP1', 'EXP2_CRC-10_May2025': 'EXP2',
    'EXP3_CRC-10_CRC-13_ENA_vs_ENAS_Jul2025': 'EXP3', 'EXP4_CRC-13_CRC-14_ENA_Jul2025': 'EXP4',
    'EXP5_CRC-13_ENA_Sep2025': 'EXP5', 'EXP6-1_CRC-14_ENA_vs_ENAS_Oct2025': 'EXP6.1',
    '2026-03_CRC-10_CRC-15': '2026-03', '2026-04-13_CRC-15': '2026-04-13', '2026-04-15_CRC-10_CRC-14': '2026-04-15',
    '2026-05-14_CRC-13_CRC-14': '2026-05-14', '2026-05-17_CRC-10_CRC-15': '2026-05-17',
}


def row_spans(plate):
    out = []
    for r in ROWS:
        cs = sorted(c for (rr, c) in plate.values if rr == r)
        if cs:
            out.append(f'{r}{cs[0]}-{cs[-1]}({len(cs)})')
    return ' '.join(out)


def inventory(plates):
    day0_files = {v[0] for v in DAY0.values() if v}
    prolif_files = {}
    for sname, s in PROLIF.items():
        for d, f in s['files'].items():
            prolif_files[f] = (sname, d)
    spec_by_file = {f: specs for f, specs in LAYOUT.items()}
    rows = []
    for rel, pl in plates.items():
        folder = rel.split('/')[1]
        exp = FOLDER_EXP.get(folder, '')
        notes = []
        role, design, lines, media, drugs, day = '', '', set(), set(), set(), ''
        controls = ''
        if rel in prolif_files:
            sname, d = prolif_files[rel]
            role, design, day, exp = 'proliferation', 'proliferation (6 wells/condition)', d, 'PROLIF-' + sname
            lines = {'CRC-10', 'CRC-13'} if 'CRC-1013' in rel else {'CRC-14'}
            media = {'ENA', 'ENAS'}
            if d == 10:
                notes.append('Day 10 read excluded (overgrown)')
            if PROLIF[sname]['excluded']:
                notes.append(PROLIF[sname]['excluded'])
        elif rel in day0_files or (rel in DUPLICATES and DUPLICATES[rel] in day0_files) or 'Day_Zero' in rel or 'zero' in rel.lower() or 'DAY_0' in rel or 'Day0' in rel:
            role, design, day = 'day0', 'day0 reference', 0
            for k, v in DAY0.items():
                src = DUPLICATES.get(rel, rel)
                if v and v[0] == src:
                    lines.add(k[1]); media.add(k[2])
                    notes.append(f'{k[1]} {k[2]} wells {v[1][0][0]}{v[1][0][1]}-{v[1][-1][0]}{v[1][-1][1]}')
            if 'Day_Zero_Exp_1' in rel:
                lines, media = {'CRC-10'}, {'ENA?', 'ENAS?'}
                notes.append('only E2-4/F2-4 read; gain 3000 (treatment plates 1500); unusable as x0')
        else:
            role = 'treatment'
            specs = spec_by_file.get(rel)
            if specs is None and rel in DUPLICATES:
                specs = spec_by_file.get(DUPLICATES[rel], [])
                notes.append('duplicate export of ' + os.path.basename(DUPLICATES[rel]))
            specs = specs or []
            for s in specs:
                lines.add(s.line); media.add(s.medium); drugs.add(s.drug); day = s.day
            if specs:
                s0 = specs[0]
                if s0.exp in ('EXP1', 'EXP2', 'EXP3'):
                    design = 'A'
                elif s0.exp == 'EXP6.1':
                    design = 'B'
                elif s0.exp in ('EXP4', 'EXP5'):
                    design = 'A-variant (README says A)'
                else:
                    design = 'C2' if s0.drug == 'irinotecan' and len({s.line for s in specs}) > 1 else 'C1' if len(specs) > 1 else 'C-single'
                controls = '; '.join(sorted({f"{s.line}/{s.medium}: veh {_ws(s.vehicle)} stauro {_ws(s.stauro)}" + (f" para {_ws(s.para)}" if s.para else '') for s in specs}))
                for s in specs:
                    if s.note and s.note not in notes:
                        notes.append(s.note)
            if 'Gefitinib_CrC-010' in rel:
                lines, media, drugs, day, design = {'CRC-10'}, {'ENA', 'ENAS'}, {'gefitinib'}, 5, 'A'
                notes.append('excluded: gain 3000, overflow values')
            if '2ND_READ' in rel:
                lines, media, drugs, day, design = {'CRC-13'}, {'ENA'}, {'5-FU', 'gefitinib'}, 5, 'C1'
                notes.append('repeat read of Day_5_CRC-13_5-FU_GEF_14_May26 (16 min later)')
        # reader settings / anomalies
        gain = pl.protocol.get('Gain')
        fh = pl.protocol.get('Focal height [mm]')
        mp = pl.protocol.get('Microplate name')
        if gain is not None and float(gain) != 1500:
            notes.append(f'GAIN {gain} (not 1500)')
        mg = re.search(r'gain[ _-]?(\d+)', rel, re.I)
        if mg and gain is not None and float(mg.group(1)) != float(gain):
            notes.append(f'filename gain {mg.group(1)} != header gain {gain}')
        nover = sum(1 for v in pl.values.values() if v >= OVERFLOW)
        if nover:
            notes.append(f'{nover} wells at overflow ceiling {OVERFLOW}')
        nmax = sum(1 for v in pl.values.values() if v >= 1_000_000)
        if nmax and not nover:
            notes.append(f'{nmax} wells >= 1e6')
        txt = sorted(set(pl.text.values()))
        bad = [t for t in txt if t.startswith('#')]
        if bad:
            notes.append('error text in grid: ' + ','.join(bad))
        if pl.extra_tables:
            notes.append('extra table: ' + '; '.join(t for t in pl.extra_tables if t))
        if rel in ANOMALIES:
            notes.append(ANOMALIES[rel])
        tid = pl.meta.get('Test ID')
        same = [o for o, p in plates.items() if o != rel and p.meta.get('Test ID') == tid
                and DUPLICATES.get(o) != rel and DUPLICATES.get(rel) != o]
        if same:
            notes.append('Test ID %s shared with %s' % (tid, ', '.join(os.path.basename(x) for x in same)))
        dose_cols = sorted({len(s.cols) for s in (spec_by_file.get(DUPLICATES.get(rel, rel)) or [])})
        rows.append({
            'folder': os.path.dirname(rel), 'file': os.path.basename(rel), 'experiment': exp,
            'reader_date': pl.meta.get('Date', ''), 'reader_time': pl.meta.get('Time', ''),
            'test_id': pl.meta.get('Test ID', ''), 'ID1': pl.meta.get('ID1', ''),
            'role': role, 'design': design, 'day': day, 'lines': '+'.join(sorted(lines)),
            'media': '+'.join(sorted(media)), 'drugs': '+'.join(sorted(drugs)),
            'gain': gain, 'focal_height_mm': fh, 'microplate': mp,
            'optic_module': pl.protocol.get('Optic module', ''), 'sheets': '|'.join(pl.sheets),
            'n_numeric_wells': len(pl.values), 'rows_with_numeric_data': row_spans(pl),
            'n_dose_columns': ','.join(map(str, dose_cols)),
            'grid_text_labels': '|'.join(txt), 'header_labels': '|'.join(pl.header_labels),
            'controls': controls, 'duplicate_of': os.path.basename(DUPLICATES[rel]) if rel in DUPLICATES else '',
            'anomalies_notes': '; '.join(notes),
        })
    return rows


def _ws(ws):
    if not ws:
        return ''
    by = {}
    for r, c in ws:
        by.setdefault(r, []).append(c)
    return ','.join(f'{r}{min(cs)}-{max(cs)}' if len(cs) > 1 else f'{r}{cs[0]}' for r, cs in by.items())


# ---------------------------------------------------------------------------------------------
# Plate QC table
# ---------------------------------------------------------------------------------------------

def plate_qc(plates):
    out = []
    for f, specs in LAYOUT.items():
        pl = plates[f]
        seen = set()
        for s in specs:
            k = (tuple(s.vehicle), tuple(s.stauro))
            if k in seen:
                continue
            seen.add(k)
            veh, st = vals(pl, s.vehicle), vals(pl, s.stauro)
            alt = vals(pl, s.vehicle_alt) if s.vehicle_alt and s.vehicle_alt != s.vehicle else []
            para = vals(pl, s.para)
            out.append({'file': f, 'exp': s.exp, 'day': s.day, 'line': s.line, 'medium': s.medium,
                        'vehicle_wells': _ws(s.vehicle), 'stauro_wells': _ws(s.stauro),
                        'n_vehicle': len(veh), 'n_stauro': len(st),
                        'vehicle_mean': round(mean(veh), 1), 'vehicle_cv_pct': round(100 * cv(veh), 1),
                        'stauro_mean': round(mean(st), 1), 'z_prime': round(z_prime(veh, st), 3),
                        'z_prime_readme_vehicle': round(z_prime(alt, st), 3) if alt else '',
                        'paracetamol_over_vehicle': round(mean(para) / mean(veh), 2) if para and veh else '',
                        'passes_z05': z_prime(veh, st) >= 0.5, 'vehicle_cv_lt25': cv(veh) < 0.25})
    return out


# ---------------------------------------------------------------------------------------------
# Proliferation and repeat read
# ---------------------------------------------------------------------------------------------

def proliferation(plates):
    out = []
    for sname, s in PROLIF.items():
        base = {}
        for cond, ws in s['conditions'].items():
            for d, f in sorted(s['files'].items()):
                v = vals(plates[f], ws)
                m = mean(v)
                if d == 0:
                    base[cond] = m
                fc = m / base[cond] if base.get(cond) else float('nan')
                out.append({'series': sname, 'condition': cond, 'day': d, 'n_wells': len(v), 'mean': round(m, 1),
                            'sd': round(sd(v), 1), 'fold_vs_day0': round(fc, 2),
                            'doublings': round(math.log2(fc), 2) if fc > 0 else '',
                            'reader_date': plates[f].meta.get('Date')})
    return out


def welch(plates, sname, c1, c2, day):
    from scipy.stats import ttest_ind
    s = PROLIF[sname]
    f = s['files'][day]
    a, b = vals(plates[f], s['conditions'][c1]), vals(plates[f], s['conditions'][c2])
    a0, b0 = mean(vals(plates[s['files'][0]], s['conditions'][c1])), mean(vals(plates[s['files'][0]], s['conditions'][c2]))
    return float(ttest_ind([x / a0 for x in a], [x / b0 for x in b], equal_var=False).pvalue)


def repeat_read(plates):
    a, b = (plates[f] for f in REPEAT_READ)
    keys = sorted(set(a.values) & set(b.values))
    x = np.array([a.values[k] for k in keys])
    y = np.array([b.values[k] for k in keys])
    r_all = float(np.corrcoef(x, y)[0, 1])
    sub = [k for k in keys if k not in wells('H', rng(2, 4))]
    xs = np.array([a.values[k] for k in sub]); ys = np.array([b.values[k] for k in sub])
    r_sub = float(np.corrcoef(xs, ys)[0, 1])
    lr = float(np.corrcoef(np.log10(xs), np.log10(ys))[0, 1])
    ratio_h = [a.values[k] / b.values[k] for k in wells('H', rng(2, 4))]
    ratio_other = float(np.median(xs / ys))
    means = {}
    for rows in ('BCD', 'EFG'):
        ma = [statistics.mean(a.values[(r, c)] for r in rows) for c in rng(2, 11)]
        mb = [statistics.mean(b.values[(r, c)] for r in rows) for c in rng(2, 11)]
        means[rows] = float(np.corrcoef(ma, mb)[0, 1])
    return {'n_wells': len(keys), 'pearson_all_wells': r_all, 'pearson_triplicate_means': means, 'pearson_excl_H2_4': r_sub,
            'pearson_log_excl_H2_4': lr, 'median_ratio_first_over_second_excl_H2_4': ratio_other,
            'ratio_first_over_second_H2_4': ratio_h}


def copied_triplets(plates):
    idx = {}
    for f, pl in plates.items():
        for (r, c), v in pl.values.items():
            t = (v, pl.values.get((r, c + 1)), pl.values.get((r, c + 2)))
            if all(isinstance(x, float) and x > 1000 for x in t):
                idx.setdefault(t, []).append((f, r, c))
    out = []
    for t, l in idx.items():
        bases = {re.sub(r'(_copy2|_1)\.xlsx$', '.xlsx', x[0]) for x in l}
        if len(bases) > 1:
            out.append({'locations': [f'{x[0]}:{x[1]}{x[2]}-{x[2] + 2}' for x in l]})
    return out


# ---------------------------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------------------------

def write_csv(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or (list(rows[0].keys()) if rows else [])
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: _fmt(r.get(k)) for k in fields})


def _fmt(v):
    if isinstance(v, float):
        if math.isnan(v):
            return ''
        return f'{v:.6g}'
    return v


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--plates', required=True, type=Path)
    ap.add_argument('--out', required=True, type=Path)
    a = ap.parse_args(argv)
    import warnings
    warnings.filterwarnings('ignore')
    plates = load_plates(a.plates)
    out = a.out
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / 'plate_inventory_verified.csv', inventory(plates))
    qc = plate_qc(plates)
    write_csv(out / 'plate_qc.csv', qc)
    curves = analyse(plates)
    fields = list(dict.fromkeys(k for c in curves for k in c))
    write_csv(out / 'curves.csv', curves, fields)
    t2 = table2(curves)
    write_csv(out / 'table2_reproduced.csv', t2, list(dict.fromkeys(k for r in t2 for k in r)))
    growth = vehicle_growth(plates)
    write_csv(out / 'vehicle_growth_S27d.csv', growth)
    write_csv(out / 'proliferation.csv', proliferation(plates))
    misc = {'n_files': len(plates), 'repeat_read': repeat_read(plates), 'copied_triplets': copied_triplets(plates),
            'curve_counts_rho': curve_counts(curves), 'crc13_exp3_growth': crc13_exp3_growth(plates),
            'exp61_qc': exp61_qc(plates), 'duplicate_identity': duplicate_identity(plates),
            'welch_p': {f'{s} day {d}': welch(plates, s, a_, b_, d) for s, a_, b_ in (
                ('EXP2-JunJul2025', 'CRC-10 ENA (row C)', 'CRC-10 ENAS (row E)'),
                ('EXP3-Oct2025', 'CRC-14 ENA (row C)', 'CRC-14 ENAS (row D)')) for d in (3, 6)}}
    (out / 'misc.json').write_text(json.dumps(misc, indent=1, default=str))
    figures(plates, curves, t2, growth, out / 'figures')
    try:
        import manuscript_claims as mc
    except ImportError:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import manuscript_claims as mc
    rep = mc.build(curves, t2, growth, qc, misc, plates, sys.modules[__name__])
    write_csv(out / 'reproduction.csv', rep, ['claim_id', 'location', 'manuscript_value', 'reproduced_value',
                                              'method_variant', 'status', 'notes', 'plates_used'])
    print(f'{len(plates)} plate files; {len(curves)} curves; {len(rep)} claims; outputs in {out}')


if __name__ == '__main__':
    main()
