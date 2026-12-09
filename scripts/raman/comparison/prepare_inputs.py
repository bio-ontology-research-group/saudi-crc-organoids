#!/usr/bin/env python3
"""Turn Manola's 27 Oct deliverables into the input folder her pipeline reads.

Her pipeline (from-manola/2026-10-27/pipeline/raman_paper_pipeline) reads one
two-column text file per spectrum from RAMAN_RAW_DIR, named
'<8-char hash>-<spectrum name>.txt', plus the polystyrene dish blank and the
substrate-free reference. Only the xlsx of cluster averages was delivered, so
this script writes:

  inputs/spectra/<hash8>-<name>.txt   the 94 spectra of the FIRST sheet of
                                      Organoid_cluster_average_spectra.xlsx
                                      (her instruction: first sheet only)
  inputs/spectra/<hash8>-bckgr-petri_dish-hbss-bottom--Spectrum--007.txt
                                      the dish blank, RAW counts, from the
                                      19 Oct Table_S_reference_spectra_raw.csv
                                      (the 'Norm_' export her config prefers
                                      was not delivered; see REPORT.md)
  inputs/spectra_normdelivered/       the same 94 spectra and reference
                                      (symlinks into inputs/spectra/) plus the
                                      'Norm_' export of the blank that she
                                      delivered on 1 Nov (from-manola/2026-11-01/),
                                      copied byte for byte as
                                      <hash8>-bckgr-petri_dish-hbss-bottom--Spectrum--007.txt
                                      (hash8 = first 8 hex digits of SHA256 of
                                      the delivered FILE; her filename has
                                      'petri dish' with a space, her BLANK_GLOB
                                      an underscore, so it is renamed)
  inputs/her_processed_matrix.npz     sheet 2 ('processed_matrix'), her stage-1
                                      output, for comparison only
  inputs/her_metadata.csv             sheet 3 ('metadata'), her processing log
  inputs_manifest.csv                 SHA256 of every source and derived file

<hash8> is the first 8 hex digits of SHA256(name), so names are deterministic.
The xlsx is read with the standard library (zipfile + XML), no openpyxl.
"""
import csv
import hashlib
import os
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
XLSX = ROOT / 'from-manola/2026-10-27/Organoid_cluster_average_spectra.xlsx'
REFCSV = ROOT / 'from-manola/2026-10-19/Table_S_reference_spectra_raw.csv'
USEDCSV = ROOT / 'from-manola/2026-10-19/Table_S_spectra_used.csv'
PIPE = ROOT / 'from-manola/2026-10-27/pipeline/raman_paper_pipeline'
ZIP = ROOT / 'from-manola/2026-10-27/raman_paper_pipeline.zip'
BLANK_NAME = 'bckgr-petri_dish-hbss-bottom--Spectrum--007'
NORMBLANK = ROOT / ('from-manola/2026-11-01/'
                    'bckgr-petri dish-hbss-bottom--Spectrum--007--Spec.Data 1 (CRR) (Sub BG) (Norm).txt')
NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def col_index(ref):
    letters = re.match(r'[A-Z]+', ref).group(0)
    n = 0
    for ch in letters:
        n = 26 * n + ord(ch) - 64
    return n - 1


def read_sheets(path):
    """Return {sheet_name: list of rows (lists, None for empty cells)}."""
    with zipfile.ZipFile(path) as z:
        shared = []
        if 'xl/sharedStrings.xml' in z.namelist():
            for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si', NS):
                shared.append(''.join(t.text or '' for t in si.iter('{%s}t' % NS['m'])))
        wb = ET.fromstring(z.read('xl/workbook.xml'))
        rels = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        target = {r.get('Id'): r.get('Target') for r in rels}
        out = {}
        for sh in wb.find('m:sheets', NS):
            rid = sh.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')
            xml = ET.fromstring(z.read('xl/' + target[rid].lstrip('/').replace('xl/', '')))
            rows = []
            for row in xml.find('m:sheetData', NS):
                cells = {}
                for c in row:
                    v = c.find('m:v', NS)
                    t = c.get('t')
                    if t == 'inlineStr':
                        val = ''.join(x.text or '' for x in c.iter('{%s}t' % NS['m']))
                    elif v is None:
                        continue
                    elif t == 's':
                        val = shared[int(v.text)]
                    elif t in ('str', 'b'):
                        val = v.text
                    else:
                        val = float(v.text)
                    cells[col_index(c.get('r'))] = val
                width = max(cells) + 1 if cells else 0
                r = int(row.get('r')) - 1
                while len(rows) < r:
                    rows.append([])
                rows.append([cells.get(i) for i in range(width)])
            out[sh.get('name')] = rows
    return out


def fmt(v):
    # repr keeps every digit Excel stored, so the text file is lossless
    return repr(float(v))


def build_normdelivered(spectra_dir):
    """inputs/spectra_normdelivered/: inputs/spectra/ with the raw-count blank
    replaced by her delivered 'Norm_' export (1 Nov), copied unchanged."""
    dst = HERE / 'inputs' / 'spectra_normdelivered'
    dst.mkdir(parents=True, exist_ok=True)
    for old in dst.iterdir():
        old.unlink()
    n = 0
    for f in sorted(spectra_dir.glob('*.txt')):
        if BLANK_NAME in f.name:
            continue
        os.symlink(os.path.relpath(f, dst), dst / f.name)
        n += 1
    out = dst / ('%s-%s.txt' % (sha256(NORMBLANK)[:8], BLANK_NAME))
    out.write_bytes(NORMBLANK.read_bytes())
    return out, n


def main():
    spectra_dir = HERE / 'inputs' / 'spectra'
    spectra_dir.mkdir(parents=True, exist_ok=True)
    for old in spectra_dir.glob('*.txt'):
        old.unlink()
    sheets = read_sheets(XLSX)
    names = list(sheets)
    first = sheets[names[0]]
    hdr = next(i for i, r in enumerate(first) if r and r[0] and str(r[0]).startswith(('Full_', 'CRC', 'C13')))
    labels = first[hdr]
    assert first[hdr + 1][0] == 'wavenumber_cm-1', first[hdr + 1][:2]
    body = first[hdr + 2:]
    written = []
    for j in range(0, len(labels), 2):
        name = labels[j]
        if not name:
            continue
        wn = [r[j] for r in body if len(r) > j + 1 and r[j] is not None]
        y = [r[j + 1] for r in body if len(r) > j + 1 and r[j] is not None]
        fn = spectra_dir / ('%s-%s.txt' % (hashlib.sha256(name.encode()).hexdigest()[:8], name))
        fn.write_text(''.join('%s\t%s\n' % (fmt(a), fmt(b)) for a, b in zip(wn, y)))
        written.append((name, fn, len(wn)))

    # dish blank, raw counts (19 Oct csv)
    with open(REFCSV) as fh:
        rd = csv.reader(fh)
        head = next(rd)
        rows = [list(map(float, r)) for r in rd if r]
    jb = head.index(BLANK_NAME)
    fb = spectra_dir / ('%s-%s.txt' % (hashlib.sha256(BLANK_NAME.encode()).hexdigest()[:8], BLANK_NAME))
    fb.write_text(''.join('%s\t%s\n' % (fmt(r[0]), fmt(r[jb])) for r in rows))

    fnb, n_linked = build_normdelivered(spectra_dir)

    # sheet 2: her processed matrix (stage-1 output), sheet 3: metadata
    pm = sheets[names[1]]
    ph = next(i for i, r in enumerate(pm) if r and r[0] == 'wavenumber_cm-1')
    pnames = [c for c in pm[ph][1:] if c]
    grid = np.array([r[0] for r in pm[ph + 1:] if r and r[0] is not None], float)
    mat = np.array([[r[1 + k] for k in range(len(pnames))] for r in pm[ph + 1:] if r and r[0] is not None], float).T
    np.savez(HERE / 'inputs' / 'her_processed_matrix.npz', grid=grid, matrix=mat, names=np.array(pnames))
    md = sheets[names[2]]
    mh = next(i for i, r in enumerate(md) if r and r[0] == 'file')
    with open(HERE / 'inputs' / 'her_metadata.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        for r in md[mh:]:
            if r and r[0]:
                w.writerow(['' if v is None else v for v in r])

    # manifest
    rows = [('source', 'delivered 27 Oct: cluster averages (sheet 1 used)', XLSX),
            ('source', 'delivered 27 Oct: pipeline zip', ZIP),
            ('source', 'delivered 19 Oct: raw reference spectra (blank taken from here)', REFCSV),
            ('source', 'delivered 19 Oct: list of spectra used', USEDCSV),
            ('source', "delivered 1 Nov: 'Norm_' export of the dish blank", NORMBLANK)]
    rows += [('pipeline', 'delivered code, unmodified', p) for p in sorted(PIPE.iterdir()) if p.is_file()]
    rows += [('derived', 'sheet 1 spectrum, %d points' % n, fn) for _, fn, n in written]
    rows.append(('derived', 'dish blank, raw counts (column %s of the 19 Oct csv)' % BLANK_NAME, fb))
    rows.append(('derived', "dish blank, her 1 Nov 'Norm_' export, byte copy (spectra_normdelivered/; "
                 'the other %d files there are symlinks to spectra/)' % n_linked, fnb))
    rows += [('derived', 'sheet 2 (her processed matrix, %d x %d)' % mat.shape, HERE / 'inputs' / 'her_processed_matrix.npz'),
             ('derived', 'sheet 3 (her metadata/log)', HERE / 'inputs' / 'her_metadata.csv')]
    with open(HERE / 'inputs_manifest.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['role', 'description', 'path', 'bytes', 'sha256'])
        for role, desc, p in rows:
            w.writerow([role, desc, str(Path(p).relative_to(ROOT)), Path(p).stat().st_size, sha256(p)])
    print('sheets:', names)
    print('spectra written:', len(written), 'lengths', sorted({n for *_, n in written}))
    print('processed matrix:', mat.shape, 'grid', grid[0], grid[-1])
    return 0


if __name__ == '__main__':
    sys.exit(main())
