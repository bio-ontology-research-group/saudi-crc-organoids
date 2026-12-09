#!/usr/bin/env python3
"""Step 1: map-level inventory and acquisition-session grouping.

Inputs (local, gitignored): per-map JSON written by extract_clusters.py
(derived/*.json), wip_axes.json (full-precision axes from wip_reader.py --axes),
txt_sizes.tsv / txt_sha256.txt. Output: map_inventory.csv (tracked; map-level
metadata only, no spectra).
"""
import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import raman_common as rc  # noqa: E402

LINES_ANALYSED = ('CRC10', 'CRC13', 'CRC14', 'CRC15')
MANOLA_DESIGN = {'CRC10': (16, 4), 'CRC13': (14, 10), 'CRC14': (14, 3), 'CRC15': (27, 6)}
DANA_15OCT = {'CRC10': (7, 4), 'CRC13': (4, 4), 'CRC14': (6, 3), 'CRC15': (16, 6)}


def parse_name(txt):
    stem = re.sub(r'-*Spec\.Data \d+\.txt$', '', txt)
    prefix = re.split(r'-*\s*-*(?:Scan )?LA--\d+', stem)[0] if 'LA--' in stem else stem
    prefix = re.sub(r'--\d+$', '', prefix).strip(' -')
    m = re.match(r'(?i)c(?:rc)?[- ]?0*(\d+)', prefix)
    line = 'CRC%02d' % int(m.group(1)) if m else None
    low = prefix.lower()
    if 'norm' in low:
        cond, cond_src = 'normal', 'name'
    elif 'cancer' in low:
        cond, cond_src = 'cancer', 'name'
    elif low.startswith('crc15-p5'):
        cond, cond_src = 'cancer', 'session file CRC15cancer-p5.wip'
    else:
        cond, cond_src = None, None
    p = re.search(r'(?i)p(\d+)', prefix.replace('CRC', '').replace('crc', ''))
    passage = 'P%d' % int(p.group(1)) if p else ''
    medium = 'ENA' if 'ena' in low.split() or '-ena-' in low or ' ena ' in low else ('WNT3A' if 'wnt3a' in low else '')
    scan = re.search(r'LA--(\d+)', stem)
    return {'prefix': prefix, 'line': line, 'condition': cond, 'condition_source': cond_src,
            'passage': passage, 'medium_in_name': medium, 'scan_no': scan.group(1) if scan else ''}


def load_axes(path):
    out = {}
    if not path or not Path(path).exists():
        return out
    for f in json.loads(Path(path).read_text()):
        for g in f.get('graphs', []):
            cap = g.get('caption')
            if cap and g.get('SizeX', 0) * g.get('SizeY', 0) > 64:
                out.setdefault(cap, []).append((f['file'], g))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--derived', required=True)
    ap.add_argument('--axes')
    ap.add_argument('--sizes')
    ap.add_argument('--sha')
    ap.add_argument('--out', required=True)
    ap.add_argument('--sessions-out')
    a = ap.parse_args()
    axes = load_axes(a.axes)
    sizes = dict(l.rstrip('\n').split('\t') for l in open(a.sizes)) if a.sizes else {}
    shas = {}
    if a.sha:
        for l in open(a.sha):
            h, f = l.rstrip('\n').split('  ', 1)
            shas[f.lstrip('./')] = h
    rows = []
    for j in sorted(Path(a.derived).glob('*.json')):
        m = json.loads(j.read_text())
        info = m.get('info') or {}
        r = {'map_id': m['map_id'], 'txt_file': m['txt']}
        r.update(parse_name(m['txt']))
        stem = m['txt'][:-4]
        wips = axes.get(stem, [])
        r['wip_files'] = ';'.join(sorted({w for w, _ in wips}))
        g = wips[0][1] if wips else {}
        it = g.get('info_text') or ''
        r['in_analysis_lines'] = r['line'] in LINES_ANALYSED
        r['info_file'] = 'yes' if info else ('wip' if it else 'no')
        if not info and it:
            info = rc.parse_info_text(it)
        r['date'] = rc.iso_date(info.get('date_raw'))
        for k in ('system_id', 'configuration', 'objective', 'points_per_line', 'lines_per_image',
                  'scan_width_um', 'scan_height_um', 'integration_time_s', 'laser_power_mw',
                  'excitation_nm', 'grating', 'center_wavelength_nm'):
            r[k] = info.get(k)
        try:
            r['pixel_size_um'] = round(float(info['scan_width_um']) / float(info['points_per_line']), 4)
        except (TypeError, ValueError, KeyError, ZeroDivisionError):
            r['pixel_size_um'] = None
        r['n_pixels'] = m['n_pixels']
        r['grid'] = 'x'.join(map(str, m['grid'])) if m.get('grid') else ''
        r['first_wavenumber_txt'] = m['first_wavenumber_field']
        r['wn_last_txt'] = '%.5g' % m['wn_last']
        r['first_wavenumber_wip'] = g.get('axis_first_repr', '')
        r['axis_sha256_wip'] = g.get('axis_sha256', '')[:16]
        r['n_wip_copies'] = len(wips)
        r['wip_axis_copies_identical'] = len({w[1].get('axis_sha256') for w in wips}) <= 1 if wips else ''
        r['txt_bytes'] = sizes.get(m['txt'], '')
        r['txt_sha256'] = shas.get(m['txt'], '')
        r['crr_flagged_values'] = m['crr_flagged_values']
        rows.append(r)
    # sessions: exact first-channel string of the txt export (6 significant digits)
    keys = sorted({r['first_wavenumber_txt'] for r in rows}, key=float)
    sid = {k: 'S%02d' % (i + 1) for i, k in enumerate(keys)}
    wkeys = sorted({r['first_wavenumber_wip'] for r in rows if r['first_wavenumber_wip']}, key=float)
    wid = {k: 'W%02d' % (i + 1) for i, k in enumerate(wkeys)}
    for r in rows:
        r['session_txt'] = sid[r['first_wavenumber_txt']]
        r['session_wip'] = wid.get(r['first_wavenumber_wip'], '')
    fields = list(rows[0].keys())
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (r['line'] or '', r['condition'] or '', r['txt_file'])))
    # summaries
    cnt = Counter((r['line'], r['condition']) for r in rows)
    print('maps per line/condition:', dict(sorted(cnt.items(), key=lambda kv: str(kv[0]))))
    for L in LINES_ANALYSED:
        print(L, 'maps cancer/normal = %d/%d' % (cnt[(L, 'cancer')], cnt[(L, 'normal')]),
              'Manola %d/%d' % MANOLA_DESIGN[L], 'Dana 15 Oct %d/%d' % DANA_15OCT[L])
    sub = [r for r in rows if r['in_analysis_lines']]
    print('sessions (txt first channel) among 4-line maps:', len({r['session_txt'] for r in sub}),
          '| all maps:', len(keys))
    print('sessions (wip full precision) among 4-line maps with wip axis:',
          len({r['session_wip'] for r in sub if r['session_wip']}),
          '| maps without wip axis:', sum(1 for r in sub if not r['session_wip']))
    if a.sessions_out:
        sess = defaultdict(Counter)
        for r in sub:
            sess[(r['session_txt'], r['first_wavenumber_txt'], r['session_wip'], r['first_wavenumber_wip'])][
                (r['line'], r['condition'])] += 1
        with open(a.sessions_out, 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(['session_txt', 'first_wavenumber_txt', 'session_wip', 'first_wavenumber_wip',
                        'system_ids', 'dates', 'composition'])
            for k in sorted(sess, key=lambda k: (k[0], k[2])):
                rs = [r for r in sub if (r['session_txt'], r['first_wavenumber_txt'], r['session_wip'],
                                         r['first_wavenumber_wip']) == k]
                w.writerow(list(k) + [';'.join(sorted({str(r['system_id']) for r in rs})),
                                      ';'.join(sorted({str(r['date']) for r in rs})),
                                      '; '.join('%s %s x%d' % (l, c, n) for (l, c), n in sorted(sess[k].items()))])


if __name__ == '__main__':
    main()
