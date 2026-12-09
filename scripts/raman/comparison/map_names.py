#!/usr/bin/env python3
"""Match Manola's 94 spectrum names to our IBEX map exports (../map_inventory.csv).

Her names are WITec object captions ('Full_org-CRC-010-cancer-P2--Scan_LA--043');
our map_id is derived from the txt file name ('CRC_010_cancer_P2_Scan_LA_043_Spec_Data_2').
Both are reduced to lower-case alphanumeric tokens after dropping the
'Full_org' prefix, the '-clean' suffix (her 27 Oct mail: an internal label, no
processing) and the '_Spec_Data_N' suffix. A match must be unique.
Writes her94_to_map_id.csv (one row per name in her manifest, including the
excluded CRC14 001) and include_93.txt (our map_ids of the matched included maps).
"""
import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MANIFEST = ROOT / 'from-manola/2026-10-27/pipeline/raman_paper_pipeline/spectra_manifest.csv'


def key(s):
    s = re.sub(r'^Full_org_?-', '', s)
    s = re.sub(r'-clean$', '', s)
    s = re.sub(r'_Spec_Data_\d$', '', s)
    s = re.sub(r'^C13([-_])', r'CRC13\1', s)  # our 'C13-normal-P4' exports
    return '_'.join(re.findall(r'[a-z0-9]+', s.lower()))


def main():
    inv = list(csv.DictReader(open(HERE.parent / 'map_inventory.csv')))
    by_key = {}
    for r in inv:
        by_key.setdefault(key(r['map_id']), []).append(r)
    rows, include = [], []
    for m in csv.DictReader(open(MANIFEST)):
        hits = by_key.get(key(m['file']), [])
        r = hits[0] if len(hits) == 1 else None
        status = 'matched' if r else ('ambiguous' if hits else 'no txt export on IBEX')
        if r and (r['line'], r['condition']) != (m['line'], m['condition']):
            status = 'matched, label differs (ours %s %s)' % (r['line'], r['condition'])
        rows.append({'her_name': m['file'], 'line': m['line'], 'condition': m['condition'],
                     'her_include': m['include'], 'map_id': r['map_id'] if r else '',
                     'session_txt': r['session_txt'] if r else '', 'status': status})
        if r and m['include'] == 'yes':
            include.append(r['map_id'])
    with open(HERE / 'her94_to_map_id.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (HERE / 'include_93.txt').write_text('\n'.join(include) + '\n')
    ours = {r['map_id'] for r in inv if r['line'] in ('CRC10', 'CRC13', 'CRC14', 'CRC15')}
    left = sorted(ours - {r['map_id'] for r in rows if r['map_id']})
    (HERE / 'not_in_her_list.txt').write_text('\n'.join(left) + '\n')
    from collections import Counter
    print(Counter(r['status'] for r in rows))
    print('included and matched:', len(include), '| our maps not in her list:', len(left))
    for r in rows:
        if r['status'] != 'matched':
            print(' ', r['her_name'], '->', r['status'])


if __name__ == '__main__':
    main()
