#!/usr/bin/env python3
"""Patch quantms 1.2.0 bin/diann_convert.py for a known pandas InvalidIndexError:
the prh_series join can leave protein_details_df / out_mztab_PRH with duplicate COLUMN
labels, which breaks `pd.concat(...)` ("Reindexing only valid with uniquely valued
Index objects"). Drop duplicate columns on both frames immediately before the concat.
Idempotent. Usage: patch_diann_convert.py <path to diann_convert.py>
"""
import sys, io

p = sys.argv[1]
src = open(p).read()
target = "    out_mztab_PRH = pd.concat([out_mztab_PRH, protein_details_df]).reset_index(drop=True)"
patch = (
    "    # PATCH: drop duplicate column labels before concat (quantms 1.2.0 InvalidIndexError)\n"
    "    out_mztab_PRH = out_mztab_PRH.loc[:, ~out_mztab_PRH.columns.duplicated()]\n"
    "    protein_details_df = protein_details_df.loc[:, ~protein_details_df.columns.duplicated()]\n"
    "    out_mztab_PRH = pd.concat([out_mztab_PRH, protein_details_df]).reset_index(drop=True)"
)
if "PATCH: drop duplicate column labels" in src:
    print("already patched"); sys.exit(0)
if target not in src:
    print("TARGET NOT FOUND — aborting"); sys.exit(1)
src = src.replace(target, patch)
open(p, "w").write(src)
print("patched diann_convert.py")
