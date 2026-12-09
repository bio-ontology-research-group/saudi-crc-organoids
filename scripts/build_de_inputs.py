#!/usr/bin/env python3
"""Build nf-core/differentialabundance inputs (observations + contrasts) for the
CRC organoid cohort, from the nf-core/rnaseq merged count matrix sample names.

Design (approved): paired DESeq2  ~ patient + condition  (blocking = patient),
three contrasts:
  1. tissue   cancer vs normal   (cancerTissue  vs normalTissue)
  2. organoid cancer vs normal   (cancerOrganoid vs normalOrganoid)
  3. fidelity organoid vs tissue (cancerOrganoid vs cancerTissue)

Every organoid passage is its own tumour sample, so a patient may contribute
several cancer-organoid rows to one level (extra within-patient replicates — fine
for DESeq2). For a paired/blocked contrast to be estimable, a patient must have
>=1 sample in BOTH levels of that contrast; patients with only one level are set
blank for that contrast's grouping column and are auto-dropped by the pipeline.

Input  : matrix sample names on stdin (one per line), format
         CRC-<pat>_<type>_<run>_<Mnum>
Outputs: de_observations.csv , de_contrasts.csv  (paths given as argv[1], argv[2])
"""
import sys, csv
from collections import defaultdict

samples = [l.strip() for l in sys.stdin if l.strip()]

rows = []
for s in samples:
    p = s.split("_")
    patient, stype, run, mnum = p[0], p[1], p[2], p[3]
    rows.append({"sample": s, "patient": patient, "sample_type": stype, "run": run})

# which sample_types each patient has
have = defaultdict(set)
for r in rows:
    have[r["patient"]].add(r["sample_type"])

def grp(r, lvlmap, need):
    """Assign the contrast level for row r, but only if the patient has BOTH
    sample_types in `need` (so the within-patient block is estimable)."""
    if not need.issubset(have[r["patient"]]):
        return ""
    return lvlmap.get(r["sample_type"], "")

for r in rows:
    r["tissue_grp"]   = grp(r, {"cancerTissue": "cancer",   "normalTissue": "normal"},
                            {"cancerTissue", "normalTissue"})
    r["organoid_grp"] = grp(r, {"cancerOrganoid": "cancer", "normalOrganoid": "normal"},
                            {"cancerOrganoid", "normalOrganoid"})
    r["fidelity_grp"] = grp(r, {"cancerOrganoid": "organoid", "cancerTissue": "tissue"},
                            {"cancerOrganoid", "cancerTissue"})

cols = ["sample", "patient", "sample_type", "run",
        "tissue_grp", "organoid_grp", "fidelity_grp"]
with open(sys.argv[1], "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

# contrasts.csv  (nf-core/differentialabundance schema: id,variable,reference,target,blocking)
contrasts = [
    ("tissue_cancer_vs_normal",   "tissue_grp",   "normal", "cancer",   "patient"),
    ("organoid_cancer_vs_normal", "organoid_grp", "normal", "cancer",   "patient"),
    ("fidelity_organoid_vs_tissue", "fidelity_grp", "tissue", "organoid", "patient"),
]
with open(sys.argv[2], "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["id", "variable", "reference", "target", "blocking"])
    w.writerows(contrasts)

# report to stderr
def summary(col, ref, tgt):
    pats = sorted({r["patient"] for r in rows if r[col] in (ref, tgt)})
    n_ref = sum(1 for r in rows if r[col] == ref)
    n_tgt = sum(1 for r in rows if r[col] == tgt)
    print(f"  {col:14s} {tgt} vs {ref}: {len(pats)} patients, "
          f"{n_tgt} {tgt} / {n_ref} {ref} samples  [{','.join(pats)}]", file=sys.stderr)

print(f"observations: {len(rows)} samples -> {sys.argv[1]}", file=sys.stderr)
summary("tissue_grp", "normal", "cancer")
summary("organoid_grp", "normal", "cancer")
summary("fidelity_grp", "tissue", "organoid")
