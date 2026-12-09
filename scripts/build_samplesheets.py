#!/usr/bin/env python3
"""Generate Nextflow sample sheets from the by-patient MANIFEST.tsv on IBEX.

Deterministic, reads the curated manifest (patient/type/modality already resolved).
Emits:
  - sarek_samplesheet.csv   (WES; tumor/normal; one matched normal per patient,
                             priority blood > normalTissue > normalOrganoid;
                             every cancer tissue + each organoid passage = separate tumor)
  - rnaseq_samplesheet.csv  (all RNA runs; per-library unique sample; strandedness reverse)
Outputs are written next to this script's --out dir.
"""
import csv, os, re, sys, argparse
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("--manifest", default="/encrypted/e3008/organoid/by-patient/MANIFEST.tsv")
ap.add_argument("--out", default="/encrypted/e3008/organoid/workflows")
args = ap.parse_args()

rows = []
with open(args.manifest) as fh:
    r = csv.DictReader(fh, delimiter="\t")
    for x in r:
        rows.append(x)

def mnum(link):
    m = re.match(r'(M-\d{2}-\d{4})', link)
    return m.group(1) if m else link.split("_")[0]

def lane_of(link):
    m = re.search(r'_(L\d{3})_', link)
    return m.group(1) if m else "L001"

def read_end(link):
    if "_R1_" in link or "_R1." in link: return 1
    if "_R2_" in link or "_R2." in link: return 2
    return 0

def remap_target(path):
    # The April-2026 BCL runs (260402 exome2, 260405 rnaseq3) on /encrypted/.../BCL/NovaSeq6000
    # were copied into /encrypted/e3008/organoid/raw/<run>/. Repoint to those copies (flat dir,
    # basenames unique).
    bn = os.path.basename(path)
    if "/260402_" in path: return "/encrypted/e3008/organoid/raw/260402/" + bn
    if "/260405_" in path: return "/encrypted/e3008/organoid/raw/260405/" + bn
    return path

# ---- group short-read libraries by (modality, library-id), keeping every lane ----
# libs[(mod,lib)] = {patient,type,run,lib, lanes:{lane:{fq1,fq2}}}
libs = {}
for x in rows:
    mod = x["modality"]
    if mod not in ("WES", "RNAseq"):
        continue
    lib = mnum(x["link"]); lane = lane_of(x["link"])
    key = (mod, lib)
    d = libs.setdefault(key, {"patient": x["patient"], "type": x["sample_type"],
                              "run": x["run"], "lib": lib, "lanes": {}})
    ln = d["lanes"].setdefault(lane, {"fq1": None, "fq2": None})
    e = read_end(x["link"])
    if e == 1: ln["fq1"] = remap_target(x["target"])
    elif e == 2: ln["fq2"] = remap_target(x["target"])

# ================= SAREK (WES) =================
NORMAL_PRIORITY = {"blood": 0, "normalTissue": 1, "normalOrganoid": 2}
TUMOR_TYPES = {"cancerTissue", "cancerOrganoid"}

wes = [d for (mod, lib), d in libs.items() if mod == "WES"]
by_patient = defaultdict(list)
for d in wes:
    by_patient[d["patient"]].append(d)

def sample_id(d):
    return "%s_%s_%s" % (d["patient"], d["type"], d["lib"])

def emit_lane_rows(out, pat, status, d):
    sid = sample_id(d)
    for lane in sorted(d["lanes"]):
        ln = d["lanes"][lane]
        out.append((pat, "NA", status, sid, lane, ln["fq1"], ln["fq2"]))

sarek_rows = []
normal_report = {}
for pat in sorted(by_patient):
    libs_p = by_patient[pat]
    normals = [d for d in libs_p if d["type"] in NORMAL_PRIORITY]
    tumors = [d for d in libs_p if d["type"] in TUMOR_TYPES]
    if not normals:
        sys.stderr.write("WARN %s has NO normal -> skipping somatic\n" % pat)
    # choose one matched normal by priority, then by run (prefer 251007) then lib
    normals.sort(key=lambda d: (NORMAL_PRIORITY[d["type"]], d["run"], d["lib"]))
    chosen = normals[0] if normals else None
    if chosen:
        normal_report[pat] = "%s (%s, run %s)" % (chosen["lib"], chosen["type"], chosen["run"])
        emit_lane_rows(sarek_rows, pat, 0, chosen)
    for d in sorted(tumors, key=lambda d: (d["type"], d["run"], d["lib"])):
        emit_lane_rows(sarek_rows, pat, 1, d)

os.makedirs(os.path.join(args.out, "sarek"), exist_ok=True)
sarek_csv = os.path.join(args.out, "sarek", "sarek_samplesheet.csv")
with open(sarek_csv, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["patient", "sex", "status", "sample", "lane", "fastq_1", "fastq_2"])
    for row in sarek_rows:
        if not row[5] or not row[6]:
            sys.stderr.write("WARN missing fastq pair for %s\n" % (row[3],)); continue
        w.writerow(row)

# ================= RNASEQ =================
rna = [d for (mod, lib), d in libs.items() if mod == "RNAseq"]
os.makedirs(os.path.join(args.out, "rnaseq"), exist_ok=True)
rna_csv = os.path.join(args.out, "rnaseq", "rnaseq_samplesheet.csv")
rna_lane_rows = 0
with open(rna_csv, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["sample", "fastq_1", "fastq_2", "strandedness"])
    for d in sorted(rna, key=lambda d: (d["patient"], d["type"], d["run"], d["lib"])):
        sid = "%s_%s_%s_%s" % (d["patient"], d["type"], d["run"], d["lib"])
        for lane in sorted(d["lanes"]):  # multi-lane libs: same sample id, one row per lane (rnaseq auto-merges)
            ln = d["lanes"][lane]
            if not ln["fq1"] or not ln["fq2"]:
                sys.stderr.write("WARN RNA missing pair %s %s\n" % (d["lib"], lane)); continue
            w.writerow([sid, ln["fq1"], ln["fq2"], "reverse"])
            rna_lane_rows += 1

# ================= report =================
print("== SAREK ==")
print("rows:", len(sarek_rows), " patients:", len(by_patient))
nt = sum(1 for r in sarek_rows if r[2] == 0); tt = sum(1 for r in sarek_rows if r[2] == 1)
print("normals:", nt, " tumors:", tt)
for pat in sorted(normal_report):
    ntum = sum(1 for r in sarek_rows if r[0] == pat and r[2] == 1)
    print("  %-7s normal=%-30s tumors=%d" % (pat, normal_report[pat], ntum))
print("wrote", sarek_csv)
print("\n== RNASEQ ==")
print("libraries:", len(rna), " lane-rows written:", rna_lane_rows)
print("wrote", rna_csv)
