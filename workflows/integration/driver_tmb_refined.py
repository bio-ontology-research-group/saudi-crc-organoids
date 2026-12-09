#!/usr/bin/env python3
"""From the purity-aware refined per-patient VCFs, compute (a) per-sample somatic mutation load and
(b) per-patient driver-gene presence by read support. Recovers drivers/mutations that default filtering
missed in low-purity samples.

METHODS: Driver-gene sites (canonical CRC genes, PASS HIGH/MODERATE) are taken from the existing VEP-
annotated Mutect2 callsets (driver_sites.tsv: patient,chrom,pos,ref,alt,gene). In each patient's refined
VCF (force-called union across all cancer samples + normal), every cancer sample is scored present at a
site if alt>=3 reads and VAF>=0.05 with the matched normal clean (alt<=1, VAF<0.02). Per-sample somatic
load = count of such somatic sites. Driver presence is reported per sample, so a driver called only in a
high-purity organoid is now shown wherever it has tissue read support.
Usage: driver_tmb_refined.py <refined_dir> <driver_sites.tsv> <out_dir>
"""
import sys, os, glob, gzip
from collections import defaultdict

refined_dir, driver_sites_f, out = sys.argv[1], sys.argv[2], sys.argv[3]
ALT_MIN, VAF_MIN = 3, 0.05
NORM_ALT_MAX, NORM_VAF_MAX = 1, 0.02

def role(name):
    n = name.lower()
    if "cancerorganoid" in n: return "organoid"
    if "cancertissue" in n: return "tissue"
    if "normal" in n or "blood" in n: return "normal"
    return "other"

# driver sites by patient
drv = defaultdict(dict)  # patient -> {chrom:pos:ref:alt -> gene}
with open(driver_sites_f) as fh:
    for line in fh:
        if line.startswith("patient"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 6: continue
        pat, c, p, r, a, g = f[:6]
        drv[pat][f"{c}:{p}:{r}:{a}"] = g

tmb_rows, drv_rows = [], []
for vcf in sorted(glob.glob(os.path.join(refined_dir, "refined.*.vcf.gz"))):
    patient = os.path.basename(vcf)[len("refined."):-len(".vcf.gz")]
    op = gzip.open(vcf, "rt")
    samp_idx, samp_role = {}, {}
    load = defaultdict(int)
    dpresence = defaultdict(lambda: defaultdict(bool))  # site -> sample -> present
    for line in op:
        if line.startswith("##"): continue
        if line.startswith("#CHROM"):
            cols = line.rstrip("\n").split("\t")
            for i, c in enumerate(cols[9:], start=9):
                samp_idx[c] = i; samp_role[c] = role(c)
            normal = next((c for c in samp_idx if samp_role[c] == "normal"), None)
            continue
        f = line.rstrip("\n").split("\t")
        fmt = f[8].split(":")
        if "AD" not in fmt: continue
        adi = fmt.index("AD")
        def ad(col):
            try:
                a = f[col].split(":")[adi].split(","); ref, alt = int(a[0]), int(a[1])
                return ref, alt, (alt/(ref+alt) if ref+alt else 0.0)
            except (IndexError, ValueError): return 0, 0, 0.0
        if normal:
            _, n_alt, n_vaf = ad(samp_idx[normal])
            if n_alt > NORM_ALT_MAX or n_vaf >= NORM_VAF_MAX: continue
        key = f"{f[0]}:{f[1]}:{f[3]}:{f[4]}"
        is_driver = key in drv.get(patient, {})
        for c, i in samp_idx.items():
            if samp_role[c] in ("organoid", "tissue"):
                _, alt, vaf = ad(i)
                present = alt >= ALT_MIN and vaf >= VAF_MIN
                if present: load[c] += 1
                if is_driver and present: dpresence[key][c] = True
    op.close()
    for c in samp_idx:
        if samp_role[c] in ("organoid", "tissue"):
            tmb_rows.append((patient, c, samp_role[c], load.get(c, 0)))
    for key, smap in dpresence.items():
        gene = drv[patient][key]
        present_samples = sorted(s for s, v in smap.items() if v)
        types = sorted(set(samp_role[s] for s in present_samples))
        drv_rows.append((patient, gene, key, ",".join(types), str(len(present_samples))))

os.makedirs(out, exist_ok=True)
with open(os.path.join(out, "refined_tmb.tsv"), "w") as fh:
    fh.write("patient\tsample\ttype\tsomatic_load_refined\n")
    for r in sorted(tmb_rows):
        fh.write("\t".join(str(x) for x in r) + "\n")
with open(os.path.join(out, "refined_drivers.tsv"), "w") as fh:
    fh.write("patient\tgene\tsite\tpresent_in_types\tn_samples\n")
    for r in sorted(drv_rows):
        fh.write("\t".join(str(x) for x in r) + "\n")
print("wrote refined_tmb.tsv and refined_drivers.tsv")
print(f"TMB rows={len(tmb_rows)} driver rows={len(drv_rows)}")
