#!/usr/bin/env python3
"""NGSCheckMate-style sample-identity check: per-SNP VAF correlation over the NGSCheckMate common-
SNP panel. For each sample VCF (bcftools genotyping at the panel), compute VAF = alt/(ref+alt) at
sites with depth >= MINDP, then pairwise Pearson correlation across shared covered SNPs. Same
individual -> high r (~0.9); unrelated -> low (~0.3-0.5). NGSCheckMate 'matched' cutoff ~0.61.

Usage: ncm_correlate.py <vcf_dir> <out_prefix> [MINDP]
"""
import sys, os, glob, gzip, math
from itertools import combinations

vcf_dir, out_prefix = sys.argv[1], sys.argv[2]
MINDP = int(sys.argv[3]) if len(sys.argv) > 3 else 10
MATCH = 0.61

def vafs(path):
    d = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"): continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt, fmt, smp = f[0], f[1], f[3], f[4], f[8], f[9]
            keys = fmt.split(":"); vals = smp.split(":")
            g = dict(zip(keys, vals))
            ad = g.get("AD"); dp = g.get("DP")
            if ad is None: continue
            a = [int(x) for x in ad.split(",") if x not in (".", "")]
            if not a: continue
            tot = int(dp) if (dp and dp != ".") else sum(a)
            if tot < MINDP: continue
            if alt in (".", "<*>") or len(a) < 2:
                vaf = 0.0
            else:
                ref_d, alt_d = a[0], a[1]
                vaf = alt_d / (ref_d + alt_d) if (ref_d + alt_d) > 0 else 0.0
            d.setdefault(f"{chrom}:{pos}", vaf)
    return d

def pearson(xs, ys):
    n = len(xs)
    if n < 50: return None, n
    mx, my = sum(xs)/n, sum(ys)/n
    num = sum((xs[i]-mx)*(ys[i]-my) for i in range(n))
    dx = math.sqrt(sum((xs[i]-mx)**2 for i in range(n)))
    dy = math.sqrt(sum((ys[i]-my)**2 for i in range(n)))
    return (num/(dx*dy) if dx and dy else None), n

samples = {}
for v in sorted(glob.glob(os.path.join(vcf_dir, "*.vcf.gz"))):
    name = os.path.basename(v).replace(".vcf.gz", "")
    samples[name] = vafs(v)
    print(f"loaded {name}: {len(samples[name])} usable SNPs", file=sys.stderr)

names = sorted(samples)
pairs = []
for a, b in combinations(names, 2):
    shared = sorted(set(samples[a]) & set(samples[b]))
    xs = [samples[a][k] for k in shared]; ys = [samples[b][k] for k in shared]
    r, n = pearson(xs, ys)
    pairs.append((a, b, r, n))

def pat(s):  # CRC-17, CRC-18, CRC-19
    return s.split("_")[0]
def typ(s):
    return s.split("_")[1] if "_" in s else s

with open(f"{out_prefix}.pairs.tsv", "w") as fh:
    fh.write("sample_a\tsample_b\tsame_patient_label\tcorrelation\tn_shared_snp\tcall\n")
    for a, b, r, n in pairs:
        same = "same" if pat(a) == pat(b) else "diff"
        rr = f"{r:.4f}" if r is not None else "NA"
        call = "NA" if r is None else ("MATCHED" if r >= MATCH else "unmatched")
        fh.write(f"{a}\t{b}\t{same}\t{rr}\t{n}\t{call}\n")

# Per-patient verdict: within each labelled patient, are organoid/tissue/normal all matched?
with open(f"{out_prefix}.verdict.tsv", "w") as fh:
    fh.write("patient\tpair\tcorrelation\tcall\n")
    for a, b, r, n in pairs:
        if pat(a) == pat(b):
            rr = f"{r:.4f}" if r is not None else "NA"
            call = "NA" if r is None else ("MATCHED" if r >= MATCH else "MISMATCH!")
            fh.write(f"{pat(a)}\t{typ(a)} vs {typ(b)}\t{rr}\t{call}\n")

print(f"wrote {out_prefix}.pairs.tsv and {out_prefix}.verdict.tsv", file=sys.stderr)
