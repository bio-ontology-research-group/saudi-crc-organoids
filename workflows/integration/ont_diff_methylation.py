#!/usr/bin/env python3
"""Cancer-vs-normal 5mC differential methylation from ONT modkit bedMethyl (wf-human-variation
wf_mods.bedmethyl.gz). For one matched pair, stream both files' 5mC ('m') records, match CpG sites
covered >= MINCOV in BOTH, and summarise: genome-wide mean methylation (normal vs cancer), mean
delta, and counts of hyper-/hypo-methylated CpGs. CRC hallmark = global hypomethylation
(mean_delta < 0) with focal hypermethylation (a substantial n_strong_hyper).

bedMethyl cols (0-based): 0 chrom, 1 start, 3 mod_code (m=5mC), 9 = N_valid_cov, 10 = pct_modified.
Usage: ont_diff_methylation.py <normal.bedmethyl.gz> <cancer.bedmethyl.gz> <label> <out.tsv> [mincov]
"""
import sys, gzip

normal_f, cancer_f, label, out = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
MINCOV = int(sys.argv[5]) if len(sys.argv) > 5 else 5

def m_sites(path):
    """Yield (chrom, start, cov, pct) for 5mC rows with cov>=MINCOV."""
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 11 or f[3] != "m":
                continue
            cov = int(f[9])
            if cov < MINCOV:
                continue
            yield (f[0], f[1], cov, float(f[10]))

# Load normal into a dict keyed by site; stream cancer and match.
norm = {}
for chrom, start, cov, pct in m_sites(normal_f):
    norm[(chrom, start)] = pct

n = 0
sum_n = sum_c = sum_d = 0.0
hyper = hypo = shyper = shypo = 0
for chrom, start, cov, cpct in m_sites(cancer_f):
    k = (chrom, start)
    npct = norm.get(k)
    if npct is None:
        continue
    d = cpct - npct
    n += 1
    sum_n += npct; sum_c += cpct; sum_d += d
    if d > 25: hyper += 1
    if d < -25: hypo += 1
    if d > 50: shyper += 1
    if d < -50: shypo += 1

with open(out, "a") as fh:
    if n == 0:
        fh.write(f"{label}\t0\tNA\tNA\tNA\t0\t0\t0\t0\n");
        print(f"{label}: no matched sites", file=sys.stderr); sys.exit(0)
    row = (f"{label}\t{n}\t{sum_n/n:.2f}\t{sum_c/n:.2f}\t{sum_d/n:.3f}"
           f"\t{hyper}\t{hypo}\t{shyper}\t{shypo}\n")
    fh.write(row)
print(f"{label}: n={n} mean_normal={sum_n/n:.2f} mean_cancer={sum_c/n:.2f} "
      f"mean_delta={sum_d/n:.3f} hyper={hyper} hypo={hypo} strong_hyper={shyper} strong_hypo={shypo}",
      file=sys.stderr)
