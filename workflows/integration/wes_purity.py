#!/usr/bin/env python3
"""Calculate a descriptive somatic-SNV VAF clonality proxy per sample.

METHODS: For each tumour (cancer tissue and cancer organoid), the Mutect2 'filtered' callset is
reduced to PASS, biallelic SNVs and the tumour-sample allele fraction (FORMAT/AF) is taken. Assuming
the dominant clonal mutation cluster is heterozygous in copy-number-neutral regions, expected
VAF = purity/2, so purity is estimated as 2 x (clonal VAF peak). The clonal peak is the densest 0.05-
wide VAF bin with centre in [0.10, 0.90] (excludes sub-clonal tails and AF~1 LOH/homozygous artefacts),
refined to the mean of AF values within +/-0.05 of that bin centre. The proxy is capped at 1.0 and
n_snv<25 is flagged low-confidence. It is not a formal tumour-purity estimate: aneuploidy, LOH,
subclonality, and callset selection violate the simple model, and a clonal normal organoid can also
score highly. PureCN was not rerun here; the manuscript's PureCN purity/ploidy results remain primary.
CNVkit FGA is an independent aneuploidy-burden feature, not purity or ploidy.

Usage: wes_purity.py <af_dir> <out.tsv>   ; <af_dir> holds <sample>.af files (one tumour AF per line)
"""
import sys, os, glob

af_dir, out = sys.argv[1], sys.argv[2]
rows = []
for f in sorted(glob.glob(os.path.join(af_dir, "*.af"))):
    sample = os.path.basename(f)[:-3]
    vals = []
    with open(f) as fh:
        for line in fh:
            line = line.strip()
            if not line or line == ".":
                continue
            try:
                v = float(line.split(",")[0])  # first alt AF if multi
            except ValueError:
                continue
            if 0.0 < v <= 1.0:
                vals.append(v)
    n = len(vals)
    if n == 0:
        rows.append((sample, 0, "NA", "NA", "NA", "no_calls")); continue
    vals.sort()
    median = vals[n // 2]
    # histogram peak among bins centred in [0.10, 0.90]
    bins = {}
    for v in vals:
        b = round(v / 0.05) * 0.05
        bins[b] = bins.get(b, 0) + 1
    cand = [(c, b) for b, c in bins.items() if 0.10 <= b <= 0.90]
    if cand:
        cand.sort(reverse=True)
        peak_bin = cand[0][1]
        near = [v for v in vals if abs(v - peak_bin) <= 0.05]
        peak = sum(near) / len(near)
    else:
        peak = median
    purity = min(1.0, 2 * peak)  # legacy output field; interpret only as VAF-clonality proxy
    conf = "low(n<25)" if n < 25 else "ok"
    rows.append((sample, n, f"{median:.3f}", f"{peak:.3f}", f"{purity:.3f}", conf))

with open(out, "w") as fh:
    fh.write("sample\tn_pass_snv\tmedian_vaf\tclonal_peak_vaf\tpurity_estimate\tconfidence\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")
print(f"wrote {out} ({len(rows)} samples)")
for r in rows:
    print("\t".join(str(x) for x in r))
