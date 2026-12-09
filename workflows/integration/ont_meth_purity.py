#!/usr/bin/env python3
"""Purity-aware ONT methylation comparison. At tumour-differential CpGs, tissue methylation is a
purity-weighted mix of tumour (organoid) and normal: meth_tissue = f*meth_organoid + (1-f)*meth_normal.
Regressing the tissue's methylation change on the organoid's (both vs matched normal) through the
origin therefore yields a slope ~ f, the tissue tumour fraction, AND shows the organoid recapitulates
(and, being pure, amplifies) the tumour methylome.

METHODS: 5mC ('m') CpG fractions (modkit bedMethyl, N_valid_cov>=MINCOV) loaded for normal, organoid,
tissue. Differential methylation delta = sample_pct - normal_pct. Tumour-differential CpGs (|delta_org|
> DMR_DELTA) define the regression set; slope = sum(d_org*d_tis)/sum(d_org^2) (through origin) ~ tissue
tumour fraction; Pearson r = organoid/tissue differential-methylation concordance.
Usage: ont_meth_purity.py <organoid.bedmethyl.gz> <tissue.bedmethyl.gz> <normal.bedmethyl.gz> <patient> [MINCOV] [DMR_DELTA]
"""
import sys, gzip, math

org_f, tis_f, nrm_f, patient = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
MINCOV = int(sys.argv[5]) if len(sys.argv) > 5 else 10
DMR_DELTA = float(sys.argv[6]) if len(sys.argv) > 6 else 25.0

def stream(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 11 or f[3] != "m": continue
            try:
                cov = int(f[9]); pct = float(f[10])
            except ValueError:
                continue
            if cov < MINCOV: continue
            yield f"{f[0]}:{f[1]}", pct

normal = dict(stream(nrm_f))
# organoid delta at DMR CpGs
dmr = {}
for k, pct in stream(org_f):
    if k in normal:
        d = pct - normal[k]
        if abs(d) > DMR_DELTA:
            dmr[k] = d
# tissue delta at the same CpGs
pairs = []
for k, pct in stream(tis_f):
    if k in dmr:
        pairs.append((dmr[k], pct - normal[k]))

n = len(pairs)
if n < 50:
    print(f"{patient}\t{n}\tNA\tNA\tNA\tNA"); sys.exit(0)
sxx = sum(do*do for do, _ in pairs)
sxy = sum(do*dt for do, dt in pairs)
slope = sxy/sxx if sxx else float("nan")
mo = sum(do for do, _ in pairs)/n; mt = sum(dt for _, dt in pairs)/n
cov = sum((do-mo)*(dt-mt) for do, dt in pairs)
so = math.sqrt(sum((do-mo)**2 for do, _ in pairs)); st = math.sqrt(sum((dt-mt)**2 for _, dt in pairs))
r = cov/(so*st) if so and st else float("nan")
mad_o = sum(abs(do) for do, _ in pairs)/n; mad_t = sum(abs(dt) for _, dt in pairs)/n
print(f"{patient}\t{n}\t{slope:.3f}\t{r:.3f}\t{mad_o:.1f}\t{mad_t:.1f}")
