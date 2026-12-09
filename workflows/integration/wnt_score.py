#!/usr/bin/env python3
"""WNT-pathway transcriptional activity per sample (mean of a canonical WNT-target signature,
z-scored across all samples). Caveat: ORGANOID culture media (Wnt/R-spondin, e.g. WENRA/ENRA)
exogenously activate WNT targets, so organoid scores are media-confounded; the TISSUE
cancer-vs-normal contrast is the clean readout of tumour WNT activation. Pure stdlib.
Usage: wnt_score.py <gene_tpm.tsv>"""
import sys, math, statistics
TPM=sys.argv[1]
SIG=["AXIN2","LGR5","ASCL2","NKD1","SP5","EPHB2","NOTUM","TCF7","RNF43","ZNRF3","CCND1","MYC","SOX9","LEF1","CD44"]
with open(TPM) as fh:
    hdr=fh.readline().rstrip("\n").split("\t")
    samples=hdr[2:]
    vals={s:[] for s in samples}
    rowsig={}
    for ln in fh:
        f=ln.rstrip("\n").split("\t")
        if f[1] in SIG:
            rowsig[f[1]]=[float(x) for x in f[2:]]
# per-sample mean log2(TPM+1) over signature
raw={}
for j,s in enumerate(samples):
    xs=[math.log2(rowsig[g][j]+1) for g in rowsig]
    raw[s]=statistics.mean(xs)
mu=statistics.mean(raw.values()); sd=statistics.pstdev(raw.values())
z={s:(raw[s]-mu)/sd for s in samples}
def kind(s):
    return ("cancer" if "cancer" in s else "normal")+("/org" if "Organoid" in s else "/tis")
print(f"{'sample':46s} {'WNT_z':>7s}  {'type':10s}")
for s in sorted(samples, key=lambda x:-z[x]):
    print(f"{s:46s} {z[s]:7.2f}  {kind(s)}")
# tissue cancer-vs-normal delta per patient (clean readout)
print("\n--- TISSUE cancer-minus-normal WNT_z (clean, no media confound) ---")
import re
pats=sorted({s.split('_')[0] for s in samples})
for p in pats:
    ct=[z[s] for s in samples if s.startswith(p) and "cancerTissue" in s]
    nt=[z[s] for s in samples if s.startswith(p) and "normalTissue" in s]
    if ct and nt:
        print(f"  {p}: deltaWNT_z = {statistics.mean(ct)-statistics.mean(nt):+.2f}   (cancer {statistics.mean(ct):+.2f} vs normal {statistics.mean(nt):+.2f})")
