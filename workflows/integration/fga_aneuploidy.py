#!/usr/bin/env python3
"""Genome-wide copy-number burden (CIN / aneuploidy) per sample from CNVkit .call.cns.
FGA = fraction of called genome with integer cn != 2 (gain cn>2, loss cn<2), length-weighted.
MSS CRC is typically CIN+ (high FGA); normal epithelium is flat-diploid (FGA~0). The organoid is
pure, so its FGA distinguishes a real aneuploid tumour organoid from normal-crypt overgrowth.
chrX/chrY excluded (sex confounds cn). Usage: fga_aneuploidy.py <analysis_dir> [patient_regex]"""
import sys, os, glob, re
A = sys.argv[1]
pat = sys.argv[2] if len(sys.argv) > 2 else "CRC-"
CNV = os.path.join(A, "wes/variant_calling/cnvkit")

def fga(callcns):
    tot=gain=loss=0
    with open(callcns) as fh:
        h=fh.readline().rstrip("\n").split("\t")
        ci,si,ei,cni = h.index("chromosome"),h.index("start"),h.index("end"),h.index("cn")
        for ln in fh:
            f=ln.rstrip("\n").split("\t")
            if f[ci] in ("chrX","chrY","X","Y"): continue
            L=int(f[ei])-int(f[si])
            try: cn=int(f[cni])
            except: continue
            tot+=L
            if cn>2: gain+=L
            elif cn<2: loss+=L
    if tot==0: return None
    return (gain+loss)/tot, gain/tot, loss/tot, tot

rows=[]
for pair in sorted(glob.glob(CNV+"/*_vs_*")):
    name=os.path.basename(pair).split("_vs_")[0]
    if not re.search(pat,name): continue
    cc=glob.glob(pair+"/*.call.cns")
    if not cc: continue
    r=fga(cc[0])
    if r: rows.append((name,)+r)

# group: print by patient, cancerOrganoid vs cancerTissue
print(f"{'sample':46s} {'FGA':>7s} {'gain':>7s} {'loss':>7s}   interpretation")
print("-"*90)
for name,f,g,l,tot in rows:
    kind = "FLAT/diploid (normal-like)" if f<0.03 else ("low-CIN" if f<0.10 else "ANEUPLOID (CIN+ tumour)")
    print(f"{name:46s} {f:7.3f} {g:7.3f} {l:7.3f}   {kind}")
