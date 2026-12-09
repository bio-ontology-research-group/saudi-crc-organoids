#!/usr/bin/env python3
"""Integer copy-number (CNVkit .call.cns) at CRC driver loci for CRC-18/19 tumours.
Segments are arm/chromosome-level in exome CNVkit; we report the segment covering each
locus (cn=2 normal, <2 loss/LOH-by-deletion, >2 gain). Also Manta somatic SV breakpoints
within +/-1 Mb of APC/TP53/RNF43. Pure stdlib. Usage: cnv_loci.py <analysis_dir>"""
import sys, os, glob, gzip
A = sys.argv[1]
# GRCh38 gene coordinates (chrom, start, end)
LOCI = {
 "APC":   ("chr5",112707498,112846239), "TP53":  ("chr17",7668421,7687550),
 "RNF43": ("chr17",58403396,58437447),  "ZNRF3": ("chr22",28943062,29001222),
 "SMAD4": ("chr18",51028394,51085045),  "KRAS":  ("chr12",25205246,25250936),
 "CTNNB1":("chr3",41194741,41260096),   "TCF7L2":("chr10",112950247,113167678),
 "AXIN2": ("chr17",65528563,65561648),  "AMER1": ("chrX",64186295,64205099),
 "MYC":   ("chr8",127735434,127742951), "FBXW7": ("chr4",152320544,152536090),
 "PTEN":  ("chr10",87863113,87971930),  "PIK3CA":("chr3",179148114,179240093),
}
def overlap(c,s,e,C,S,E): return c==C and not (e<S or s>E)

def cn_at(callcns):
    out={}
    with open(callcns) as fh:
        h=fh.readline().rstrip("\n").split("\t")
        ci,si,ei = h.index("chromosome"),h.index("start"),h.index("end")
        cni,l2i = h.index("cn"),h.index("log2")
        segs=[ln.rstrip("\n").split("\t") for ln in fh]
    for g,(C,S,E) in LOCI.items():
        for f in segs:
            if overlap(f[ci],int(f[si]),int(f[ei]),C,S,E):
                out[g]=(f[cni],f[l2i],f[ei]) ; break
    return out

print("="*86)
print("INTEGER COPY NUMBER (CNVkit) AT DRIVER LOCI  [cn: 2=normal <2=loss/del-LOH >2=gain]")
print("="*86)
CNV=os.path.join(A,"wes/variant_calling/cnvkit")
order=["APC","TP53","RNF43","ZNRF3","SMAD4","FBXW7","PTEN","KRAS","CTNNB1","TCF7L2","AXIN2","AMER1","MYC","PIK3CA"]
print(f"{'sample':46s} " + " ".join(f"{g:>6s}" for g in order))
for pair in sorted(glob.glob(CNV+"/CRC-18_cancer*_vs_*")+glob.glob(CNV+"/CRC-19_cancer*_vs_*")):
    cc=glob.glob(pair+"/*.call.cns")
    if not cc: continue
    s=os.path.basename(pair).split("_vs_")[0]
    cn=cn_at(cc[0])
    cells=[]
    for g in order:
        cells.append(f"{cn[g][0]:>6s}" if g in cn else f"{'.':>6s}")
    print(f"{s:46s} " + " ".join(cells))

# ---- Manta somatic SV near driver loci ----
print("\n"+"="*86)
print("MANTA SOMATIC SV BREAKPOINTS within +/-1Mb of APC / TP53 / RNF43 / SMAD4")
print("="*86)
MANTA=os.path.join(A,"wes/variant_calling/manta")
WIN={g:(LOCI[g][0],LOCI[g][1]-1_000_000,LOCI[g][2]+1_000_000) for g in ["APC","TP53","RNF43","SMAD4","AXIN2"]}
for pair in sorted(glob.glob(MANTA+"/CRC-18_cancer*_vs_*")+glob.glob(MANTA+"/CRC-19_cancer*_vs_*")):
    vcfs=glob.glob(pair+"/*.diploid*.vcf.gz")+glob.glob(pair+"/*somatic*.vcf.gz")+glob.glob(pair+"/*.candidate*SV*.vcf.gz")
    vcfs=[v for v in vcfs if "candidateSmall" not in v]
    if not vcfs:
        vcfs=glob.glob(pair+"/*.vcf.gz")
    s=os.path.basename(pair).split("_vs_")[0]; hits=[]
    seen=set()
    for v in vcfs:
        try: fh=gzip.open(v,"rt")
        except: continue
        for ln in fh:
            if ln.startswith("#"): continue
            f=ln.split("\t")
            if len(f)<8 or f[6] not in ("PASS","."): continue
            c,p=f[0],int(f[1])
            for g,(C,S,E) in WIN.items():
                if c==C and S<=p<=E:
                    key=(g,c,p//10000)
                    if key in seen: continue
                    seen.add(key)
                    svt=[x for x in f[7].split(";") if x.startswith("SVTYPE=")]
                    hits.append(f"{g}:{c}:{p} {svt[0] if svt else ''}")
        fh.close()
    print(f"\n### {s}\n  " + ("  ".join(sorted(set(hits))) if hits else "(no SV breakpoints near driver loci)"))
print("\nDONE.")
