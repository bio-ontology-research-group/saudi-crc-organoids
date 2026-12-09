#!/usr/bin/env python3
"""Build a 96-channel SBS mutation catalog per patient from Mutect2 PASS SNVs, in COSMIC channel
order. Per patient the cancer sample with the most PASS SNVs is used. Trinucleotide context is read
straight from the reference .fai (no pysam/numpy). Pure stdlib.
Usage: sbs_catalog.py <analysis_dir> <ref.fasta> <cosmic_sbs.txt> > catalog.tsv"""
import sys, os, gzip, glob
A, REF, COSMIC = sys.argv[1], sys.argv[2], sys.argv[3]
VEP=os.path.join(A,"wes/annotation/mutect2")
COMP={"A":"T","C":"G","G":"C","T":"A","N":"N"}
# ---- .fai-based random-access fasta ----
FAI={}
for ln in open(REF+".fai"):
    n,L,off,lb,lw=ln.split("\t")[:5]; FAI[n]=(int(L),int(off),int(lb),int(lw))
fh=open(REF,"rb")
def base(chrom,pos1):  # 1-based -> base (uppercase)
    if chrom not in FAI: return "N"
    L,off,lb,lw=FAI[chrom]; p=pos1-1
    if p<0 or p>=L: return "N"
    byte=off+(p//lb)*lw+(p%lb); fh.seek(byte); return fh.read(1).decode().upper()
def tri(chrom,pos1):  # 3-mer centred on pos1
    return base(chrom,pos1-1)+base(chrom,pos1)+base(chrom,pos1+1)
# ---- COSMIC channel order ----
CH=[ln.split("\t")[0] for ln in open(COSMIC).read().splitlines()[1:]]   # e.g. A[C>A]A
def channel(chrom,pos,ref,alt):
    if ref not in "ACGT" or alt not in "ACGT" or ref==alt: return None
    t=tri(chrom,pos)
    if len(t)!=3 or "N" in t: return None
    if ref in "CT": c5,c3,r,a=t[0],t[2],ref,alt
    else:           c5,c3,r,a=COMP[t[2]],COMP[t[0]],COMP[ref],COMP[alt]
    return f"{c5}[{r}>{a}]{c3}"
def count_pass_snv(vcf):
    cat={c:0 for c in CH}; n=0
    with gzip.open(vcf,"rt") as f:
        for ln in f:
            if ln.startswith("#"): continue
            p=ln.split("\t")
            if p[6]!="PASS" or len(p[3])!=1 or len(p[4])!=1: continue
            ch=channel(p[0],int(p[1]),p[3].upper(),p[4].upper())
            if ch: cat[ch]+=1; n+=1
    return cat,n
# ---- pick best cancer sample per patient ----
best={}
for d in glob.glob(VEP+"/*cancer*_vs_*"):
    base_s=os.path.basename(d).split("_vs_")[0]; pat=base_s.split("_")[0]
    vcf=glob.glob(d+"/*.filtered_VEP.ann.vcf.gz")
    if not vcf: continue
    cat,n=count_pass_snv(vcf[0])
    if pat not in best or n>best[pat][1]: best[pat]=(base_s,n,cat)
print("sample\ttotal_snv\t"+"\t".join(CH))
for pat in sorted(best):
    s,n,cat=best[pat]
    print(f"{s}\t{n}\t"+"\t".join(str(cat[c]) for c in CH))
sys.stderr.write(f"built catalog for {len(best)} patients\n")
