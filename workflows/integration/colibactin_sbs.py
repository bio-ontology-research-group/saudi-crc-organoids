#!/usr/bin/env python3
"""Colibactin (SBS88) check from genome-wide ONT somatic SNVs (ClairS). Builds the 96-channel SBS
catalogue per sample (trinucleotide context from the reference .fai) and fits a CRC-relevant COSMIC
v3.4 panel that INCLUDES SBS88, reporting the colibactin exposure explicitly. Pure stdlib.
Usage: colibactin_sbs.py <ref.fasta> <cosmic_sbs.txt> <sample1>:<vcf1> [<sample2>:<vcf2> ...]"""
import sys, os, gzip, math, subprocess
REF, COSMIC = sys.argv[1], sys.argv[2]
PAIRS=[a.split(":",1) for a in sys.argv[3:]]
COMP={"A":"T","C":"G","G":"C","T":"A","N":"N"}
FAI={}
for ln in open(REF+".fai"):
    n,L,off,lb,lw=ln.split("\t")[:5]; FAI[n]=(int(L),int(off),int(lb),int(lw))
fh=open(REF,"rb")
def base(c,p1):
    if c not in FAI: return "N"
    L,off,lb,lw=FAI[c]; p=p1-1
    if p<0 or p>=L: return "N"
    fh.seek(off+(p//lb)*lw+(p%lb)); return fh.read(1).decode().upper()
def tri(c,p): return base(c,p-1)+base(c,p)+base(c,p+1)
CH=[ln.split("\t")[0] for ln in open(COSMIC).read().splitlines()[1:]]
def channel(c,p,r,a):
    if r not in "ACGT" or a not in "ACGT" or r==a: return None
    t=tri(c,p)
    if len(t)!=3 or "N" in t: return None
    if r in "CT": return f"{t[0]}[{r}>{a}]{t[2]}"
    return f"{COMP[t[2]]}[{COMP[r]}>{COMP[a]}]{COMP[t[0]]}"
def catalog(vcf):
    cat={c:0 for c in CH}; n=0
    op=gzip.open if vcf.endswith(".gz") else open
    with op(vcf,"rt") as f:
        for ln in f:
            if ln.startswith("#"): continue
            p=ln.split("\t")
            if len(p)<7 or p[6]!="PASS" or len(p[3])!=1 or len(p[4])!=1: continue
            ch=channel(p[0],int(p[1]),p[3].upper(),p[4].upper())
            if ch: cat[ch]+=1; n+=1
    return [cat[c] for c in CH], n
# COSMIC panel incl SBS88 (colibactin)
PANEL=["SBS1","SBS5","SBS18","SBS40a","SBS2","SBS13","SBS17a","SBS17b","SBS88","SBS93","SBS8","SBS3",
       "SBS6","SBS15","SBS20","SBS21","SBS26","SBS44","SBS10a","SBS10b"]
lines=open(COSMIC).read().splitlines(); hdr=lines[0].split("\t")
sigs=[s for s in PANEL if s in hdr]; idx=[hdr.index(s) for s in sigs]
W=[[float(l.split("\t")[i]) for i in idx] for l in lines[1:]]; K=len(sigs); M=len(CH)
def nnls(v):
    h=[1.0]*K
    for _ in range(3000):
        Wh=[sum(W[m][k]*h[k] for k in range(K)) for m in range(M)]
        for k in range(K):
            num=sum(W[m][k]*v[m] for m in range(M)); den=sum(W[m][k]*Wh[m] for m in range(M))+1e-12
            h[k]*=num/den
    return h
def cos(a,b):
    return sum(x*y for x,y in zip(a,b))/(math.sqrt(sum(x*x for x in a))*math.sqrt(sum(x*x for x in b))+1e-12)
print(f"{'sample':10s} {'nSNV':>7s} {'cos':>5s} {'SBS88%':>7s}  other signatures (>=5%)")
print("-"*100)
for s,vcf in PAIRS:
    v,n=catalog(vcf)
    if sum(v)<50: print(f"{s:10s} {n:7d}  too few"); continue
    h=nnls(v); rec=[sum(W[m][k]*h[k] for k in range(K)) for m in range(M)]; hs=sum(h)+1e-12
    pct={sigs[k]:100*h[k]/hs for k in range(K)}
    others=", ".join(f"{g} {p:.0f}%" for p,g in sorted(((pct[g],g) for g in sigs if g!="SBS88"),reverse=True) if p>=5)
    print(f"{s:10s} {n:7d} {cos(v,rec):5.2f} {pct['SBS88']:7.1f}  {others}")
