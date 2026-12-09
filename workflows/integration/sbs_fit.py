#!/usr/bin/env python3
"""Fit COSMIC SBS96 reference signatures to each sample's 96-channel catalog by non-negative least
squares (Lee-Seung multiplicative updates, Frobenius). A curated CRC-relevant signature panel is used
(fitting all 86 would overfit WES-scale catalogs). Reports per-sample exposures (%) and reconstruction
cosine similarity. Pure stdlib. Usage: sbs_fit.py <cosmic_sbs.txt> <catalog.tsv>"""
import sys, math
COSMIC, CAT = sys.argv[1], sys.argv[2]
# curated CRC panel (intersected with what the reference file actually contains)
PANEL=["SBS1","SBS2","SBS3","SBS5","SBS6","SBS8","SBS10a","SBS10b","SBS13","SBS14","SBS15",
       "SBS17a","SBS17b","SBS18","SBS20","SBS21","SBS26","SBS28","SBS30","SBS40a","SBS44","SBS88","SBS93"]
ETIO={"SBS1":"clock/age","SBS5":"clock/age","SBS40a":"clock/flat","SBS18":"ROS/oxidative",
 "SBS2":"APOBEC","SBS13":"APOBEC","SBS6":"MMRd/MSI","SBS15":"MMRd/MSI","SBS20":"MMRd/MSI",
 "SBS21":"MMRd/MSI","SBS26":"MMRd/MSI","SBS44":"MMRd/MSI","SBS14":"MMRd+POLE","SBS10a":"POLE",
 "SBS10b":"POLE","SBS28":"POLE-assoc","SBS88":"colibactin","SBS17a":"SBS17a","SBS17b":"5FU/SBS17b",
 "SBS3":"HRd","SBS8":"unknown/DSB","SBS30":"BER/NTHL1","SBS93":"unknown"}
# load reference
lines=open(COSMIC).read().splitlines(); hdr=lines[0].split("\t")
sigs=[s for s in PANEL if s in hdr]; idx=[hdr.index(s) for s in sigs]
CH=[]; W=[]   # W[channel][sig]
for ln in lines[1:]:
    f=ln.split("\t"); CH.append(f[0]); W.append([float(f[i]) for i in idx])
K=len(sigs); M=len(CH)
def nnls(v):
    h=[1.0]*K
    for _ in range(2000):
        Wh=[sum(W[m][k]*h[k] for k in range(K)) for m in range(M)]
        for k in range(K):
            num=sum(W[m][k]*v[m] for m in range(M))
            den=sum(W[m][k]*Wh[m] for m in range(M))+1e-12
            h[k]*=num/den
    return h
def cosine(a,b):
    da=math.sqrt(sum(x*x for x in a)); db=math.sqrt(sum(x*x for x in b))
    return sum(x*y for x,y in zip(a,b))/(da*db+1e-12)
rows=open(CAT).read().splitlines(); chh=rows[0].split("\t")[2:]
order=[chh.index(c) for c in CH]   # align catalog cols to reference channel order
print(f"{'sample':40s} {'nSNV':>5s} {'cos':>5s}  signature exposures (% >=5)")
print("-"*120)
for ln in rows[1:]:
    f=ln.split("\t"); s=f[0]; n=int(f[1]); cnts=[float(x) for x in f[2:]]
    v=[cnts[order[m]] for m in range(M)]
    tot=sum(v)
    if tot<10:
        print(f"{s:40s} {n:5d}   n/a  (too few SNVs to fit)"); continue
    h=nnls(v); recon=[sum(W[m][k]*h[k] for k in range(K)) for m in range(M)]
    cos=cosine(v,recon); hs=sum(h)+1e-12
    exp=sorted([(100*h[k]/hs,sigs[k]) for k in range(K)],reverse=True)
    txt=", ".join(f"{sg} {p:.0f}% [{ETIO.get(sg,'')}]" for p,sg in exp if p>=5)
    print(f"{s:40s} {n:5d} {cos:5.2f}  {txt}")
