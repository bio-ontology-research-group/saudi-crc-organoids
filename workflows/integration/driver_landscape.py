#!/usr/bin/env python3
"""Cohort somatic driver landscape, cross-referenced against the OncoKB cancer-gene database
(geneType ONCOGENE/TSG, Cancer Gene Census, Vogelstein). Per patient, the gate-validated tumour
sample with the most tumour content is scanned for PASS HIGH/MODERATE somatic variants (gnomAD<1%)
in OncoKB driver genes. Pure stdlib. Usage: driver_landscape.py <analysis_dir>"""
import sys, os, gzip, glob
A=sys.argv[1]; VEP=os.path.join(A,"wes/annotation/mutect2"); CNV=os.path.join(A,"wes/variant_calling/cnvkit")
# OncoKB DB
DB={}
for ln in open(os.path.join(os.path.dirname(__file__),"oncokb_genes.tsv")):
    f=ln.rstrip("\n").split("\t")
    if f[0]=="gene": continue
    DB[f[0]]=(f[1],f[2],f[3])  # geneType, CGC, vogelstein
def fga(cc):
    tot=alt=0
    with open(cc) as fh:
        h=fh.readline().rstrip("\n").split("\t"); ci,si,ei,cni=h.index("chromosome"),h.index("start"),h.index("end"),h.index("cn")
        for ln in fh:
            f=ln.rstrip("\n").split("\t")
            if f[ci] in ("chrX","chrY","chrM") or "_" in f[ci]: continue
            try: cn=int(f[cni])
            except: continue
            L=int(f[ei])-int(f[si]); tot+=L
            if cn!=2: alt+=L
    return alt/tot if tot else 0
def cols(p):
    with gzip.open(p,"rt") as fh:
        for ln in fh:
            if ln.startswith("##INFO=<ID=CSQ") and "Format:" in ln:
                return ln.split("Format:")[1].strip().rstrip('">').strip().split("|")
            if ln.startswith("#CHROM"): break
def fn(x):
    try: return float(x)
    except: return None
def scan(p):
    c=cols(p); iS,iI,iC=c.index("SYMBOL"),c.index("IMPACT"),c.index("Consequence")
    iH=c.index("HGVSp"); iCan=c.index("CANONICAL"); iG=c.index("gnomADe_AF")
    out=[]
    with gzip.open(p,"rt") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            f=ln.rstrip("\n").split("\t")
            if f[6]!="PASS": continue
            csq=[kv[4:] for kv in f[7].split(";") if kv.startswith("CSQ=")]
            if not csq: continue
            best=None
            for tr in csq[0].split(","):
                p2=tr.split("|")
                if len(p2)<=max(iS,iCan): continue
                if best is None or p2[iCan]=="YES": best=p2
            if not best or best[iS] not in DB: continue
            if best[iI] not in ("HIGH","MODERATE"): continue
            gna=fn(best[iG])
            if gna is not None and gna>=0.01: continue
            fmt=f[8].split(":"); taf=fn(f[9].split(":")[fmt.index("AF")].split(",")[0]) if "AF" in fmt else None
            out.append((best[iS],best[iC],(best[iH] or ".").split(":")[-1], "" if taf is None else f"{taf:.2f}"))
    return out

# choose per-patient tumour sample = highest-FGA cancer sample (most tumour content)
pat={}
for d in glob.glob(VEP+"/*cancer*_vs_*"):
    base=os.path.basename(d).split("_vs_")[0]; p=base.split("_")[0]
    cc=glob.glob(CNV+"/"+os.path.basename(d)+"/*.call.cns")
    if not cc: continue
    pat.setdefault(p,[]).append((fga(cc[0]),base,glob.glob(d+"/*.filtered_VEP.ann.vcf.gz")))
print(f"{'patient':8s} {'tumour sample (highest FGA)':40s} {'OncoKB driver mutations (gene[role/CGC] variant VAF)'}")
print("-"*130)
for p in sorted(pat):
    f,base,vcf=max(pat[p],key=lambda x:x[0])
    if not vcf: continue
    hits=scan(vcf[0])
    seen=set(); items=[]
    for g,cons,hgvsp,vaf in hits:
        if g in seen: continue
        seen.add(g)
        role=DB[g][0].replace("ONCOGENE_AND_TSG","ONC/TSG").replace("ONCOGENE","ONC").replace("INSUFFICIENT_EVIDENCE","?")
        tag=role+("/CGC" if DB[g][1]=="Y" else "")
        items.append(f"{g}[{tag}] {hgvsp}({vaf})")
    print(f"{p:8s} {base:40s} {', '.join(items) if items else '(none PASS — see notes)'}")
