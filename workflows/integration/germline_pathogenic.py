#!/usr/bin/env python3
"""Germline cancer-predisposition scan across the cohort normals/bloods (DeepVariant + VEP/ClinVar).
Reports rare (gnomAD<1%) PASS variants in hereditary-CRC genes that are either ClinVar pathogenic/
likely-pathogenic OR high-impact loss-of-function, with zygosity (het/hom — biallelic matters for
recessive MUTYH/NTHL1/CMMRD). Pure stdlib. Usage: germline_pathogenic.py <analysis_dir>"""
import sys, os, gzip, glob
A=sys.argv[1]; VEP=os.path.join(A,"wes/annotation/deepvariant")
PANEL={"MLH1","MSH2","MSH6","PMS2","EPCAM","MSH3",                       # Lynch / MMR
 "APC","MUTYH","NTHL1","POLE","POLD1","AXIN2","GREM1","RNF43","RPS20","BMPR1A","SMAD4","STK11","PTEN", # polyposis/other
 "TP53","CHEK2","ATM","BRCA1","BRCA2","PALB2","BUB1B","CDH1","CDKN2A"}   # broad cancer
LOF={"stop_gained","frameshift_variant","splice_donor_variant","splice_acceptor_variant","start_lost","stop_lost"}
def cols(p):
    with gzip.open(p,"rt") as fh:
        for ln in fh:
            if ln.startswith("##INFO=<ID=CSQ") and "Format:" in ln:
                return ln.split("Format:")[1].strip().rstrip('">').strip().split("|")
            if ln.startswith("#CHROM"): break
def fn(x):
    try: return float(x)
    except: return None
print(f"{'patient':9s} {'gene':7s} {'locus':18s} {'zyg':4s} {'consequence':22s} {'HGVSp':16s} {'gnomAD':>8s}  CLIN_SIG")
print("-"*120)
hits={}
for d in sorted(glob.glob(VEP+"/*")):
    f=glob.glob(d+"/*.deepvariant_VEP.ann.vcf.gz")
    if not f: continue
    samp=os.path.basename(d); pat=samp.split("_")[0]
    c=cols(f[0]); iS,iI,iC=c.index("SYMBOL"),c.index("IMPACT"),c.index("Consequence")
    iH=c.index("HGVSp"); iCan=c.index("CANONICAL"); iCl=c.index("CLIN_SIG"); iG=c.index("gnomADe_AF")
    with gzip.open(f[0],"rt") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            ff=ln.rstrip("\n").split("\t")
            if ff[6]!="PASS": continue
            if not any(("|%s|"%g) in ff[7] for g in PANEL): continue
            csq=[kv[4:] for kv in ff[7].split(";") if kv.startswith("CSQ=")]
            if not csq: continue
            best=None
            for tr in csq[0].split(","):
                p=tr.split("|")
                if len(p)<=max(iS,iCl) or p[iS] not in PANEL: continue
                if best is None or p[iCan]=="YES": best=p
            if not best: continue
            cons=best[iC]; clin=best[iCl]; gna=fn(best[iG])
            patho = "pathogenic" in clin.lower() and "conflicting" not in clin.lower().split("&")[0]
            patho = ("pathogenic" in clin.lower()) and not clin.lower().startswith("benign")
            lof = any(x in cons for x in LOF)
            if not (patho or lof): continue
            if gna is not None and gna>=0.01: continue          # rare only
            # zygosity from GT
            gt=ff[9].split(":")[0].replace("|","/"); zyg="hom" if gt in ("1/1",) else ("het" if "1" in gt else ".")
            rec=(pat,best[iS],ff[0]+":"+ff[1],zyg,cons[:22],(best[iH] or ".")[:16],
                 "." if gna is None else f"{gna:.2g}",clin[:50])
            # de-dup
            k=(pat,rec[1],rec[2])
            if k in hits: continue
            hits[k]=1
            print(f"{rec[0]:9s} {rec[1]:7s} {rec[2]:18s} {rec[3]:4s} {rec[4]:22s} {rec[5]:16s} {rec[6]:>8s}  {rec[7]}")
print(f"\n{len(hits)} rare pathogenic/LoF hits in hereditary-CRC genes across {len(glob.glob(VEP+'/*'))} germline samples")
