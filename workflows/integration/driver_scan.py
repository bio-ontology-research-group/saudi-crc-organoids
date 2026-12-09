#!/usr/bin/env python3
"""Scan VEP-annotated Mutect2 VCFs for driver-gene mutations in any sample(s).
Reports every record touching an (expanded) CRC/cancer driver gene: FILTER, IMPACT, consequence,
HGVSp, gnomAD AF, tumour AF, normal AF. Usage: driver_scan.py <analysis_dir> <sample_glob> [gene ...]
e.g. driver_scan.py /…/analysis CRC-17_cancerTissue"""
import sys, os, gzip, glob
A=sys.argv[1]; SG=sys.argv[2]
GENES=set(sys.argv[3:]) or set("""APC TP53 KRAS NRAS HRAS BRAF PIK3CA PIK3R1 PTEN SMAD4 SMAD2 SMAD3
FBXW7 TCF7L2 SOX9 ARID1A ARID1B CTNNB1 RNF43 ZNRF3 RSPO1 RSPO2 RSPO3 AXIN1 AXIN2 AMER1 FAM123B
ACVR2A ACVR1B BMPR1A GNAS ERBB2 ERBB3 ERBB4 EGFR MAP2K1 MAP3K1 NF1 POLE POLD1 MLH1 MSH2 MSH6 PMS2
EPCAM CDH1 CTCF ATM KMT2D KMT2C TGFBR2 MSH3 BCL9 CDC73 GREM1 CDKN2A IDH1 MYC LRP5 LRP6 BCOR
ROBO2 B2M JAK1 JAK2 PTPRT PTPRK CASP8 TGFBR1 RBM10 ELF3 CCND1""".split())
VEP=os.path.join(A,"wes/annotation/mutect2")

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
    iH=c.index("HGVSp"); iCan=c.index("CANONICAL"); iG=c.index("gnomADe_AF") if "gnomADe_AF" in c else None
    out=[]
    with gzip.open(p,"rt") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            f=ln.rstrip("\n").split("\t")
            csq=[kv[4:] for kv in f[7].split(";") if kv.startswith("CSQ=")]
            if not csq: continue
            for g in GENES:
                if ("|%s|"%g) not in f[7]: continue
                best=None
                for tr in csq[0].split(","):
                    pp=tr.split("|")
                    if len(pp)<=max(iS,iCan) or pp[iS]!=g: continue
                    if best is None or pp[iCan]=="YES": best=pp
                if not best: continue
                fmt=f[8].split(":")
                def af(col): return fn(col.split(":")[fmt.index("AF")].split(",")[0]) if "AF" in fmt else None
                taf=af(f[9]); naf=af(f[10]) if len(f)>10 else None
                gna=best[iG] if (iG is not None and best[iG]) else "."
                out.append((g,best[iI],f[6],best[iC],best[iH] or ".",gna,
                            "." if taf is None else f"{taf:.3f}","." if naf is None else f"{naf:.3f}"))
                break
    return out

for d in sorted(glob.glob(VEP+"/"+SG+"*_vs_*")):
    fs=glob.glob(d+"/*.filtered_VEP.ann.vcf.gz")
    if not fs: continue
    s=os.path.basename(d).split("_vs_")[0]
    print("="*100); print(s); print("="*100)
    rows=scan(fs[0])
    if not rows: print("  (no driver-gene records)"); continue
    pas=[r for r in rows if r[2]=="PASS"]
    print("  -- PASS (somatic) --")
    for r in pas: print(f"    {r[0]:8s} {r[1]:9s} {r[3]:26s} {r[4]:18s} gnomAD={r[5]:8s} tumAF={r[6]} normAF={r[7]}")
    if not pas: print("    (none PASS)")
    print("  -- non-PASS (filtered; FILTER shown) --")
    for r in rows:
        if r[2]!="PASS": print(f"    {r[0]:8s} {r[1]:9s} {r[3]:24s} {r[4]:16s} tumAF={r[6]} normAF={r[7]}  FILTER={r[2]}")
