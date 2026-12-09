#!/usr/bin/env python3
"""Confirm/refute candidate drivers: BCOR (CRC-18); ERBB3, ROBO2, MAP3K1 (CRC-19).
Scan every CRC-18/19 cancer VEP VCF with NO impact/frequency filter, reporting every record
touching the gene: sample, locus, FILTER, IMPACT, consequence, HGVSp, gnomAD AF, tumour AF, and
normal-sample AF (to flag germline leakage). Verdict needs: clonal (AF high), somatic (normal~0),
and ideally truncal (in organoid AND matched tissue). Usage: confirm_candidate_drivers.py <analysis_dir> <gene...>"""
import sys, os, gzip, glob
A = sys.argv[1]; GENES = set(sys.argv[2:]) or {"BCOR","ERBB3","ROBO2","MAP3K1"}
VEP = os.path.join(A,"wes/annotation/mutect2")

def csq_cols(path):
    with gzip.open(path,"rt") as fh:
        for ln in fh:
            if ln.startswith("##INFO=<ID=CSQ") and "Format:" in ln:
                return ln.split("Format:")[1].strip().rstrip('">').strip().split("|")
            if ln.startswith("#CHROM"): break
def fnum(x):
    try: return float(x)
    except: return None

def scan(path, gene):
    cols = csq_cols(path)
    iS,iI,iC = cols.index("SYMBOL"),cols.index("IMPACT"),cols.index("Consequence")
    iH = cols.index("HGVSp"); iG = cols.index("gnomADe_AF") if "gnomADe_AF" in cols else None
    iCan = cols.index("CANONICAL")
    rows=[]
    with gzip.open(path,"rt") as fh:
        samples=None
        for ln in fh:
            if ln.startswith("#"):
                if ln.startswith("#CHROM"): samples=ln.rstrip("\n").split("\t")[9:]
                continue
            f=ln.rstrip("\n").split("\t")
            info=f[7]
            if ("|%s|"%gene) not in info: continue
            csq=[kv[4:] for kv in info.split(";") if kv.startswith("CSQ=")]
            if not csq: continue
            best=None
            for tr in csq[0].split(","):
                p=tr.split("|")
                if len(p)<=max(iS,iCan) or p[iS]!=gene: continue
                if best is None or p[iCan]=="YES": best=p
            if not best: continue
            fmt=f[8].split(":")
            def af(col):
                if "AF" not in fmt: return None
                return fnum(col.split(":")[fmt.index("AF")].split(",")[0])
            taf=af(f[9]); naf=af(f[10]) if len(f)>10 else None
            gna = best[iG] if (iG is not None and best[iG]) else "."
            rows.append((f[0]+":"+f[1], f[6], best[iI], best[iC], best[iH] or ".", gna,
                         "." if taf is None else f"{taf:.3f}", "." if naf is None else f"{naf:.3f}"))
    return rows

for gene in sorted(GENES):
    print("="*100)
    print(f"GENE {gene}")
    print("="*100)
    any_hit=False
    for d in sorted(glob.glob(VEP+"/CRC-18_cancer*")+glob.glob(VEP+"/CRC-19_cancer*")):
        fs=glob.glob(d+"/*.filtered_VEP.ann.vcf.gz")
        if not fs: continue
        s=os.path.basename(d).split("_vs_")[0]
        for r in scan(fs[0],gene):
            any_hit=True
            print(f"  {s:34s} {r[0]:16s} FILTER={r[1]:14s} {r[2]:8s} {r[3]:26s} {r[4]:16s} gnomAD={r[5]:8s} tumAF={r[6]} normAF={r[7]}")
    if not any_hit: print("  (no record touching this gene in any CRC-18/19 cancer VCF)")
