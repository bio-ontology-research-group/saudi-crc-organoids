#!/usr/bin/env python3
"""De-mask somatic drivers hidden by a tumour-contaminated matched normal.
A truncal somatic driver present in a contaminated normal is filtered by Mutect2 as 'germline'. Using a
PROVEN-NORMAL reference (e.g. an overgrowth organoid) as a clean germline proxy, we re-examine the
tumour's NON-PASS (germline-filtered) calls: any HIGH/MODERATE, rare variant in an OncoKB driver gene
that is present in the tumour but absent (alt~0) in the proven-normal sample is a masked somatic driver.
Usage: demask_drivers.py <analysis_dir> <ref.fasta> <tumour_vcf_dir_glob> <proven_normal.cram>
Pure stdlib + samtools. Prints candidate masked drivers with proven-normal pileup support."""
import sys, os, gzip, glob, subprocess
A, REF, VCFGLOB, NORMCRAM = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
DB=set()
for ln in open(os.path.join(os.path.dirname(__file__),"oncokb_genes.tsv")):
    f=ln.split("\t");
    if f[0]!="gene": DB.add(f[0])
def cols(p):
    with gzip.open(p,"rt") as fh:
        for ln in fh:
            if ln.startswith("##INFO=<ID=CSQ") and "Format:" in ln:
                return ln.split("Format:")[1].strip().rstrip('">').strip().split("|")
            if ln.startswith("#CHROM"): break
def fn(x):
    try: return float(x)
    except: return None
def normal_altfrac(chrom,pos,ref,alt):
    # pileup the proven-normal at the exact locus
    r=subprocess.run(["samtools","mpileup","-B","-q","1","-Q","13","-f",REF,"-r",f"{chrom}:{pos}-{pos}",NORMCRAM],
                     capture_output=True,text=True)
    if not r.stdout.strip(): return (0,0)
    p=r.stdout.split("\t")
    if len(p)<5: return (0,0)
    dp=int(p[3]); bases=p[4].upper(); a=alt.upper()
    # count alt for SNV; for indel approximate by +/- markers
    if len(ref)==1 and len(alt)==1:
        ac=bases.count(a)
    else:
        ac=bases.count("+")+bases.count("-")
    return (ac,dp)
vcf=glob.glob(VCFGLOB)
print(f"{'locus':20s} {'gene':8s} {'consequence':20s} {'HGVSp':14s} {'tumAF':>6s} {'FILTER':24s} normAF(alt/dp)")
print("-"*120)
n=0
for v in vcf:
    c=cols(v); iS,iI,iC=c.index("SYMBOL"),c.index("IMPACT"),c.index("Consequence")
    iH=c.index("HGVSp"); iCan=c.index("CANONICAL"); iG=c.index("gnomADe_AF")
    with gzip.open(v,"rt") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            f=ln.rstrip("\n").split("\t")
            if f[6]=="PASS": continue                       # only re-examine filtered calls
            if "germline" not in f[6] and "normal" not in f[6] and "panel_of_normals" not in f[6]: continue
            csq=[kv[4:] for kv in f[7].split(";") if kv.startswith("CSQ=")]
            if not csq: continue
            best=None
            for tr in csq[0].split(","):
                p=tr.split("|")
                if len(p)<=max(iS,iCan): continue
                if best is None or p[iCan]=="YES": best=p
            if not best or best[iS] not in DB or best[iI] not in ("HIGH","MODERATE"): continue
            gna=fn(best[iG]);
            if gna is not None and gna>=0.01: continue
            fmt=f[8].split(":"); taf=fn(f[9].split(":")[fmt.index("AF")].split(",")[0]) if "AF" in fmt else None
            ac,dp=normal_altfrac(f[0],f[1],f[3],f[4])
            naf=ac/dp if dp else 0
            flag=" <== MASKED SOMATIC" if (naf<0.05 and (taf or 0)>0.1) else ""
            print(f"{f[0]+':'+f[1]:20s} {best[iS]:8s} {best[iC][:20]:20s} {(best[iH] or '.').split(':')[-1][:14]:14s} {('' if taf is None else f'{taf:.2f}'):>6s} {f[6][:24]:24s} {ac}/{dp}{flag}")
            n+=1
print(f"\n{n} germline-filtered OncoKB-gene candidates examined")
