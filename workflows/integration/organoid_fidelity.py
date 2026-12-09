#!/usr/bin/env python3
"""Cohort PDO-fidelity / overgrowth QC.
For every cancer organoid: genome-wide copy-number burden (FGA, CIN proxy), the best matched
cancer-tissue FGA, and the count of PASS HIGH/MODERATE somatic genes present in the organoid but
absent from ALL matched cancer-tissue VCFs ("organoid-private", i.e. culture-acquired / drift).
A faithful tumour organoid is aneuploid like its tumour; a flat-diploid organoid whose tumour
tissue is aneuploid indicates normal-crypt overgrowth. Pure stdlib.
Usage: organoid_fidelity.py <analysis_dir> <out_tsv>"""
import sys, os, glob, gzip
A, OUT = sys.argv[1], sys.argv[2]
CNV = os.path.join(A,"wes/variant_calling/cnvkit")
VEP = os.path.join(A,"wes/annotation/mutect2")

def fga(callcns):
    tot=alt=0
    with open(callcns) as fh:
        h=fh.readline().rstrip("\n").split("\t"); ci,si,ei,cni=h.index("chromosome"),h.index("start"),h.index("end"),h.index("cn")
        for ln in fh:
            f=ln.rstrip("\n").split("\t")
            if f[ci] in ("chrX","chrY") or "_" in f[ci] or f[ci]=="chrM": continue
            L=int(f[ei])-int(f[si])
            try: cn=int(f[cni])
            except: continue
            tot+=L
            if cn!=2: alt+=L
    return alt/tot if tot else None

def csq_cols(path):
    with gzip.open(path,"rt") as fh:
        for ln in fh:
            if ln.startswith("##INFO=<ID=CSQ") and "Format:" in ln:
                return ln.split("Format:")[1].strip().rstrip('">').strip().split("|")
            if ln.startswith("#CHROM"): break

def genes_pass_impact(path, impacts=("HIGH","MODERATE"), only_pass=True):
    cols=csq_cols(path); iS,iI=cols.index("SYMBOL"),cols.index("IMPACT")
    out=set()
    with gzip.open(path,"rt") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            f=ln.rstrip("\n").split("\t")
            if only_pass and f[6]!="PASS": continue
            csq=[kv[4:] for kv in f[7].split(";") if kv.startswith("CSQ=")]
            if not csq: continue
            for tr in csq[0].split(","):
                p=tr.split("|")
                if len(p)>max(iS,iI) and p[iI] in impacts and p[iS]: out.add(p[iS])
    return out

def all_genes(path):  # any gene touched, any filter (for subtraction)
    cols=csq_cols(path); iS=cols.index("SYMBOL"); out=set()
    with gzip.open(path,"rt") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            f=ln.rstrip("\n").split("\t")
            for kv in f[7].split(";"):
                if kv.startswith("CSQ="):
                    for tr in kv[4:].split(","):
                        p=tr.split("|")
                        if len(p)>iS and p[iS]: out.add(p[iS])
    return out

# map patient -> {organoid dirs, tissue dirs}
pat={}
for d in glob.glob(VEP+"/CRC-*cancer*_vs_*"):
    name=os.path.basename(d); p=name.split("_")[0]
    pat.setdefault(p,{"org":[],"tis":[]})
    (pat[p]["org"] if "Organoid" in name else pat[p]["tis"]).append(d)

def fga_for(sampledir):
    cc=glob.glob(CNV+"/"+os.path.basename(sampledir)+"/*.call.cns")
    return fga(cc[0]) if cc else None

rows=[["patient","organoid","organoid_FGA","best_tissue_FGA","organoid_private_HI_genes","verdict"]]
print(f"{'organoid':46s} {'org_FGA':>8s} {'tis_FGA':>8s} {'privHI':>7s}  verdict")
for p in sorted(pat):
    tis_fgas=[x for x in (fga_for(t) for t in pat[p]["tis"]) if x is not None]
    best_tis=max(tis_fgas) if tis_fgas else None
    # union of all genes (any filter) across matched tissue
    tis_genes=set()
    for t in pat[p]["tis"]:
        f=glob.glob(t+"/*.filtered_VEP.ann.vcf.gz")
        if f: tis_genes|=all_genes(f[0])
    for od in pat[p]["org"]:
        of=fga_for(od)
        f=glob.glob(od+"/*.filtered_VEP.ann.vcf.gz")
        priv = genes_pass_impact(f[0]) - tis_genes if f else set()
        # verdict
        if of is None: v="?"
        elif of>=0.10: v="faithful (aneuploid)"
        elif best_tis is not None and best_tis>=0.10 and of<0.06: v="OVERGROWTH-suspected (flat organoid, aneuploid tumour)"
        elif of<0.06: v="flat (check MSI vs overgrowth)"
        else: v="low-CIN"
        oname=os.path.basename(od).split("_vs_")[0]
        rows.append([p, oname, f"{of:.3f}" if of is not None else "NA",
                     f"{best_tis:.3f}" if best_tis is not None else "NA", str(len(priv)), v])
        print(f"{oname:46s} {of if of is not None else -1:8.3f} {best_tis if best_tis else -1:8.3f} {len(priv):7d}  {v}")
        if p in ("CRC-18","CRC-19"):
            print(f"     organoid-private HIGH/MODERATE genes ({len(priv)}): {', '.join(sorted(priv))}")

with open(OUT,"w") as o:
    for r in rows: o.write("\t".join(r)+"\n")
print("\nwrote",OUT)
