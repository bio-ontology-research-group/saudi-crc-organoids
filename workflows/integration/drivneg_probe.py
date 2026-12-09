#!/usr/bin/env python3
"""Driver-hunt probe for the driver-negative MSS tumours CRC-18 and CRC-19.

Three orthogonal tests, all from data already on disk (no canonical-list filtering):
  A. Full impactful somatic variant scan (Mutect2+VEP, PASS, IMPACT HIGH/MODERATE,
     gnomAD<1%) against an EXPANDED CRC/WNT driver set -> did we miss a non-canonical driver?
  B. WNT-target expression (TPM, cancer vs normal) -> is WNT ON (ligand-driven, e.g. RSPO)
     or OFF (WNT-independent / OXPHOS)?
  C. CNVkit per-gene log2 at APC/TP53/RNF43/RSPO/SMAD4/AMER1 -> structural/CN loss
     invisible to SNV calling?

Pure stdlib. Usage: drivneg_probe.py <analysis_dir> <out_dir>
"""
import sys, os, gzip, glob, statistics

A, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)

# Expanded CRC driver + WNT-pathway gene set (superset of the canonical APC/TP53/KRAS list)
DRIVERS = set("""APC TP53 KRAS NRAS HRAS BRAF PIK3CA PIK3R1 PTEN SMAD4 SMAD2 SMAD3 FBXW7
TCF7L2 SOX9 ARID1A ARID1B CTNNB1 RNF43 ZNRF3 RSPO1 RSPO2 RSPO3 AXIN1 AXIN2 AMER1 FAM123B
ACVR2A ACVR1B BMPR1A GNAS ERBB2 ERBB3 ERBB4 EGFR MAP2K1 NF1 POLE POLD1 MLH1 MSH2 MSH6 PMS2
EPCAM CDH1 CTCF ATM KMT2D KMT2C TGFBR2 MSH3 BCL9 CDC73 GREM1 CDKN2A IDH1 MYC LRP5 LRP6
DKK1 DKK4 SFRP1 TLE3 CREBBP EP300 KMT2A NCOR1 PCBP1 B2M JAK1 JAK2 PTPRT PTPRK""".split())

KEYLOCI = ["APC","TP53","KRAS","SMAD4","RNF43","ZNRF3","RSPO2","RSPO3","AXIN2","AMER1",
           "FBXW7","PTEN","PIK3CA","CTNNB1","TCF7L2","ARID1A","SOX9","MYC","ERBB2","BRAF"]

IMPACT_RANK = {"HIGH":3,"MODERATE":2,"LOW":1,"MODIFIER":0}

def csq_format(path):
    with gzip.open(path,"rt") as fh:
        for ln in fh:
            if ln.startswith("##INFO=<ID=CSQ") and "Format:" in ln:
                fmt = ln.split("Format:")[1].strip().rstrip('">').strip()
                return fmt.split("|")
            if ln.startswith("#CHROM"): break
    return None

def fnum(x):
    try: return float(x)
    except: return None

def scan_vcf(path):
    """Yield (gene, impact, consequence, hgvsp, gnomad_af, tumor_af) for PASS somatic, severe."""
    cols = csq_format(path)
    if not cols: return
    i_sym, i_imp, i_csq = cols.index("SYMBOL"), cols.index("IMPACT"), cols.index("Consequence")
    i_hgvsp = cols.index("HGVSp"); i_canon = cols.index("CANONICAL")
    i_gna = cols.index("gnomADe_AF") if "gnomADe_AF" in cols else None
    with gzip.open(path,"rt") as fh:
        fmtkeys = None
        for ln in fh:
            if ln.startswith("#"):
                if ln.startswith("#CHROM"):
                    samples = ln.rstrip("\n").split("\t")[9:]
                continue
            f = ln.rstrip("\n").split("\t")
            if f[6] != "PASS": continue
            info = f[7]
            csq = None
            for kv in info.split(";"):
                if kv.startswith("CSQ="): csq = kv[4:]; break
            if not csq: continue
            # tumour AF = FORMAT AF of first sample (tumour in T-vs-N)
            fmt = f[8].split(":"); taf = None
            if "AF" in fmt:
                taf = fnum(f[9].split(":")[fmt.index("AF")].split(",")[0])
            # pick best transcript: CANONICAL=YES else most severe impact
            best = None; bestrank = -1
            for tr in csq.split(","):
                parts = tr.split("|")
                if len(parts) <= max(i_sym,i_imp,i_canon): continue
                imp = parts[i_imp]; rank = IMPACT_RANK.get(imp,0)
                canon = 2 if parts[i_canon]=="YES" else 0
                score = canon*10 + rank
                if score > bestrank:
                    bestrank = score; best = parts
            if not best: continue
            imp = best[i_imp]
            if imp not in ("HIGH","MODERATE"): continue
            gna = fnum(best[i_gna]) if (i_gna is not None and best[i_gna]) else None
            if gna is not None and gna >= 0.01: continue   # drop common germline
            yield (best[i_sym], imp, best[i_csq],
                   best[i_hgvsp] if len(best)>i_hgvsp else "",
                   "" if gna is None else f"{gna:.4g}",
                   "" if taf is None else f"{taf:.3f}")

# ---------- A. impactful somatic scan ----------
VEP = os.path.join(A,"wes/annotation/mutect2")
print("="*78)
print("A. IMPACTFUL SOMATIC VARIANTS (Mutect2+VEP, PASS, HIGH/MODERATE, gnomAD<1%)")
print("="*78)
summary = {}
for d in sorted(glob.glob(VEP+"/CRC-18_cancer*")+glob.glob(VEP+"/CRC-19_cancer*")):
    fs = glob.glob(d+"/*.filtered_VEP.ann.vcf.gz")
    if not fs: continue
    s = os.path.basename(d)
    rows = sorted(set(scan_vcf(fs[0])))
    genes = sorted({r[0] for r in rows if r[0]})
    drv = [r for r in rows if r[0] in DRIVERS]
    with open(os.path.join(OUT, s+".impact.tsv"),"w") as o:
        o.write("gene\timpact\tconsequence\tHGVSp\tgnomADe_AF\ttumor_AF\n")
        for r in rows: o.write("\t".join(r)+"\n")
    summary[s] = (len(genes), drv)
    print(f"\n### {s}")
    print(f"  total impactful somatic genes: {len(genes)}")
    print(f"  >>> EXPANDED-driver-set hits ({len(drv)}):")
    if drv:
        for g,imp,csq,hgvsp,gna,taf in drv:
            print(f"      {g:8s} {imp:8s} {csq:28s} {hgvsp:20s} AF={taf}")
    else:
        print("      (none)")

# ---------- B. WNT-target expression ----------
print("\n"+"="*78)
print("B. WNT-TARGET / KEY-GENE EXPRESSION (TPM, cancer vs normal)")
print("="*78)
tpm = os.path.join(A,"rna/star_salmon/salmon.merged.gene_tpm.tsv")
WNT = ["AXIN2","LGR5","RNF43","ASCL2","NKD1","NOTUM","SP5","TCF7","EPHB2","SOX9","MYC",
       "CCND1","BMP4","LGR4","ZNRF3","RSPO2","RSPO3","CTNNB1","APC","TP53","DKK1","SOX4"]
with open(tpm) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    def col(sub):
        for i,c in enumerate(hdr):
            if sub in c: return i
        return None
    c18oc,c18on = col("CRC-18_cancerOrganoid"), col("CRC-18_normalOrganoid")
    c18tc,c18tn = col("CRC-18_cancerTissue"),  col("CRC-18_normalTissue")
    c19oc1,c19oc2,c19on = col("M-25-1233"), col("M-25-1234"), col("CRC-19_normalOrganoid")
    print(f"{'gene':8s} | C18org can/norm | C18tis can/norm | C19org can(mean)/norm")
    rowmap = {}
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        rowmap[f[1]] = f
    for g in WNT:
        f = rowmap.get(g)
        if not f:
            print(f"{g:8s} | (not found)"); continue
        def v(i): return fnum(f[i]) or 0.0
        c19c = statistics.mean([v(c19oc1),v(c19oc2)])
        print(f"{g:8s} | {v(c18oc):7.1f}/{v(c18on):<7.1f}| {v(c18tc):7.1f}/{v(c18tn):<7.1f}| {c19c:7.1f}/{v(c19on):<7.1f}")

# ---------- C. CNVkit per-gene log2 ----------
print("\n"+"="*78)
print("C. CNVkit PER-GENE log2 AT KEY LOCI (negative<=-0.4 ~ loss, positive ~ gain)")
print("="*78)
CNV = os.path.join(A,"wes/variant_calling/cnvkit")
for pair in sorted(glob.glob(CNV+"/CRC-18_cancer*_vs_*")+glob.glob(CNV+"/CRC-19_cancer*_vs_*")):
    gm = glob.glob(pair+"/*.genemetrics.tsv")
    if not gm: continue
    s = os.path.basename(pair).split("_vs_")[0]
    vals = {}
    with open(gm[0]) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        gi, li, di = h.index("gene"), h.index("log2"), h.index("depth")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if f[gi] in KEYLOCI: vals[f[gi]] = (fnum(f[li]), fnum(f[di]))
    cells = []
    for g in KEYLOCI:
        if g in vals and vals[g][0] is not None:
            cells.append(f"{g}={vals[g][0]:+.2f}")
    print(f"\n### {s}\n  " + "  ".join(cells) if cells else f"\n### {s}\n  (no key loci in genemetrics)")

print("\nDONE. Per-sample impact TSVs in", OUT)
