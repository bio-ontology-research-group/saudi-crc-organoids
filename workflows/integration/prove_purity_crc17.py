#!/usr/bin/env python3
"""Prove CRC-17 tissue is purity-limited (tumour present, dilute) vs tumour-free, by tumour-informed
aggregation. Take the organoid's PASS somatic SNVs (the tumour 'fingerprint'); pileup the exact alt
allele of each in tissue and normal; test whether tissue carries a statistically significant aggregate
excess of tumour alleles over the matched-normal error background. Estimate purity from het-clonal
sites (organoid AF 0.25-0.7): expected tissue VAF = purity/2. Requires bcftools on PATH.
Usage: prove_purity_crc17.py <analysis_dir> <workdir>"""
import sys, os, glob, subprocess, math
A, WD = sys.argv[1], sys.argv[2]
os.makedirs(WD, exist_ok=True)
REF="/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta"
PRE=os.path.join(A,"wes/preprocessing/recalibrated"); VC=os.path.join(A,"wes/variant_calling/mutect2")
def sh(c): return subprocess.run(c,shell=True,capture_output=True,text=True).stdout

orgvcf=glob.glob(VC+"/CRC-17_cancerOrganoid_M-26-0011_vs_*/*.mutect2.filtered.vcf.gz")[0]
raw=sh(f"bcftools view -f PASS -v snps {orgvcf} 2>/dev/null | bcftools norm -m- -f {REF} 2>/dev/null | "
       f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%AF ]\\n' 2>/dev/null")
key={}; clonal=set()
for ln in raw.splitlines():
    f=ln.split("\t")
    if len(f)<5 or len(f[2])!=1 or len(f[3])!=1: continue
    try: af=float(f[4].split()[0])
    except: af=None
    k=f"{f[0]}:{f[1]}"; key[k]=f[3]
    if af is not None and 0.25<=af<=0.70: clonal.add(k)
with open(WD+"/regions.tsv","w") as o:
    for k in key: o.write(k.replace(":","\t")+"\n")
print(f"organoid PASS somatic SNV fingerprint: {len(key)} sites ({len(clonal)} het-clonal AF 0.25-0.70)\n")

def pileup(sample):
    cram=glob.glob(f"{PRE}/{sample}/*.recal.cram")
    if not cram: return None
    out=sh(f"bcftools mpileup -B -d 20000 -q 1 -Q 13 -a FORMAT/AD -R {WD}/regions.tsv -f {REF} {cram[0]} 2>/dev/null | "
           f"bcftools norm -m- -f {REF} 2>/dev/null | bcftools query -f '%CHROM:%POS\\t%ALT\\t[%AD]\\t[%DP]\\n' 2>/dev/null")
    dp={}; alt={}
    for ln in out.splitlines():
        f=ln.split("\t")
        if len(f)<4: continue
        k=f[0]
        try: dp[k]=max(dp.get(k,0),int(f[3]))
        except: pass
        if k in key and f[1]==key[k]:
            try: alt[k]=int(f[2].split(",")[1])
            except: pass
    return dp,alt

samples={"organoid M-26-0011 [+ctrl]":"CRC-17_cancerOrganoid_M-26-0011",
         "tissue tumour-piece M-26-0013":"CRC-17_cancerTissue_M-26-0013",
         "tissue poor-piece M-25-1203":"CRC-17_cancerTissue_M-25-1203",
         "normal M-25-1202 [bkgd]":"CRC-17_normalTissue_M-25-1202"}
res={}
for lab,s in samples.items():
    pu=pileup(s)
    if not pu: continue
    dp,alt=pu
    cov=[k for k in key if dp.get(k,0)>=10]
    cl=[k for k in cov if k in clonal]
    res[lab]=(len(cov), sum(dp[k] for k in cov), sum(alt.get(k,0) for k in cov),
              sum(1 for k in cov if alt.get(k,0)>=1),
              sum(dp[k] for k in cl), sum(alt.get(k,0) for k in cl))

nlab="normal M-25-1202 [bkgd]"
ncov,ndp,nalt,nnz,ncldp,nclalt=res[nlab]; e=nalt/ndp if ndp else 0
print(f"{'sample':32s} {'nsite':>5s} {'depth':>7s} {'alt':>5s} {'aggVAF':>7s} {'>=1':>4s}  test_vs_normal / purity")
for lab in samples:
    if lab not in res: continue
    n,dpt,altt,nz,cldp,clalt=res[lab]; vaf=altt/dpt if dpt else 0
    if lab==nlab:
        v=f"error baseline e={e:.4f} ({altt}/{dpt})"
    else:
        exp=e*dpt; z=(altt-exp)/math.sqrt(exp) if exp>0 else float('inf')
        clvaf=clalt/cldp if cldp else 0; pur=max(0.0,2*(clvaf-e))
        v=f"obs {altt} vs exp {exp:.1f}  z={z:.0f}  | het-clonal VAF={clvaf:.4f} -> purity~{pur*100:.1f}%"
    print(f"{lab:32s} {n:5d} {dpt:7d} {altt:5d} {vaf:7.4f} {nz:4d}  {v}")
print("\nProof logic: the tissue is pileup'd at the EXACT alt alleles of hundreds of organoid somatic")
print("SNVs. If those alleles appear far above the matched-normal error rate across many independent")
print("sites, that excess cannot be sequencing noise -> the tumour clone is present but dilute")
print("(purity-limited). A tumour-free sample tracks the normal baseline.")
