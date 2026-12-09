#!/usr/bin/env python3
"""Tumour-informed aggregation: test whether query sample(s) carry a reference tumour's somatic SNV
fingerprint above the matched-normal error background. Proves tumour presence (purity-limited) or
absence (e.g. organoid overgrowth) at <1% fractions that per-site calling cannot resolve.
The matched normal is auto-derived from the fingerprint sample's <sample>_vs_<NORMAL> Mutect2 dir.
Requires bcftools on PATH.
Usage: prove_purity.py <analysis_dir> <workdir> <fingerprint_sample> <query_sample> [query_sample...]"""
import sys, os, glob, subprocess, math
A, WD = sys.argv[1], sys.argv[2]; FP=sys.argv[3]; QUERIES=sys.argv[4:]
os.makedirs(WD, exist_ok=True)
REF="/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta"
PRE=os.path.join(A,"wes/preprocessing/recalibrated"); VC=os.path.join(A,"wes/variant_calling/mutect2")
def sh(c): return subprocess.run(c,shell=True,capture_output=True,text=True).stdout

fpdir=glob.glob(VC+f"/{FP}_vs_*")[0]
NORMAL=os.path.basename(fpdir).split("_vs_")[1]
fpvcf=glob.glob(fpdir+"/*.mutect2.filtered.vcf.gz")[0]
raw=sh(f"bcftools view -f PASS -v snps {fpvcf} 2>/dev/null | bcftools norm -m- -f {REF} 2>/dev/null | "
       f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%AF ]\\n' 2>/dev/null")
key={}; clonal=set()
for ln in raw.splitlines():
    f=ln.split("\t")
    if len(f)<5 or len(f[2])!=1 or len(f[3])!=1: continue
    try: af=float(f[4].split()[0])
    except: af=None
    k=f"{f[0]}:{f[1]}"; key[k]=f[3]
    if af is not None and 0.25<=af<=0.70: clonal.add(k)
with open(WD+"/reg.tsv","w") as o:
    for k in key: o.write(k.replace(":","\t")+"\n")
print(f"fingerprint = {FP}  (normal background = {NORMAL})")
print(f"  {len(key)} PASS somatic SNV sites ({len(clonal)} het-clonal AF0.25-0.70)\n")

def pileup(sample):
    cram=glob.glob(f"{PRE}/{sample}/*.recal.cram")
    if not cram: return None
    out=sh(f"bcftools mpileup -B -d 20000 -q 1 -Q 13 -a FORMAT/AD -R {WD}/reg.tsv -f {REF} {cram[0]} 2>/dev/null | "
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

order=[(FP+" [+ctrl]",FP)]+[(q,q) for q in QUERIES]+[(NORMAL+" [bkgd]",NORMAL)]
pdata={lab:pileup(s) for lab,s in order}
# germline-clean fingerprint: keep sites where matched normal has 0 alt reads at depth>=15
nlab=NORMAL+" [bkgd]"; ndp,nalt=pdata[nlab]
clean={k for k in key if ndp.get(k,0)>=15 and nalt.get(k,0)==0}
print(f"  germline-clean fingerprint (normal alt=0, dp>=15): {len(clean)} of {len(key)} sites\n")
agg={}
for lab,_ in order:
    if pdata[lab] is None: continue
    dp,alt=pdata[lab]; cov=[k for k in clean if dp.get(k,0)>=10]; cl=[k for k in cov if k in clonal]
    agg[lab]=(len(cov),sum(dp[k] for k in cov),sum(alt.get(k,0) for k in cov),
              sum(1 for k in cov if alt.get(k,0)>=1),sum(dp[k] for k in cl),sum(alt.get(k,0) for k in cl))
# residual error floor: normal alt over clean sites (should be ~0); use max with a Q13 floor 5e-4
e=max(agg[nlab][2]/agg[nlab][1] if agg[nlab][1] else 0, 5e-4)
print(f"{'sample':38s} {'nsite':>5s} {'depth':>7s} {'alt':>5s} {'aggVAF':>7s} {'>=1':>4s}  verdict")
for lab,_ in order:
    if lab not in agg: continue
    n,dpt,altt,nz,cldp,clalt=agg[lab]; vaf=altt/dpt if dpt else 0
    if lab==nlab:
        v=f"error baseline e={e:.4f}"
    else:
        exp=e*dpt; z=(altt-exp)/math.sqrt(exp) if exp>0 else float('inf')
        clvaf=clalt/cldp if cldp else 0; pur=max(0.0,2*(clvaf-e))
        sig = "TUMOUR PRESENT" if z>=4 else ("absent (~normal)" if z<3 else "weak")
        v=f"obs {altt} vs exp {exp:.0f}  z={z:.0f}  {sig}  ~purity {pur*100:.1f}%"
    print(f"{lab:38s} {n:5d} {dpt:7d} {altt:5d} {vaf:7.4f} {nz:4d}  {v}")
