#!/usr/bin/env python3
"""Cohort tumour-identity gate. For every cancer sample (organoid AND tissue) decide whether it
actually contains the patient's tumour, using three orthogonal signals so no single failure mode
(low purity, or diploid-MSI) misclassifies:
  1. CIN / aneuploidy  : FGA (autosomal CNVkit cn!=2) >= 0.10
  2. MSI               : MSI-High in cohort_msi.tsv (covers genuinely diploid MSI tumours)
  3. tumour-truncal SNV: shares >=10 PASS somatic SNVs and >=20% of its own PASS SNVs with the
                         patient's reference tumour (the highest-FGA cancer sample, or the MSI
                         sample). Catches a low-CIN MSS tumour that is neither aneuploid nor MSI.
Verdict: TUMOUR if any signal positive; FAIL(normal/tumour-poor) if all negative and flat+MSS;
else EQUIVOCAL. Pure stdlib. Usage: tumour_identity_gate.py <analysis_dir> <out_tsv>"""
import sys, os, glob, gzip
A, OUT = sys.argv[1], sys.argv[2]
CNV=os.path.join(A,"wes/variant_calling/cnvkit"); VEP=os.path.join(A,"wes/annotation/mutect2")
MSI=os.path.join(A,"integration/msi/cohort_msi.tsv")

def fga(cc):
    tot=alt=0
    with open(cc) as fh:
        h=fh.readline().rstrip("\n").split("\t"); ci,si,ei,cni=h.index("chromosome"),h.index("start"),h.index("end"),h.index("cn")
        for ln in fh:
            f=ln.rstrip("\n").split("\t")
            if f[ci] in("chrX","chrY","chrM") or "_" in f[ci]: continue
            try: cn=int(f[cni])
            except: continue
            L=int(f[ei])-int(f[si]); tot+=L
            if cn!=2: alt+=L
    return alt/tot if tot else None

def pass_snvs(vcf):
    keys=set()
    with gzip.open(vcf,"rt") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            f=ln.split("\t")
            if f[6]!="PASS": continue
            if len(f[3])==1 and len(f[4])==1:  # SNV
                keys.add(f"{f[0]}:{f[1]}:{f[3]}:{f[4]}")
    return keys

# MSI status
msi={}
if os.path.exists(MSI):
    for ln in open(MSI):
        p=ln.rstrip("\n").split("\t")
        if len(p)>=7 and p[2]!="sample": msi[p[2]]=p[6]

# gather cancer samples per patient
pat={}
for d in glob.glob(CNV+"/*cancer*_vs_*"):
    base=os.path.basename(d).split("_vs_")[0]; p=base.split("_")[0]
    cc=glob.glob(d+"/*.call.cns")
    vd=glob.glob(VEP+"/"+os.path.basename(d)+"/*.filtered_VEP.ann.vcf.gz")
    if not cc: continue
    pat.setdefault(p,[]).append({"sample":base,"kind":"org" if "Organoid" in base else "tis",
        "fga":fga(cc[0]), "vcf":vd[0] if vd else None,
        "msi":msi.get(base,"NA")})

rows=[["patient","sample","kind","FGA","MSI","n_PASS_SNV","shared_w_ref","truncal_frac","is_ref","GATE"]]
print(f"{'sample':46s} {'kind':4s} {'FGA':>7s} {'MSI':>9s} {'nSNV':>6s} {'share':>6s} {'trunc':>6s}  GATE")
for p in sorted(pat):
    s=pat[p]
    # reference tumour: max FGA; if all flat and an MSI-High exists, use it
    ref=max(s,key=lambda x:x["fga"] or 0)
    if (ref["fga"] or 0)<0.10:
        msih=[x for x in s if x["msi"]=="MSI-High"]
        if msih: ref=msih[0]
    refkeys=pass_snvs(ref["vcf"]) if ref["vcf"] else set()
    for x in s:
        keys=pass_snvs(x["vcf"]) if x["vcf"] else set()
        shared=len(keys & refkeys); tf=shared/len(keys) if keys else 0.0
        is_ref = (x is ref)
        cin = (x["fga"] or 0)>=0.10
        msih = x["msi"]=="MSI-High"
        trunc = (not is_ref) and shared>=10 and tf>=0.20
        if cin or msih or trunc or is_ref and (x["fga"] or 0)>=0.10:
            v="TUMOUR"
            why=[];
            if cin: why.append("CIN")
            if msih: why.append("MSI")
            if trunc: why.append("truncal")
            v="TUMOUR("+",".join(why)+")" if why else "TUMOUR(ref)"
        elif (x["fga"] or 0)<0.06 and not msih and tf<0.10:
            v="FAIL(normal/tumour-poor)"
        else:
            v="EQUIVOCAL"
        rows.append([p,x["sample"],x["kind"],f"{x['fga']:.3f}" if x['fga'] is not None else "NA",
                     x["msi"],str(len(keys)),str(shared),f"{tf:.2f}","yes" if is_ref else "",v])
        print(f"{x['sample']:46s} {x['kind']:4s} {(x['fga'] or -1):7.3f} {x['msi']:>9s} {len(keys):6d} {shared:6d} {tf:6.2f}  {v}{'  <-REF' if is_ref else ''}")
with open(OUT,"w") as o:
    for r in rows: o.write("\t".join(r)+"\n")

# summary
fails=[r for r in rows[1:] if r[9].startswith("FAIL")]
equiv=[r for r in rows[1:] if r[9]=="EQUIVOCAL"]
print("\n=== GATE SUMMARY ===")
print(f"  cancer samples gated: {len(rows)-1}")
print(f"  FAIL (likely normal / tumour-poor): {len(fails)}")
for r in fails: print(f"     {r[1]} ({r[2]}, FGA={r[3]}, truncal={r[7]})")
print(f"  EQUIVOCAL: {len(equiv)}")
for r in equiv: print(f"     {r[1]} ({r[2]}, FGA={r[3]}, truncal={r[7]})")
print("\nwrote",OUT)
