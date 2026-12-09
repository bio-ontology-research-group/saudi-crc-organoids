#!/usr/bin/env python3
"""Per-tumour comparison of organoid vs matched tissue across three axes: somatic fidelity,
somatic-VAF clonality proxy, and CRC molecular subtype (CMS/CRIS). Reads the result tables and emits a
per-patient comparison table (markdown + TSV).

METHODS: Samples are grouped by patient and sample type (cancerTissue / cancerOrganoid) parsed from
the sample name. The descriptive VAF proxy (wes_tumor_purity.tsv; legacy column name) is summarised per group (mean of the
cancer-organoid passages; the reference/highest-PASS-count tissue replicate for tissue). CMS calls
(rna_cms_subtype.tsv) and CRIS calls (rna_cris_subtype.tsv) are listed per group; organoid-vs-tissue
concordance is reported per patient. Organoid->tissue somatic recapitulation is taken from
wes_fidelity_besttissue.tsv (vs the highest-tumour-content tissue replicate).
Usage: build_tumor_comparison.py <integration_dir> <out_prefix>
"""
import sys, os, csv
from collections import defaultdict

INT, OUT = sys.argv[1], sys.argv[2]

def read_tsv(path):
    if not os.path.exists(path): return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def parse(sample):  # -> (patient, type)
    f = sample.split("_")
    return f[0], (f[1] if len(f) > 1 else "?")

# --- purity (WES) ---
purity = {}  # sample -> (purity, n_snv, conf)
for r in read_tsv(f"{INT}/wes_tumor_purity.tsv"):
    purity[r["sample"]] = (r["purity_estimate"], r["n_pass_snv"], r["confidence"])

# --- CMS (RNA) ---
cms_by_group = defaultdict(list)  # (patient,type) -> [CMS...]
cms_pred_key = None
for r in read_tsv(f"{INT}/rna_cms_subtype.tsv"):
    if cms_pred_key is None:
        cms_pred_key = "prediction" if "prediction" in r else next((k for k in r if k.lower().startswith("pred")), None)
    p, t = parse(r["sample"])
    cms_by_group[(p, t)].append(r.get(cms_pred_key, "NA") or "NA")

# --- CRIS (RNA, cancer-cell intrinsic) ---
cris_by_group = defaultdict(list)  # (patient,type) -> [CRIS...]
cris_pred_key = None
for r in read_tsv(f"{INT}/rna_cris_subtype.tsv"):
    if cris_pred_key is None:
        cris_pred_key = "prediction" if "prediction" in r else next((k for k in r if k.lower().startswith("pred")), None)
    p, t = parse(r["sample"])
    cris_by_group[(p, t)].append(r.get(cris_pred_key, "NA") or "NA")

# --- fidelity (WES, vs best tissue) ---
fidelity = defaultdict(list)  # patient -> [(organoid, ref_tissue, recap, jaccard)]
ref_tissue_of = {}
for r in read_tsv(f"{INT}/wes_fidelity_besttissue.tsv"):
    fidelity[r["patient"]].append((r["organoid"], r["ref_tissue"], r["recapitulation"], r["jaccard"]))
    ref_tissue_of[r["patient"]] = r["ref_tissue"]

# --- purity grouped ---
def mean_purity(samples):
    vals = []
    for s in samples:
        try: vals.append(float(purity[s][0]))
        except (KeyError, ValueError): pass
    return (sum(vals)/len(vals)) if vals else None

org_purity, tis_purity = {}, {}
for s in purity:
    p, t = parse(s)
    (org_purity if t == "cancerOrganoid" else tis_purity if t == "cancerTissue" else {}).setdefault(p, []).append(s)

patients = sorted(set(list(fidelity) + [p for p, _ in cms_by_group] + [parse(s)[0] for s in purity]))

def uniq(xs):
    seen, out = set(), []
    for x in xs:
        if x not in seen: seen.add(x); out.append(x)
    return out

rows = []
for p in patients:
    t_cms = uniq(cms_by_group.get((p, "cancerTissue"), []))
    o_cms = uniq(cms_by_group.get((p, "cancerOrganoid"), []))
    t_cris = uniq(cris_by_group.get((p, "cancerTissue"), []))
    o_cris = uniq(cris_by_group.get((p, "cancerOrganoid"), []))
    conc = "NA"
    if t_cms and o_cms:
        conc = "yes" if set(t_cms) == set(o_cms) else ("partial" if set(t_cms) & set(o_cms) else "no")
    cris_conc = "NA"
    if t_cris and o_cris:
        cris_conc = "yes" if set(t_cris) == set(o_cris) else ("partial" if set(t_cris) & set(o_cris) else "no")
    # ref tissue purity
    rt = ref_tissue_of.get(p)
    rt_pur = purity.get(rt, ("NA",))[0] if rt else "NA"
    op = mean_purity(org_purity.get(p, []))
    recaps = [x[2] for x in fidelity.get(p, [])]
    recap_rng = "NA" if not recaps else (recaps[0] if len(recaps) == 1 else f"{min(recaps)}–{max(recaps)}")
    rows.append({
        "patient": p,
        "tissue_CMS": ",".join(t_cms) or "NA",
        "organoid_CMS": ",".join(o_cms) or "NA",
        "CMS_concordant": conc,
        "tissue_CRIS": ",".join(t_cris) or "NA",
        "organoid_CRIS": ",".join(o_cris) or "NA",
        "CRIS_concordant": cris_conc,
        "tissue_purity": rt_pur,
        "organoid_purity_mean": f"{op:.3f}" if op is not None else "NA",
        "organoid_recap_vs_besttissue": recap_rng,
    })

cols = ["patient", "tissue_CMS", "organoid_CMS", "CMS_concordant",
        "tissue_CRIS", "organoid_CRIS", "CRIS_concordant",
        "tissue_purity", "organoid_purity_mean", "organoid_recap_vs_besttissue"]
with open(f"{OUT}.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")

with open(f"{OUT}.md", "w") as fh:
    fh.write("# Per-tumour comparison — organoid vs tissue (fidelity, purity, CMS/CRIS subtype)\n\n")
    fh.write("| " + " | ".join(cols) + " |\n|" + "|".join(["---"]*len(cols)) + "|\n")
    for r in rows:
        fh.write("| " + " | ".join(str(r[c]) for c in cols) + " |\n")
    fh.write("\nThe legacy purity columns contain a descriptive somatic-VAF clonality proxy, not the "
             "manuscript's formal PureCN purity/ploidy estimates (tissue = highest-PASS-count replicate). "
             "CMS and CRIS via CMScaller. Recapitulation = organoid somatic calls shared with the highest-PASS-count "
             "tissue replicate (bcftools isec). Sample identity (organoid/tissue/normal = same patient) "
             "independently confirmed by NGSCheckMate.\n")

print(f"wrote {OUT}.tsv and {OUT}.md ({len(rows)} patients)")
for r in rows:
    print(r["patient"], "| tisCMS", r["tissue_CMS"], "| orgCMS", r["organoid_CMS"],
          "| tisCRIS", r["tissue_CRIS"], "| orgCRIS", r["organoid_CRIS"],
          "| conc", r["CMS_concordant"], "| purT", r["tissue_purity"], "purO", r["organoid_purity_mean"],
          "| recap", r["organoid_recap_vs_besttissue"])
