#!/usr/bin/env python3
"""Figures from the RNA summary tables: usage plots.py <tables_dir> <out_dir>."""
import sys, csv, collections
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
T, O = sys.argv[1], sys.argv[2]
def rd(f): return list(csv.DictReader(open(f"{T}/{f}"), delimiter="\t"))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
TYPES = ["cancerTissue", "normalTissue", "cancerOrganoid", "normalOrganoid"]
LAB = {"cancerTissue": "Cancer tissue", "normalTissue": "Normal tissue", "cancerOrganoid": "Cancer organoid", "normalOrganoid": "Normal organoid"}
COL = {"cancerTissue": "#b2182b", "normalTissue": "#2166ac", "cancerOrganoid": "#ef8a62", "normalOrganoid": "#92c5de"}
MRK = {"cancerTissue": "^", "normalTissue": "v", "cancerOrganoid": "o", "normalOrganoid": "s"}

# Panel A: per-patient DE gene counts
pp = rd("per_patient_edger_counts.tsv")
pats = sorted({r["patient"] for r in pp})
cmps = [("cancerOrganoid", "normalOrganoid", "#4472b0", "Cancer organoid vs normal organoid"),
        ("cancerTissue", "normalTissue", "#c8674a", "Cancer tissue vs normal tissue"),
        ("cancerOrganoid", "normalTissue", "#b0b0b0", "Cancer organoid vs normal tissue")]
LOWP = [p for p in ("CRC-17", "CRC-18", "CRC-19") if p in pats]
fig, ax = plt.subplots(figsize=(4.0, 1.75))
for j, (a, b, c, lab) in enumerate(cmps):
    v = [next((int(r["de"]) for r in pp if r["patient"] == p and r["target"] == a and r["reference"] == b), np.nan) for p in pats]
    ax.bar(np.arange(len(pats)) + (j - 1) * 0.27, v, 0.27, color=c, label=lab)
if LOWP:
    i0 = pats.index(LOWP[0]); ax.axvspan(i0 - 0.5, len(pats) - 0.5, color="0.9", zorder=0)
    ax.text(len(pats) - 0.55, ax.get_ylim()[1], "Tissue excluded: low tumour purity", ha="right", va="top", fontsize=6, style="italic")
ax.set_xticks(range(len(pats))); ax.set_xticklabels(pats, fontsize=5.5); ax.set_xlim(-0.5, len(pats) - 0.5)
ax.set_ylabel("Differentially expressed genes", fontsize=6.5)
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
ax.legend(fontsize=6, frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.12))
fig.savefig(f"{O}/panel_deg_per_patient.pdf", bbox_inches="tight"); plt.close(fig)

# Panel B: Hallmark NES, tissue and organoid contrasts
gs = rd("hallmark_fgsea.tsv")
def tab(c): return {r["pathway"]: (float(r["NES"]), float(r["padj"])) for r in gs if r["contrast"] == c and r["NES"] not in ("", "NA")}
ti, og = tab("tissue_cancer_vs_normal"), tab("organoid_cancer_vs_normal")
keep = [p for p in ti if ti[p][1] < 0.001 or og.get(p, (0, 1))[1] < 0.001]  # panel shows the strongest sets; all FDR < 0.05 sets are in the table
keep.sort(key=lambda p: -(ti[p][0] if ti[p][1] < 0.05 else og[p][0]))
NAME = {"EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT", "INTERFERON_ALPHA_RESPONSE": "Interferon-α response", "INTERFERON_GAMMA_RESPONSE": "Interferon-γ response",
        "TNFA_SIGNALING_VIA_NFKB": "TNFα signalling via NF-κB", "OXIDATIVE_PHOSPHORYLATION": "Oxidative phosphorylation", "IL6_JAK_STAT3_SIGNALING": "IL6–JAK–STAT3 signalling",
        "IL2_STAT5_SIGNALING": "IL2–STAT5 signalling", "KRAS_SIGNALING_UP": "KRAS signalling up", "KRAS_SIGNALING_DN": "KRAS signalling down", "UV_RESPONSE_DN": "UV response down", "UV_RESPONSE_UP": "UV response up",
        "MTORC1_SIGNALING": "mTORC1 signalling", "DNA_REPAIR": "DNA repair", "G2M_CHECKPOINT": "G2M checkpoint", "E2F_TARGETS": "E2F targets", "MYC_TARGETS_V1": "MYC targets V1", "MYC_TARGETS_V2": "MYC targets V2",
        "WNT_BETA_CATENIN_SIGNALING": "Wnt/β-catenin signalling", "TGF_BETA_SIGNALING": "TGF-β signalling", "PI3K_AKT_MTOR_SIGNALING": "PI3K–AKT–mTOR signalling", "P53_PATHWAY": "p53 pathway"}
def nm(p):
    k = p.replace("HALLMARK_", ""); return NAME.get(k, k.replace("_", " ").capitalize())
fig, ax = plt.subplots(figsize=(2.9, 0.2 * len(keep) + 0.5))
for i, p in enumerate(keep):
    for off, d, c in ((-0.2, ti, "#1f4e79"), (0.2, og, "#6fa8dc")):
        nes, q = d.get(p, (0, 1))
        if q < 0.05:
            ax.barh(i + off, nes, 0.38, color=c); ax.text(nes + (0.05 if nes > 0 else -0.05), i + off, f"{nes:.2f}", va="center", ha="left" if nes > 0 else "right", fontsize=5.5, color=c)
        else:
            other = (og if d is ti else ti).get(p, (0, 1)); neg = other[1] < 0.05 and other[0] < 0
            ax.text(0.05 if neg else -0.05, i + off, "n.s.", va="center", ha="left" if neg else "right", fontsize=5.5, color="0.6")
ax.axvline(0, color="k", lw=0.6); ax.set_yticks(range(len(keep))); ax.set_yticklabels([nm(p) for p in keep], fontsize=6.5); ax.invert_yaxis()
ax.set_xlabel("Normalised enrichment score", fontsize=7); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
ax.set_xlim(min(-2.6, ax.get_xlim()[0] - 0.4), max(3.3, ax.get_xlim()[1] + 0.4))
h = [plt.Rectangle((0, 0), 1, 1, color="#1f4e79"), plt.Rectangle((0, 0), 1, 1, color="#6fa8dc")]
ax.legend(h, ["Cancer vs normal, tissue", "Cancer vs normal, organoid"], fontsize=6, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0))
fig.savefig(f"{O}/panel_hallmark_nes.pdf", bbox_inches="tight"); plt.close(fig)

# Fig S5: PCA
pc = rd("pca_coordinates.tsv"); ve = [float(r["variance_explained"]) for r in rd("pca_variance.tsv")]
fig, ax = plt.subplots(figsize=(5.2, 3.6))
for t in TYPES:
    r = [x for x in pc if x["sample_type"] == t]
    ax.scatter([float(x["PC1"]) for x in r], [float(x["PC2"]) for x in r], c=COL[t], marker=MRK[t], s=28, edgecolor="white", lw=0.4, label=f"{LAB[t]} (n = {len(r)})")
for x in pc:
    if x["sample_type"] == "cancerTissue":
        ax.annotate(x["patient"].replace("CRC-", ""), (float(x["PC1"]), float(x["PC2"])), fontsize=5, color=COL["cancerTissue"], xytext=(3, 3), textcoords="offset points")
ax.set_xlabel(f"PC1 ({100*ve[0]:.1f}% of variance)"); ax.set_ylabel(f"PC2 ({100*ve[1]:.1f}%)"); ax.grid(color="0.93"); ax.set_axisbelow(True)
ax.legend(fontsize=6.5, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
fig.savefig(f"{O}/FigS_pca_transcriptome.png", dpi=300, bbox_inches="tight"); plt.close(fig)

# Fig S6: stem-cell markers, per-patient means
sm = rd("stem_markers_vst.tsv"); ts = rd("stem_markers_tests.tsv")
genes = ["LGR5", "ASCL2", "OLFM4", "AXIN2", "EPHB2", "CD44"]; SH = {"cancerTissue": "CT", "normalTissue": "NT", "cancerOrganoid": "CO", "normalOrganoid": "NO"}
fig, axs = plt.subplots(2, 3, figsize=(7, 4.6)); rng = np.random.default_rng(1)
for ax, g in zip(axs.ravel(), genes):
    data = []
    for t in TYPES:
        d = collections.defaultdict(list)
        for r in sm:
            if r["gene"] == g and r["sample_type"] == t: d[r["patient"]].append(float(r["vst"]))
        data.append([np.mean(v) for v in d.values()])
    bp = ax.boxplot(data, patch_artist=True, widths=0.6, showfliers=False, medianprops=dict(color="k", lw=1.2))
    for b, t in zip(bp["boxes"], TYPES): b.set_facecolor(COL[t]); b.set_alpha(0.85)
    for i, v in enumerate(data): ax.scatter(i + 1 + rng.uniform(-0.08, 0.08, len(v)), v, s=9, color="0.25", alpha=0.7, zorder=3)
    q = next(float(r["padj"]) for r in ts if r["gene"] == g and r["group1"] == "normalOrganoid" and r["group2"] == "normalTissue")
    if q < 0.05:
        top = max(max(v) for v in data); y = top + 0.06 * (top - min(min(v) for v in data))
        ax.plot([2, 2, 4, 4], [y, y * 1.01, y * 1.01, y], color="0.3", lw=0.8); ax.text(3, y * 1.012, "***" if q < 0.001 else "**" if q < 0.01 else "*", ha="center", fontsize=8)
    ax.set_title(g, style="italic", fontsize=9); ax.set_xticks(range(1, 5)); ax.set_xticklabels([SH[t] for t in TYPES]); ax.grid(axis="y", color="0.93"); ax.set_axisbelow(True)
for ax in axs[:, 0]: ax.set_ylabel("Expression (VST)")
fig.tight_layout(); fig.savefig(f"{O}/FigS_stem_markers.png", dpi=300, bbox_inches="tight"); plt.close(fig)
print("ok")
