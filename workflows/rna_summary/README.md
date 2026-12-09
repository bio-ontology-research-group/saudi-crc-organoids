# RNA summary analyses (Supplementary Methods S4)

Runs after `../rnaseq/` (nf-core/rnaseq 3.26.0) and `../differentialabundance/`
(nf-core/differentialabundance 2.0.0) on the 74 RNA libraries.

| File | What it does |
|---|---|
| `rna_summary.R` | PCA of the 500 most variable genes (variance-stabilised counts); gene counts of the three paired DESeq2 contrasts; Hallmark gene-set enrichment (fgsea, seed 20261209); per-patient cancer-versus-normal comparisons (edgeR exact test, TMM, dispersion 0.4², FDR < 0.05 and absolute log2 fold change > 1) and their Jaccard overlap; stem-cell marker tests |
| `run.sbatch` | Slurm launcher (R 4.4.0, Bioconductor 3.19: edgeR 4.2.2, fgsea 1.30.0) |
| `per_patient_libraries.txt` | The one library per sample type and patient used in the per-patient comparisons |
| `h.all.v2026.1.Hs.symbols.gmt` | MSigDB Hallmark gene sets, release 2026.1.Hs (Liberzon et al. 2015; CC BY 4.0) |
| `plots.py` | Figure panels: `python3 plots.py <tables_dir> <out_dir>` |
| `tin.sbatch`, `tin_collect.sbatch` | Transcript integrity number per library (RSeQC 5.0.4 `tin.py`) and one table of the medians |

Outputs are tab-separated tables (`pca_coordinates.tsv`, `hallmark_fgsea.tsv`,
`per_patient_edger_counts.tsv`, `per_patient_jaccard.tsv`, `stem_markers_tests.tsv`,
`medtin.tsv` and others) and `R_sessionInfo.log` with all package versions.
`../../scripts/rnaseq/build_tables.py` turns them into the tables of the paper.
