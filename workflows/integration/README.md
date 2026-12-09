# Analyses that follow the pipelines

Inputs are the pipeline results under `/encrypted/e3008/organoid/analysis/{wes,rna,ont,proteomics}/`
on our cluster; change the paths at the top of each script to run elsewhere. Each script
states its inputs, outputs and usage in its header.

## Exome (Supplementary Methods S2)

| Analysis | Scripts |
|---|---|
| Tumour content of each cancer sample | `tumour_identity_gate.py`, `prove_purity.py`, `prove_purity_crc17.py`, `pileup_confirm_crc17.sh`, `organoid_fidelity.py` |
| Calls against the matched normal; recall at low tumour content | `mutect2_organoid_normal.sbatch`, `refined_call.sh`, `purity_aware_recall.sh`, `recall_rescue.py`, `demask_drivers.py` |
| Tissue and organoid concordance | `wes_tissue_organoid_concordance.sh`, `wes_fidelity_recompute.sh`, `build_tumor_comparison.py` |
| Driver genes and mutation load | `driver_mutations.sh`, `driver_scan.py`, `driver_landscape.py`, `driver_tmb_refined.py`, `driver_tmb_refined.sh`, `drivneg_probe.py`, `confirm_candidate_drivers.py` |
| Purity, copy number, microsatellite status | `wes_purity.py`, `wes_purity.sh`, `fga_aneuploidy.py`, `cnv_loci.py`, `msisensor_scan.sh`, `msisensor_msi.sh`, `collect_msi_recall.sh` |
| Mutational signatures | `sbs_catalog.py`, `sbs_fit.py`, `colibactin_sbs.py` |
| Sample identity | `ncm_genotype.sbatch`, `ncm_correlate.py` |
| Germline variants | `germline_pathogenic.py` |

`driver_landscape.py` and `demask_drivers.py` read the OncoKB cancer gene list
(`oncokb_genes.tsv`: gene, geneType, sangerCGC, vogelstein, mskimpact), which is not
redistributed here; download it from <https://www.oncokb.org/cancer-genes>. `sbs_fit.py`
reads the COSMIC v3.4 SBS96 reference signatures (GRCh38) from
<https://cancer.sanger.ac.uk/signatures/>.

## Long reads (Supplementary Methods S3)

| Analysis | Scripts |
|---|---|
| Somatic small variants | `clairs_somatic.sbatch` |
| Structural variants: tissue and organoid concordance | `ont_sv_regenotype.sh`, `ont_sv_fidelity.sh`, `ont_sv_rescue.py`, `wes_ont_sv_concordance.sh` |
| Methylation | `run_diff_methylation.sbatch`, `ont_diff_methylation.py`, `ont_meth_purity.py`, `ont_meth_purity.sh` |

## RNA and protein (Supplementary Methods S4 and S5)

| Analysis | Scripts |
|---|---|
| CMS and CRIS subtypes | `cms_subtype.R`, `run_cms.sh`, `cris_subtype.R`, `run_cris.sh` |
| WNT target expression | `wnt_score.py` |
| RNA and protein correlation | `rna_protein_correlation.py` |

`build_provenance.sh` records tool versions and checksums of the results.
