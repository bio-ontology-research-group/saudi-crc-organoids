# Code of the Saudi colorectal cancer organoid paper

Analysis code of the paper *Tumour content, fidelity and drug response of colorectal
cancer organoids from Saudi patients* (patient-derived organoids of eleven patients,
CRC-09 to CRC-19, with matched tumour tissue, normal tissue, normal organoids and blood).

The repository holds the pipeline configurations, launch scripts and analysis scripts
that turn the raw measurements into the numbers, tables and figures of the paper.
It holds no patient data: sequencing reads, alignments, variant calls, spectra, mass
spectra and plate readings are under controlled access.

## Which code produced which part of the paper

| Paper section (Supplementary Methods) | Code | Main tools |
|---|---|---|
| S2 Exome: alignment and variant calling | `workflows/sarek/` | nf-core/sarek 3.8.1, Nextflow 25.10.4, BWA-MEM 0.7.18, GATK 4.6.1, VEP 115.2 |
| S2 Tumour content, concordance, driver genes, purity, signatures | `workflows/integration/` | bcftools 1.16, PureCN 2.14.1, CNVkit 0.9.10, MSIsensor-pro 1.3.0, COSMIC v3.4 |
| S3 Long reads: basecalling, variants, structural variants, methylation | `workflows/ont/`, `workflows/integration/ont_*` | Dorado 1.1.1, wf-human-variation 2.8.0, Clair3 1.0.8, ClairS 0.4.5, Sniffles2 2.6.3, modkit 0.6.1, SURVIVOR 1.0.7 |
| S4 RNA: alignment and quantification | `workflows/rnaseq/` | nf-core/rnaseq 3.26.0, STAR 2.7.11b, Salmon 1.10.3, GENCODE v47 |
| S4 RNA: paired differential expression | `workflows/differentialabundance/` | nf-core/differentialabundance 2.0.0, DESeq2 1.34.0 |
| S4 RNA: PCA, gene sets, per-patient comparisons, stem markers, transcript integrity | `workflows/rna_summary/` | R 4.4.0, edgeR 4.2.2, fgsea 1.30.0, MSigDB Hallmark 2026.1.Hs, RSeQC 5.0.4 |
| S4 RNA: CMS and CRIS subtypes | `workflows/integration/` (`cms_subtype.R`, `cris_subtype.R`) | CMScaller 2.0.1 |
| S5 Proteomics (DIA-NN workflow) | `workflows/quantms/`, `workflows/proteomics/` | nf-core/quantms 1.2.0, DIA-NN 1.8.1 |
| S6 Drug screen: plate QC, IC50, growth-rate metrics | `scripts/drug/` | Python 3.13, NumPy 2.2.4, SciPy 1.15.3 |
| S7 Raman: band fitting, PCA, statistics | `scripts/raman/pipeline/` | Python 3.13, NumPy 2.2.4, SciPy 1.15.3 |
| S7 Raman: independent re-analysis from the raw maps and comparison | `scripts/raman/reanalysis/`, `scripts/raman/comparison/` | Python 3.13, NumPy 2.2.4, SciPy 1.15.3 |

Each folder has a README (or a header in each script) with inputs, outputs and the
command to run. `workflows/README.md` describes the cluster set-up shared by all
pipelines.

## Layout

- `workflows/` Pipeline parameters, sample sheets and Slurm launch scripts, one folder
  per pipeline, and `integration/` for the analyses that follow the pipelines.
- `scripts/` Analysis scripts that run on a workstation (drug screen, Raman, table
  builders) and the helper scripts that staged pipelines and reference data.

## Running the analyses

The pipelines were run on the KAUST IBEX cluster (Slurm, Singularity) on encrypted
storage; the launch scripts contain the paths and the Slurm account used there. To
run them elsewhere, change the paths at the top of each `run.sbatch` and in
`workflows/common/ibex.config`. Pipeline versions are pinned in each launch script.

The workstation scripts need Python 3.13 with the packages in
`scripts/requirements.txt`:

    python3 -m venv .venv && .venv/bin/pip install -r scripts/requirements.txt
    cd scripts/drug && python3 -m unittest test_drug
    cd scripts/raman/reanalysis && python3 -m unittest test_raman

The unit tests run without patient data. The analyses themselves need the
controlled-access data.

## Data

The metadata of all specimens and assays (no clinical information) are public at
<http://phenomebrowser.net/crc-organoids/>. The measurements come from patients and
are available on request; see <http://phenomebrowser.net/crc-organoids/access/>.

## Citation

Please cite the paper (reference to be added on publication) and the release of this
repository that you used. All releases are archived at Zenodo:
<https://doi.org/10.5281/zenodo.25012868>.

## Licence

BSD 3-Clause, see `LICENSE`. The MSigDB Hallmark gene sets in `workflows/rna_summary/`
are distributed under CC BY 4.0 (Liberzon et al., Cell Systems 2015).

## Contact

Robert Hoehndorf, King Abdullah University of Science and Technology (KAUST).
