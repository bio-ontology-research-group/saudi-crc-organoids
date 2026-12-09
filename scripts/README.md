# Analysis scripts

Scripts that run on a workstation, and helper scripts for staging data on the cluster.
The sequencing pipelines and the analyses that follow them are in `../workflows/`.

## `drug/` Drug screen (Supplementary Methods S6)

- `drug_screen.py` reads the plate-reader exports (CellTiter-Glo 3D) and writes
  per-plate quality control (Z′), per-curve IC50 and growth-rate (GR) values, and
  proliferation fold changes. Usage: `python3 drug_screen.py --plates DIR --out DIR`.
- `robustness.py` recomputes the Table 2 medians under each choice of the 100%
  viability reference.
- `table2_tex.py`, `s27_tex.py` write Table 2 and Table S27 from these outputs.
- `test_drug.py` unit tests; the tests on real plates run when `DRUG_PLATES_DIR`
  points to the plate folder.

## `raman/` Raman spectroscopy (Supplementary Methods S7)

- `pipeline/` The analysis reported in the paper (written by Manola Moretti): calibration
  and alignment, preprocessing and substrate correction, band fitting, PCA and
  statistics on the 94 organoid cluster-average spectra. See `pipeline/README.md`.
- `reanalysis/` Independent re-analysis from the raw maps: `extract_clusters.py`
  (cluster extraction per map), `analysis.py` (cohort analysis), `band_fit.py`,
  `tca_nmf.py`, readers for the instrument files (`wip_reader.py`), the Slurm launch
  scripts, and `table_s28_tex.py` for Table S28.
- `comparison/` Runs the pipeline on the same spectra as the re-analysis and compares
  the two (`run_manola.sh`, `compare_manola.py`, `agreement_HN.py`, `final_numbers.py`).

## `rnaseq/`

- `build_tables.py` writes the transcriptome tables of the Supplementary Information
  (Tables S20 and S29 to S31) from the outputs of `../workflows/rna_summary/`.

## Staging and sample sheets

`build_samplesheets.py`, `build_de_inputs.py` and `build_proteomics_sdrf.py` write the
pipeline sample sheets. `stage_pipelines.sh`, `stage_refs.sh`, `stage_gencode.sh` and
`pull_quantms_images.sh` download pipelines, container images and reference data.
`ont_stage.sh` arranges the long-read deliveries on the cluster.
