# Proteomics DIA-MS — nf-core/quantms 1.2.0 (DIA-NN)

Input: Bruker timsTOF `.d` in `/encrypted/e3008/organoid/raw/PROTEOMICS/` — **13 cancer-organoid
samples** (CRC-10/13/14/15, triplicate A/B/C + `CRC10_CORG_double`) + 2 HeLa QC (excluded).

DIA, library-free DIA-NN → precursor/protein quant matrix. quantms is driven by an **SDRF**
(`sdrf.tsv`) describing each `.d`, label-free DIA, organism/instrument. Build the SDRF from the
13 organoid `.d` (one row each; characteristics: patient line CRC-10/13/14/15, replicate A/B/C).

## Important limitation
Proteomics exists **only for cancer organoids** — there is no paired normal proteome.
Cancer-vs-normal at the protein level is therefore not possible. Comparative protein analysis is:
1. across the four cancer-organoid lines (CRC-10 vs 13 vs 14 vs 15), and
2. RNA↔protein correlation for those same lines (see `../integration/`).

Run: `sbatch run.sbatch` (nf-core/quantms, `-profile singularity`, DIA-NN).
Results → `/encrypted/e3008/organoid/analysis/proteomics/`.
