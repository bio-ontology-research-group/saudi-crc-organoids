#!/bin/bash
#SBATCH --job-name=crc-cris
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/_cris_%j.log
# CRIS classification of all RNA-seq samples via CMScaller templates.CRIS (see cris_subtype.R).
set -euo pipefail
source /usr/share/Modules/init/bash
module load R/4.3.2/gnu-12.2.0
export R_LIBS_USER=/encrypted/e3008/organoid/workflows/tools/Rlibs_cms

MAT=/encrypted/e3008/organoid/analysis/rna/star_salmon/salmon.merged.gene_counts.tsv
OUT=/encrypted/e3008/organoid/analysis/integration/rna_cris_subtype.tsv
Rscript /encrypted/e3008/organoid/workflows/integration/cris_subtype.R "$MAT" "$OUT"
echo "=== CRIS subtype calls ==="; column -t "$OUT" | cut -c1-140
echo CRIS_DONE
