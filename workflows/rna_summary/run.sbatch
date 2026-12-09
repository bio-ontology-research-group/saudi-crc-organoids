#!/bin/bash
#SBATCH --job-name=crc-rna-summary
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=/encrypted/e3008/organoid/analysis/rna_summary/_driver_%j.log
set -euo pipefail
source /usr/share/Modules/init/bash
module load bioconductor/3.19/R-4.4.0
Rscript /encrypted/e3008/organoid/workflows/rna_summary/rna_summary.R
