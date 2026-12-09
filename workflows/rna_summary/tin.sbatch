#!/bin/bash
#SBATCH --job-name=crc-rna-tin
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --array=1-74%40
#SBATCH --output=/encrypted/e3008/organoid/analysis/rna_summary/tin/_tin_%A_%a.log
# Transcript integrity number (RSeQC tin.py) of every library, on the
# nf-core/rnaseq 3.26.0 duplicate-marked STAR alignments.
set -euo pipefail
source /usr/share/Modules/init/bash
module load singularity/3.9.7
B=/encrypted/e3008/organoid
IMG=$(ls $B/workflows/singularity-cache/*6f44b7933e2c2b1a340dc9485869974eb032d34e81af83716eb381964ee3e5e7* | head -1)
BED=$B/analysis/rna/genome/gencode.v47.primary_assembly.annotation.filtered.bed
OUT=$B/analysis/rna_summary/tin; mkdir -p "$OUT"; cd "$OUT"
BAM=$(ls $B/analysis/rna/star_salmon/*.markdup.sorted.bam | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -s "$(basename "$BAM" .bam).summary.txt" ] && exit 0
singularity exec -B /encrypted/e3008 "$IMG" tin.py --version
singularity exec -B /encrypted/e3008 "$IMG" tin.py -i "$BAM" -r "$BED"
