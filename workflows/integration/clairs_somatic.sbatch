#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=clairs_som
#SBATCH --array=0-2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=18:00:00
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/clairs/clairs_%A_%a.out
#
# Somatic ONT (WGS) variant calling with ClairS for tumour/normal pairs that have an ONT normal,
# to assess the COLIBACTIN signature (SBS88 + ID18) genome-wide --- the indels WES could not power.
# SNV + indel calling enabled. Blood normal for CRC-09/10 (clean germline); normal-tissue for CRC-14.
set -uo pipefail
module load singularity/3.9.7

SIF=/encrypted/e3008/organoid/workflows/singularity-cache/clairs.sif
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
B=/encrypted/e3008/organoid/analysis/ont/modbam
OUT=/encrypted/e3008/organoid/analysis/integration/clairs; mkdir -p "$OUT"

TUM=(CRC-09_cancerTissue CRC-10_cancerTissue CRC-14_cancerTissue)
NRM=(CRC-09_blood        CRC-10_blood        CRC-14_normalTissue)
i=$SLURM_ARRAY_TASK_ID
T=${TUM[$i]}; N=${NRM[$i]}; PAT=${T%%_*}
WD=$OUT/$PAT; mkdir -p "$WD"
echo "[$(date)] $PAT  tumour=$T  normal=$N"

singularity exec -B /encrypted "$SIF" run_clairs \
  --tumor_bam_fn "$B/$T.bam" --normal_bam_fn "$B/$N.bam" \
  --ref_fn "$REF" --threads 16 --platform ont_r10_dorado_sup_5khz_ssrs \
  --output_dir "$WD" --output_prefix "$PAT" \
  --enable_indel_calling || { echo "CLAIRS FAILED (check --platform list)"; exit 1; }

echo "[$(date)] DONE $PAT"
echo "snv:   $(zcat "$WD/${PAT}.vcf.gz" 2>/dev/null | grep -vc ^# ) ; indel: $(zcat "$WD/${PAT}_indel.vcf.gz" 2>/dev/null | grep -vc ^# )"
ls -la "$WD"/*.vcf.gz 2>/dev/null
