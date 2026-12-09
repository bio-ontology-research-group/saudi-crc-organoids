#!/bin/bash
# Dorado 5mC re-basecalling for CRC organoid ONT samples (R10.4.1, FLO-PRO114M / LSK114).
# One array task per pod5 directory (13 methylation-capable samples; see ont_runs.tsv).
# Produces an aligned, sorted modBAM (MM/ML 5mCG_5hmCG tags) per sample -> input to
# epi2me-labs/wf-human-variation. Model version (v5.0.0 5kHz / v4.3.0 4kHz) is auto-selected
# from the data by --models-directory.
#SBATCH --job-name=crc-dorado
#SBATCH --account=pi-hohndor
#SBATCH --gpus=1
#SBATCH --constraint=a100
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-13%4
#SBATCH --output=/encrypted/e3008/organoid/analysis/ont/logs/dorado_%A_%a.log
set -euo pipefail

source /usr/share/Modules/init/bash
module load samtools/1.16.1

DOR=/ibex/sw/rl9g/dorado/1.1.1/linux_binary/dorado-1.1.1-linux-x64/bin/dorado
MODELS=/encrypted/e3008/organoid/refs/dorado_models
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
RUNS=/encrypted/e3008/organoid/workflows/ont/ont_runs.tsv
OUTDIR=/encrypted/e3008/organoid/analysis/ont/modbam
TMP=/ibex/scratch/projects/c2014/crc-organoid/work/dorado
mkdir -p "$OUTDIR" "$TMP" /encrypted/e3008/organoid/analysis/ont/logs

# Pick this task's row (skip header). Fields: patient sample_type run pod5_dir n_pod5
read -r PAT TYP RUN POD5 NP5 < <(awk -F'\t' -v n="$SLURM_ARRAY_TASK_ID" 'NR==n+1' "$RUNS")
SAMPLE="${PAT}_${TYP}"
echo "[$(date '+%F %T')] task=$SLURM_ARRAY_TASK_ID sample=$SAMPLE pod5=$POD5 n=$NP5"

OUT="$OUTDIR/${SAMPLE}.bam"
if [ -s "$OUT" ] && samtools quickcheck "$OUT" 2>/dev/null; then
  echo "already done: $OUT"; exit 0
fi

# Basecall sup + 5mCG_5hmCG, align to GRCh38 (dorado runs minimap2 internally with --reference).
"$DOR" basecaller sup,5mCG_5hmCG "$POD5" \
    --models-directory "$MODELS" \
    --reference "$REF" \
    --recursive \
    --device cuda:all \
    > "$TMP/${SAMPLE}.unsorted.bam"

samtools sort -@ "$SLURM_CPUS_PER_TASK" -T "$TMP/${SAMPLE}.sort" -o "$OUT" "$TMP/${SAMPLE}.unsorted.bam"
samtools index -@ "$SLURM_CPUS_PER_TASK" "$OUT"
rm -f "$TMP/${SAMPLE}.unsorted.bam"

echo "[$(date '+%F %T')] DONE $SAMPLE"
set +o pipefail   # diagnostics below use head/grep which would SIGPIPE under pipefail
samtools flagstat "$OUT" | head -5
# confirm methylation tags present
echo "MM/ML tagged reads (first 10000): $(samtools view "$OUT" 2>/dev/null | head -10000 | grep -c 'MM:Z:')"
