#!/bin/bash
# epi2me-labs/wf-human-variation per ONT sample: germline SNV (Clair3), SV (Sniffles2),
# CNV (Spectre), and 5mC methylation (modkit) from the Dorado modBAMs. One array task per
# sample (13 modBAM samples in ont_runs.tsv). The basecaller model is auto-detected from the
# modBAM header to pick the matching Clair3 model.
#   Launch chained after re-basecalling:  sbatch --dependency=afterok:<dorado_arrayjob> wfhv_run.sbatch
#SBATCH --job-name=crc-wfhv
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=32
#SBATCH --mem=180G
#SBATCH --time=2-00:00:00
#SBATCH --array=1-13%4
#SBATCH --output=/encrypted/e3008/organoid/analysis/ont/logs/wfhv_%A_%a.log
set -euo pipefail

source /usr/share/Modules/init/bash
module load nextflow/25.10.4 singularity/3.9.7
export NXF_SINGULARITY_CACHEDIR=/encrypted/e3008/organoid/workflows/singularity-cache
export SINGULARITY_CACHEDIR=$NXF_SINGULARITY_CACHEDIR
export NXF_HOME=/ibex/scratch/projects/c2014/crc-organoid/.nextflow

WFHV=/encrypted/e3008/organoid/workflows/pipelines/wf-human-variation-v2.8.0
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
RUNS=/encrypted/e3008/organoid/workflows/ont/ont_runs.tsv
MODBAM=/encrypted/e3008/organoid/analysis/ont/modbam
OUTDIR=/encrypted/e3008/organoid/analysis/ont/wfhv
WORK=/ibex/scratch/projects/c2014/crc-organoid/work/wfhv
HERE=/encrypted/e3008/organoid/workflows/ont
mkdir -p "$OUTDIR" "$WORK"

read -r PAT TYP RUN POD5 NP5 < <(awk -F'\t' -v n="$SLURM_ARRAY_TASK_ID" 'NR==n+1' "$RUNS")
SAMPLE="${PAT}_${TYP}"
BAM="$MODBAM/${SAMPLE}.bam"
echo "[$(date '+%F %T')] wf-human-variation sample=$SAMPLE bam=$BAM"

# Idempotency: skip if this sample's outputs already exist (safe to re-launch the array
# across basecalling waves to pick up newly-finished modBAMs).
if [ -s "$OUTDIR/$SAMPLE/${SAMPLE}.wf_snp.vcf.gz" ]; then
    echo "[$(date '+%F %T')] SKIP $SAMPLE — wf-human-variation outputs already present"; exit 0
fi
# Safety: only run on a fully-written, indexed modBAM. A sample still basecalling/sorting has
# no (or a partial) BAM — skip cleanly (exit 0) instead of failing the array task.
module load samtools/1.16.1
if [ ! -s "$BAM" ] || [ ! -s "$BAM.bai" ] || ! samtools quickcheck "$BAM"; then
    echo "[$(date '+%F %T')] SKIP $SAMPLE — modBAM not ready (missing/unindexed/quickcheck-fail)"; exit 0
fi

# Concurrency isolation: Nextflow derives the resume-session ID (and its $HOME/.nextflow/cache
# LOCK) from the LAUNCH directory. All array tasks share one launch dir -> same session -> the
# 2nd concurrent task dies with "Unable to acquire lock on session". Give each sample its own
# launch dir so %N array tasks run concurrently without colliding.
RUNDIR="$WORK/$SAMPLE/launch"
mkdir -p "$RUNDIR"
cd "$RUNDIR"
echo "[$(date '+%F %T')] launch_dir=$RUNDIR"

nextflow run "$WFHV" \
    --bam "$BAM" \
    --ref "$REF" \
    --sample_name "$SAMPLE" \
    --snp --sv --cnv --mod \
    --bam_min_coverage 4 \
    --out_dir "$OUTDIR/$SAMPLE" \
    -profile singularity \
    -c "$HERE/ibex_wfhv.config" \
    -work-dir "$WORK/$SAMPLE" \
    -resume

echo "[$(date '+%F %T')] DONE wf-human-variation $SAMPLE"
