#!/bin/bash
# Per-shard Dorado basecalling for the ultra-deep ONT samples (sup,5mCG_5hmCG, aligned to GRCh38).
# Runs on a 2-GPU half-node (schedulable now, unlike starvation-blocked 4-GPU full nodes). One
# array task per row in shard_manifest.tsv. Output: a coordinate-sorted aligned shard BAM that the
# merge step combines into the final per-sample modBAM. Same model/quality as the full-sample run
# (sharding only splits the reads; basecall output is identical).
#SBATCH --job-name=crc-dorado-shard
#SBATCH --account=pi-hohndor
#SBATCH --gpus=2
#SBATCH --nodes=1
#SBATCH --constraint=a100
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-18%8
#SBATCH --output=/encrypted/e3008/organoid/analysis/ont/logs/shard_%A_%a.log
set -euo pipefail

source /usr/share/Modules/init/bash
module load samtools/1.16.1

DOR=/ibex/sw/rl9g/dorado/1.1.1/linux_binary/dorado-1.1.1-linux-x64/bin/dorado
MODELS=/encrypted/e3008/organoid/refs/dorado_models
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
MAN=/encrypted/e3008/organoid/workflows/ont/shard_manifest.tsv
SHARDROOT=/ibex/scratch/projects/c2014/crc-organoid/work/dorado_shards

IFS=$'\t' read -r SAMPLE SHARD NSHARDS POD5DIR < <(awk -F'\t' -v n="$SLURM_ARRAY_TASK_ID" 'NR==n+1' "$MAN")
echo "[$(date '+%F %T')] sample=$SAMPLE shard=$SHARD/$NSHARDS pod5=$POD5DIR"

OUT="$SHARDROOT/$SAMPLE/${SAMPLE}.shard${SHARD}.sorted.bam"
if [ -s "$OUT" ] && samtools quickcheck "$OUT" 2>/dev/null; then
  echo "shard already done: $OUT"; exit 0
fi

"$DOR" basecaller sup,5mCG_5hmCG "$POD5DIR" \
    --models-directory "$MODELS" \
    --reference "$REF" \
    --recursive \
    --device cuda:all \
    > "$SHARDROOT/$SAMPLE/${SAMPLE}.shard${SHARD}.unsorted.bam"

samtools sort -@ "$SLURM_CPUS_PER_TASK" -T "$SHARDROOT/$SAMPLE/${SAMPLE}.shard${SHARD}.st" \
    -o "$OUT" "$SHARDROOT/$SAMPLE/${SAMPLE}.shard${SHARD}.unsorted.bam"
rm -f "$SHARDROOT/$SAMPLE/${SAMPLE}.shard${SHARD}.unsorted.bam"
echo "[$(date '+%F %T')] DONE shard $SAMPLE/$SHARD -> $OUT"
