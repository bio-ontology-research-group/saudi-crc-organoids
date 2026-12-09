#!/bin/bash
# Merge per-shard sorted BAMs into the final per-sample modBAM (one array task per deep sample).
# Run with --dependency=afterok:<shard_array_jobid>. Verifies all shards are present before
# merging; writes modbam/<SAMPLE>.bam + index, the same artifact the non-sharded path produces.
#SBATCH --job-name=crc-dorado-merge
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --array=1-6
#SBATCH --output=/encrypted/e3008/organoid/analysis/ont/logs/merge_%A_%a.log
set -euo pipefail

source /usr/share/Modules/init/bash
module load samtools/1.16.1

MAN=/encrypted/e3008/organoid/workflows/ont/shard_manifest.tsv
SHARDROOT=/ibex/scratch/projects/c2014/crc-organoid/work/dorado_shards
OUTDIR=/encrypted/e3008/organoid/analysis/ont/modbam
mkdir -p "$OUTDIR"

# Unique sample list (preserve manifest order); pick this task's sample.
mapfile -t SAMPLES < <(awk -F'\t' 'NR>1{print $1}' "$MAN" | awk '!seen[$0]++')
SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID-1))]:-}"
[ -z "$SAMPLE" ] && { echo "no sample for task $SLURM_ARRAY_TASK_ID"; exit 0; }
NSHARDS=$(awk -F'\t' -v s="$SAMPLE" '$1==s{print $3; exit}' "$MAN")
echo "[$(date '+%F %T')] merge sample=$SAMPLE nshards=$NSHARDS"

OUT="$OUTDIR/${SAMPLE}.bam"
if [ -s "$OUT" ] && [ -s "$OUT.bai" ] && samtools quickcheck "$OUT" 2>/dev/null; then
  echo "already merged: $OUT"; exit 0
fi

shards=()
for k in $(seq 1 "$NSHARDS"); do
  sb="$SHARDROOT/$SAMPLE/${SAMPLE}.shard${k}.sorted.bam"
  if [ ! -s "$sb" ] || ! samtools quickcheck "$sb" 2>/dev/null; then
    echo "ERROR: shard $k not ready ($sb)"; exit 1
  fi
  shards+=("$sb")
done

samtools merge -f -@ "$SLURM_CPUS_PER_TASK" "$OUT" "${shards[@]}"
samtools index -@ "$SLURM_CPUS_PER_TASK" "$OUT"
echo "[$(date '+%F %T')] DONE merge -> $OUT"

set +o pipefail
samtools quickcheck "$OUT" && echo QUICKCHECK_OK
echo -n "basecall_model: "; samtools view -H "$OUT" 2>/dev/null | grep -oE "basecall_model=[^[:space:]]+" | head -1
echo "MM/ML tagged reads (first 10000): $(samtools view "$OUT" 2>/dev/null | head -10000 | grep -c 'MM:Z:')"
