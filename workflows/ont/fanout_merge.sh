#!/bin/bash
# Launch the per-sample merge for any deep ONT sample whose ALL shards are present+valid and that
# has not yet been merged (no modBAM) nor already submitted (marker). Streams merges as shards
# finish instead of waiting for the whole shard array. Marker-based -> safe to call repeatedly.
set -euo pipefail
source /usr/share/Modules/init/bash; module load samtools/1.16.1 2>/dev/null
MAN=/encrypted/e3008/organoid/workflows/ont/shard_manifest.tsv
SHARDROOT=/ibex/scratch/projects/c2014/crc-organoid/work/dorado_shards
MODBAM=/encrypted/e3008/organoid/analysis/ont/modbam
MARK=/encrypted/e3008/organoid/analysis/ont/modbam/.merge_launched
SB=/encrypted/e3008/organoid/workflows/ont/dorado_merge.sbatch
mkdir -p "$MARK"
mapfile -t SAMPLES < <(awk -F'\t' 'NR>1{print $1}' "$MAN" | awk '!seen[$0]++')
new=""
for i in "${!SAMPLES[@]}"; do
  s="${SAMPLES[$i]}"; task=$((i+1))
  [ -e "$MARK/$s" ] && continue
  [ -s "$MODBAM/$s.bam.bai" ] && { touch "$MARK/$s"; continue; }   # already merged elsewhere
  ns=$(awk -F'\t' -v x="$s" '$1==x{print $3; exit}' "$MAN")
  ready=1
  for k in $(seq 1 "$ns"); do
    sb="$SHARDROOT/$s/${s}.shard${k}.sorted.bam"
    if [ ! -s "$sb" ] || ! samtools quickcheck "$sb" 2>/dev/null; then ready=0; break; fi
  done
  [ "$ready" -eq 0 ] && continue
  touch "$MARK/$s"
  new="${new:+$new,}$task"
  echo "merge-ready: $s (task $task)"
done
if [ -n "$new" ]; then
  cd /encrypted/e3008/organoid/workflows/ont
  sbatch --array="$new" --job-name=crc-merge-stream "$SB"
else
  echo "no samples ready to merge"
fi
