#!/bin/bash
# Shard the ultra-deep ONT samples so they can be basecalled on schedulable 2-GPU half-nodes
# instead of starvation-blocked 4-GPU full nodes. For each given sample row in ont_runs.tsv,
# round-robin its pod5 files into NSHARDS symlink dirs and emit a shard manifest. Pure symlinks
# -> safe to run on the login node. Idempotent.
#   Usage: build_shards.sh <NSHARDS> <row> [<row> ...]   (rows are 1-based ont_runs.tsv data rows)
set -euo pipefail
NSHARDS="$1"; shift
RUNS=/encrypted/e3008/organoid/workflows/ont/ont_runs.tsv
SHARDROOT=/ibex/scratch/projects/c2014/crc-organoid/work/dorado_shards
MAN=/encrypted/e3008/organoid/workflows/ont/shard_manifest.tsv
mkdir -p "$SHARDROOT"
printf "sample\tshard\tnshards\tshard_pod5_dir\n" > "$MAN"
for task in "$@"; do
  IFS=$'\t' read -r PAT TYP RUN POD5 NP5 < <(awk -F'\t' -v n="$task" 'NR==n+1' "$RUNS")
  SAMPLE="${PAT}_${TYP}"
  echo ">> $SAMPLE ($NP5 pod5) -> $NSHARDS shards"
  mapfile -t files < <(find "$POD5" -name '*.pod5' | sort)
  [ "${#files[@]}" -eq 0 ] && { echo "  ERROR: no pod5 in $POD5"; exit 1; }
  for k in $(seq 1 "$NSHARDS"); do
    sd="$SHARDROOT/$SAMPLE/shard${k}"
    rm -rf "$sd"; mkdir -p "$sd"
  done
  i=0
  for f in "${files[@]}"; do
    k=$(( i % NSHARDS + 1 ))
    ln -sf "$f" "$SHARDROOT/$SAMPLE/shard${k}/$(basename "$f")"
    i=$(( i + 1 ))
  done
  for k in $(seq 1 "$NSHARDS"); do
    n=$(ls "$SHARDROOT/$SAMPLE/shard${k}"/*.pod5 2>/dev/null | wc -l)
    echo "   shard${k}: $n pod5"
    printf "%s\t%s\t%s\t%s\n" "$SAMPLE" "$k" "$NSHARDS" "$SHARDROOT/$SAMPLE/shard${k}" >> "$MAN"
  done
done
echo "manifest -> $MAN ($(($(wc -l < "$MAN")-1)) shard rows)"
