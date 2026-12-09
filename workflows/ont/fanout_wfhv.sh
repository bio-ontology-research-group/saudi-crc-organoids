#!/bin/bash
# Launch wf-human-variation for any ONT sample whose modBAM is indexed (.bai present) and that
# has NOT yet been launched (no marker in wfhv/.launched/). Marker is created atomically before
# submit so repeated calls never double-launch a sample (avoids out_dir/work_dir races).
set -euo pipefail
RUNS=/encrypted/e3008/organoid/workflows/ont/ont_runs.tsv
MODBAM=/encrypted/e3008/organoid/analysis/ont/modbam
MARK=/encrypted/e3008/organoid/analysis/ont/wfhv/.launched
SB=/encrypted/e3008/organoid/workflows/ont/wfhv_run.sbatch
mkdir -p "$MARK"
new=""
for b in "$MODBAM"/*.bam.bai; do
  [ -e "$b" ] || continue
  s=$(basename "$b" .bam.bai)
  [ -e "$MARK/$s" ] && continue
  idx=$(awk -F"\t" -v s="$s" "NR>1 && \$1\"_\"\$2==s{print NR-1}" "$RUNS")
  [ -z "$idx" ] && continue
  touch "$MARK/$s"
  new="${new:+$new,}$idx"
  echo "queued wfhv: $s (task $idx)"
done
if [ -n "$new" ]; then
  cd /encrypted/e3008/organoid/workflows/ont
  sbatch --array="$new" "$SB"
else
  echo "no new samples to launch"
fi
