#!/bin/bash
# Stage + pin nf-core pipelines (container-bundled) for the CRC organoid multi-omics analysis.
# Runs on an IBEX login node (has internet). Compute nodes are treated as offline,
# so all Singularity images are pre-pulled into a central cacheDir on /encrypted.
set -u

WF=/encrypted/e3008/organoid/workflows
CACHE=$WF/singularity-cache
PIPES=$WF/pipelines
LOG=$WF/logs
mkdir -p "$CACHE" "$PIPES" "$LOG"

export NXF_SINGULARITY_CACHEDIR="$CACHE"
export SINGULARITY_CACHEDIR="$CACHE"
# make `module` available in this non-interactive subshell, then load nextflow + singularity
source /usr/share/Modules/init/bash
module load nextflow/25.10.4 singularity/3.9.7
echo "nextflow=$(command -v nextflow) singularity=$(command -v singularity)"

NF=/ibex/sw/tools/nf-core/miniconda3/envs/nf-core/bin/nf-core

# pipeline:revision pairs (pinned)
declare -a JOBS=(
  "sarek:3.8.1"
  "rnaseq:3.26.0"
  "differentialabundance:2.0.0"
  "quantms:1.2.0"
)

for j in "${JOBS[@]}"; do
  name="${j%%:*}"; rev="${j##*:}"
  out="$PIPES/${name}-${rev}"
  lg="$LOG/dl_${name}.log"
  echo "=== $(date '+%F %T') downloading nf-core/${name} r${rev} -> $out ===" | tee -a "$lg"
  if [ -f "$out/.DONE" ]; then
    echo "already complete (.DONE present), skipping" | tee -a "$lg"; continue
  fi
  rm -rf "$out"   # clear any partial download
  "$NF" pipelines download "$name" \
    -r "$rev" \
    -o "$out" \
    -s singularity \
    -u amend \
    -x none \
    -c yes \
    -d 4 \
    -f >> "$lg" 2>&1
  rc=$?
  if [ $rc -eq 0 ] && [ -d "$out" ]; then touch "$out/.DONE"; fi
  echo "=== $(date '+%F %T') exit=$rc nf-core/${name} ===" | tee -a "$lg"
done

echo "ALL_DOWNLOADS_DONE $(date '+%F %T')" | tee -a "$LOG/dl_master.log"
