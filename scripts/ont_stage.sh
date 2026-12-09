#!/bin/bash
# Stage epi2me-labs/wf-human-variation v2.8.0 (pinned, durable on /encrypted) + pre-pull its
# Singularity images into the shared cache, for offline ONT variant/SV/CNV/5mC analysis.
set -u
WF=/encrypted/e3008/organoid/workflows
PIPES=$WF/pipelines
CACHE=$WF/singularity-cache
LOG=$WF/logs
mkdir -p "$PIPES" "$CACHE" "$LOG"
export NXF_SINGULARITY_CACHEDIR="$CACHE"; export SINGULARITY_CACHEDIR="$CACHE"
source /usr/share/Modules/init/bash
module load nextflow/25.10.4 singularity/3.9.7

DST=$PIPES/wf-human-variation-v2.8.0
echo "=== $(date '+%F %T') cloning wf-human-variation v2.8.0 ===" | tee -a "$LOG/dl_ont.log"
[ -d "$DST/.git" ] || git clone --depth 1 -b v2.8.0 https://github.com/epi2me-labs/wf-human-variation "$DST" >> "$LOG/dl_ont.log" 2>&1
echo "clone exit=$?" | tee -a "$LOG/dl_ont.log"

# discover container image URIs referenced by the workflow
imgs=$(grep -rhoE '(ontresearch|quay\.io/[A-Za-z0-9._-]+|community\.wave\.seqera\.io|biocontainers)/[A-Za-z0-9._/-]+:[A-Za-z0-9._-]+' \
        "$DST" --include='*.nf' --include='*.config' 2>/dev/null | sort -u)
echo "=== images referenced ===" | tee -a "$LOG/dl_ont.log"
echo "$imgs" | tee -a "$LOG/dl_ont.log"
for im in $imgs; do
  safe=$(echo "$im" | tr '/:' '__')
  echo "--- pull $im" | tee -a "$LOG/dl_ont.log"
  singularity pull --dir "$CACHE" "${safe}.img" "docker://$im" >> "$LOG/dl_ont.log" 2>&1
  echo "    exit=$?" | tee -a "$LOG/dl_ont.log"
done
echo "ONT_STAGE_DONE $(date '+%F %T')" | tee -a "$LOG/dl_ont_master.log"
