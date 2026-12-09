#!/bin/bash
# Pull nf-core/quantms 1.2.0 Singularity images into the shared cache.
# galaxyproject's depot singularity service is reachable but very slow for large R images
# (msstats etc. time out), so we pull the same biocontainers from quay.io via docker:// (fast)
# and SAVE them under the depot-derived filename Nextflow's SingularityCache.simpleName expects
# (strip 'https://', replace ':' and '/' with '-', append .img). DIA-NN comes from its own host.
set -u
source /usr/share/Modules/init/bash
module load singularity/3.9.7
CACHE=/encrypted/e3008/organoid/workflows/singularity-cache
D=/encrypted/e3008/organoid/workflows/pipelines/quantms-1.2.0/1_2_0
LOG=/encrypted/e3008/organoid/workflows/logs/pull_quantms.log
mkdir -p "$CACHE"; : > "$LOG"

simplename() {  # depot/biocontainers https URL -> nextflow cache filename
  local n="${1#https://}"; n="${n//:/-}"; n="${n//\//-}"
  case "$n" in *.img) echo "$n";; *) echo "$n.img";; esac
}

ok=0; fail=0
# depot.galaxyproject.org images -> pull equivalent from quay.io/biocontainers
mapfile -t DEPOT < <(grep -rhoE "https://depot.galaxyproject.org/singularity/[^ \"']+" "$D"/modules 2>/dev/null | sort -u)
for url in "${DEPOT[@]}"; do
  fimg=$(simplename "$url")
  nametag="${url##*/singularity/}"            # NAME:TAG
  [ -s "$CACHE/$fimg" ] && { echo "exists $fimg" | tee -a "$LOG"; ok=$((ok+1)); continue; }
  echo "=== $(date +%T) quay pull $nametag -> $fimg ===" | tee -a "$LOG"
  if singularity pull --dir "$CACHE" "$fimg" "docker://quay.io/biocontainers/$nametag" >>"$LOG" 2>&1; then
    ok=$((ok+1)); echo "OK $fimg" | tee -a "$LOG"
  else
    fail=$((fail+1)); echo "FAIL $fimg" | tee -a "$LOG"
  fi
done
# DIA-NN (its own biocontainers.pro host) — keep if already pulled, else fetch
DIANN=$(grep -rhoE "https://containers.biocontainers.pro/[^ \"']+\.img" "$D"/modules 2>/dev/null | sort -u | head -1)
if [ -n "$DIANN" ]; then
  fimg=$(simplename "$DIANN")
  if [ -s "$CACHE/$fimg" ]; then echo "exists $fimg" | tee -a "$LOG"; ok=$((ok+1))
  else
    echo "=== $(date +%T) pull diann $DIANN ===" | tee -a "$LOG"
    singularity pull --dir "$CACHE" "$fimg" "$DIANN" >>"$LOG" 2>&1 && { ok=$((ok+1)); echo "OK $fimg" | tee -a "$LOG"; } || { fail=$((fail+1)); echo "FAIL $fimg" | tee -a "$LOG"; }
  fi
fi
echo "QUANTMS_IMAGES_DONE ok=$ok fail=$fail" | tee -a "$LOG"
