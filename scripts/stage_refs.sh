#!/bin/bash
# Mirror the GATK.GRCh38 igenomes subset sarek needs + the VEP cache, to /encrypted (offline-ready).
set -u
REFS=/encrypted/e3008/organoid/refs
IG=$REFS/igenomes/Homo_sapiens/GATK/GRCh38
LOG=/encrypted/e3008/organoid/workflows/logs
mkdir -p "$IG" "$LOG"

S3=s3://ngi-igenomes/igenomes/Homo_sapiens/GATK/GRCh38
AWS="uvx --from awscli aws s3 sync --no-sign-request --region eu-west-1 --only-show-errors"

echo "=== $(date '+%F %T') ref staging start ===" | tee -a "$LOG/refs.log"
for sub in Sequence/WholeGenomeFasta Sequence/BWAIndex Annotation/GATKBundle Annotation/ASCAT Annotation/intervals; do
  echo "--- syncing $sub" | tee -a "$LOG/refs.log"
  $AWS "$S3/$sub/" "$IG/$sub/" >> "$LOG/refs.log" 2>&1
  echo "    exit=$? $sub" | tee -a "$LOG/refs.log"
done

# VEP cache (GRCh38, Ensembl release 115) for sarek --step annotate
VEPDIR=$REFS/vep_cache
mkdir -p "$VEPDIR"
VEPTAR=$VEPDIR/homo_sapiens_vep_115_GRCh38.tar.gz
if [ ! -d "$VEPDIR/homo_sapiens/115_GRCh38" ]; then
  echo "--- downloading VEP cache 115 GRCh38" | tee -a "$LOG/refs.log"
  wget -q -O "$VEPTAR" "https://ftp.ensembl.org/pub/release-115/variation/indexed_vep_cache/homo_sapiens_vep_115_GRCh38.tar.gz" >> "$LOG/refs.log" 2>&1 \
    && tar -xzf "$VEPTAR" -C "$VEPDIR" >> "$LOG/refs.log" 2>&1 && rm -f "$VEPTAR"
  echo "    VEP exit=$?" | tee -a "$LOG/refs.log"
fi

echo "=== $(date '+%F %T') ref staging done ===" | tee -a "$LOG/refs.log"
du -sh "$IG" "$VEPDIR" 2>/dev/null | tee -a "$LOG/refs.log"
echo "REFS_DONE $(date '+%F %T')" | tee -a "$LOG/refs_master.log"
