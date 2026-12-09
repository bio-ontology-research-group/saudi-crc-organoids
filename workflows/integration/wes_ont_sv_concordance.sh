#!/bin/bash
#SBATCH --job-name=crc-sv-concord
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/_sv_concordance_%j.log
# Cross-platform SV validation: for every tumor sample that has BOTH short-read WES (Manta somatic
# SV, tumor-vs-blood/normal) and long-read ONT (Sniffles2 from wf-human-variation), SURVIVOR-merge
# the two PASS callsets (1 kb breakpoint window, same SV type) and report shared / WES-only / ONT-only.
# Long-read ONT is the more sensitive SV caller, so "WES SVs recovered by ONT" is the key fidelity metric.
set -euo pipefail
source /usr/share/Modules/init/bash
module load survivor/1.0.7 bcftools/1.16

WES=/encrypted/e3008/organoid/analysis/wes/variant_calling/manta
ONT=/encrypted/e3008/organoid/analysis/ont/wfhv
OUT=/encrypted/e3008/organoid/analysis/integration
TMP="$OUT/sv_tmp"; mkdir -p "$TMP"
RES="$OUT/wes_ont_sv_concordance.tsv"
printf "sample\twes_somatic_sv\tont_sv\tshared\twes_only\tont_only\twes_recovered_by_ont\n" > "$RES"

# ONT tumor samples that plausibly have matched WES somatic SV calls
for SAMPLE in CRC-09_cancerTissue CRC-10_cancerOrganoid CRC-10_cancerTissue CRC-13_cancerOrganoid \
              CRC-14_cancerOrganoid CRC-14_cancerTissue CRC-15_cancerOrganoid CRC-15_cancerTissue; do
  ontvcf="$ONT/$SAMPLE/$SAMPLE.wf_sv.vcf.gz"
  [ -s "$ontvcf" ] || { echo "skip $SAMPLE: no ONT SV"; continue; }
  # first matching Manta somatic dir for this sample (tumor_vs_normal)
  wdir=$(ls -d "$WES/${SAMPLE}_"*_vs_* 2>/dev/null | head -1)
  [ -z "$wdir" ] && { echo "skip $SAMPLE: no WES manta somatic dir"; continue; }
  wvcf=$(ls "$wdir"/*.manta.somatic_sv.vcf.gz 2>/dev/null | head -1)
  [ -z "$wvcf" ] && { echo "skip $SAMPLE: no manta somatic_sv"; continue; }

  bcftools view -f PASS "$wvcf"  2>/dev/null | bcftools sort 2>/dev/null > "$TMP/${SAMPLE}.wes.vcf"
  bcftools view -f PASS "$ontvcf" 2>/dev/null | bcftools sort 2>/dev/null > "$TMP/${SAMPLE}.ont.vcf"
  printf "%s\n%s\n" "$TMP/${SAMPLE}.wes.vcf" "$TMP/${SAMPLE}.ont.vcf" > "$TMP/${SAMPLE}.list"
  # SURVIVOR merge: 1kb dist, require same type(1), ignore strand(0), no min support filter, min size 30
  SURVIVOR merge "$TMP/${SAMPLE}.list" 1000 1 1 0 0 30 "$TMP/${SAMPLE}.merged.vcf" 2>/dev/null

  wes=$(grep -vc '^#' "$TMP/${SAMPLE}.wes.vcf" || true)
  ont=$(grep -vc '^#' "$TMP/${SAMPLE}.ont.vcf" || true)
  shared=$(grep -v '^#' "$TMP/${SAMPLE}.merged.vcf" | grep -c 'SUPP_VEC=11' || true)
  wonly=$(grep -v '^#' "$TMP/${SAMPLE}.merged.vcf" | grep -c 'SUPP_VEC=10' || true)
  oonly=$(grep -v '^#' "$TMP/${SAMPLE}.merged.vcf" | grep -c 'SUPP_VEC=01' || true)
  rec=$(awk -v s="$shared" -v w="$wes" 'BEGIN{printf (w>0)?"%.3f":"NA", s/w}')
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$SAMPLE" "$wes" "$ont" "$shared" "$wonly" "$oonly" "$rec" >> "$RES"
done
echo "=== WES<->ONT SV concordance ==="; column -t "$RES"
rm -rf "$TMP"
echo SV_CONCORDANCE_DONE
