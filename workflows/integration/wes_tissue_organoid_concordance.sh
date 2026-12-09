#!/bin/bash
#SBATCH --job-name=crc-wes-concord
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/_wes_concordance_%j.log
# PDO fidelity at the DNA level: for each patient, compare every cancer-ORGANOID passage's PASS
# somatic variants (Mutect2) against the matched cancer-TISSUE somatic calls via bcftools isec.
# Reports shared / organoid-private / tissue-private counts and Jaccard concordance per pair.
set -euo pipefail
source /usr/share/Modules/init/bash
module load bcftools/1.16

ANN=/encrypted/e3008/organoid/analysis/wes/annotation/mutect2
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
OUT=/encrypted/e3008/organoid/analysis/integration
TMP=$OUT/wes_concord_tmp
mkdir -p "$TMP"
RES="$OUT/wes_tissue_organoid_concordance.tsv"
printf "patient\torganoid\ttissue\tshared\torganoid_private\ttissue_private\tjaccard\torganoid_recapitulation\n" > "$RES"

# normalized, PASS-only, SNV+indel sites for one tumor's VCF -> $2
prep() {
  local vcf="$1" out="$2"
  bcftools view -f PASS "$vcf" 2>/dev/null \
    | bcftools norm -f "$REF" -m -any 2>/dev/null \
    | bcftools sort -Oz -o "$out" 2>/dev/null
  bcftools index -f "$out"
}

# map: tumor_sample -> vcf path
declare -A VCF
for d in "$ANN"/*/; do
  b=$(basename "$d"); tumor="${b%%_vs_*}"
  v="$d/$b.mutect2.filtered_VEP.ann.vcf.gz"
  [ -s "$v" ] && VCF["$tumor"]="$v"
done

patients=$(printf "%s\n" "${!VCF[@]}" | sed -E 's/_(cancer|normal).*//' | sort -u)
for p in $patients; do
  # tissue: prefer the one called vs blood; else first
  tissue=""; for t in "${!VCF[@]}"; do [[ "$t" == ${p}_cancerTissue* ]] && tissue="$t" && break; done
  [ -z "$tissue" ] && continue
  org_list=(); for t in "${!VCF[@]}"; do [[ "$t" == ${p}_cancerOrganoid* ]] && org_list+=("$t"); done
  [ ${#org_list[@]} -eq 0 ] && continue
  prep "${VCF[$tissue]}" "$TMP/${tissue}.vcf.gz"
  for org in "${org_list[@]}"; do
    prep "${VCF[$org]}" "$TMP/${org}.vcf.gz"
    isd="$TMP/isec_${org}"; mkdir -p "$isd"
    bcftools isec -p "$isd" "$TMP/${org}.vcf.gz" "$TMP/${tissue}.vcf.gz" 2>/dev/null
    op=$(grep -vc '^#' "$isd/0000.vcf" 2>/dev/null || true); op=${op:-0}   # organoid-private
    tp=$(grep -vc '^#' "$isd/0001.vcf" 2>/dev/null || true); tp=${tp:-0}   # tissue-private
    sh=$(grep -vc '^#' "$isd/0002.vcf" 2>/dev/null || true); sh=${sh:-0}   # shared
    tot=$((sh+op+tp)); jac=$(awk -v s=$sh -v t=$tot 'BEGIN{printf (t>0)?"%.3f":"NA", s/t}')
    rec=$(awk -v s=$sh -v tp=$tp 'BEGIN{d=s+tp; printf (d>0)?"%.3f":"NA", s/d}')  # frac of tissue variants seen in organoid
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$p" "$org" "$tissue" "$sh" "$op" "$tp" "$jac" "$rec" >> "$RES"
  done
done
echo "=== concordance table ==="; column -t "$RES"
rm -rf "$TMP"
echo WES_CONCORDANCE_DONE
