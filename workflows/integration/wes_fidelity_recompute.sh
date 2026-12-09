#!/bin/bash
#SBATCH --job-name=crc-fidelity2
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/_fidelity2_%j.log
# ---------------------------------------------------------------------------------------------------
# PDO somatic-SNV/indel fidelity, recomputed against the HIGHEST-TUMOR-CONTENT tissue replicate.
#
# METHODS: For each patient, among all cancer-tissue Mutect2 callsets we select as the reference the
# replicate with the most PASS somatic calls (a tumor-content proxy; low-cellularity replicates yield
# few true somatic calls and spuriously depress recapitulation). Each sample's Mutect2 "filtered" VCF
# is reduced to PASS records and normalised (bcftools norm -m -any, left-aligned to GRCh38) so variant
# representations are comparable. Each cancer-organoid passage is intersected with its patient's
# reference tissue using `bcftools isec` (match on CHROM/POS/REF/ALT). We report shared, organoid-
# private and tissue-private counts, Jaccard = shared/(shared+org_private+tis_private), and
# recapitulation = shared/tissue_total (fraction of the tumour's somatic calls present in the organoid).
# Tools: bcftools 1.16. Reference: GATK GRCh38 (Homo_sapiens_assembly38.fasta).
# ---------------------------------------------------------------------------------------------------
set -uo pipefail   # NOT -e: per-sample loop must tolerate an individual sample failing
source /usr/share/Modules/init/bash
module load bcftools/1.16

cnt(){ local n; n=$(grep -vc '^#' "$1" 2>/dev/null); echo "${n:-0}"; }  # data-record count, 0-safe

VC=/encrypted/e3008/organoid/analysis/wes/variant_calling/mutect2
OUT=/encrypted/e3008/organoid/analysis/integration
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
RES="$OUT/wes_fidelity_besttissue.tsv"
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT

prep(){ # $1=raw vcf  $2=out prefix : PASS-only, normalised, sorted, indexed; echoes record count.
  # File-based (no streaming pipe into sort) to avoid the intermittent SIGPIPE/empty-output race.
  bcftools view -f PASS "$1" -Oz -o "$2.p.vcf.gz" 2>/dev/null
  bcftools norm -m -any -f "$REF" "$2.p.vcf.gz" -Oz -o "$2.n.vcf.gz" 2>/dev/null
  bcftools sort "$2.n.vcf.gz" -Oz -o "$2.vcf.gz" -T "$2.st" 2>/dev/null
  bcftools index -f -t "$2.vcf.gz" 2>/dev/null
  bcftools view -H "$2.vcf.gz" 2>/dev/null | wc -l
}

declare -A BESTV BESTN BESTS
for d in "$VC"/*cancerTissue*_vs_*/; do
  [ -d "$d" ] || continue
  b=$(basename "$d"); s="${b%%_vs_*}"; p="${s%%_*}"
  v=$(ls "$d"/*.mutect2.filtered.vcf.gz 2>/dev/null | head -1); [ -z "$v" ] && continue
  n=$(bcftools view -H -f PASS "$v" 2>/dev/null | wc -l)
  if [ -z "${BESTN[$p]:-}" ] || [ "$n" -gt "${BESTN[$p]}" ]; then
    BESTV[$p]="$v"; BESTN[$p]="$n"; BESTS[$p]="$s"
  fi
done

printf "patient\torganoid\tref_tissue\tref_tissue_pass\tshared\torganoid_private\ttissue_private\tjaccard\trecapitulation\n" > "$RES"
for d in "$VC"/*cancerOrganoid*_vs_*/; do
  [ -d "$d" ] || continue
  b=$(basename "$d"); s="${b%%_vs_*}"; p="${s%%_*}"
  [ -z "${BESTV[$p]:-}" ] && continue
  ov=$(ls "$d"/*.mutect2.filtered.vcf.gz 2>/dev/null | head -1); [ -z "$ov" ] && continue
  echo "[proc] $s vs ${BESTS[$p]}" >&2
  norg=$(prep "$ov" "$TMP/org"); ntis=$(prep "${BESTV[$p]}" "$TMP/tis")
  [ "${norg:-0}" -gt 0 ] || norg=$(prep "$ov" "$TMP/org")          # one retry on empty org
  [ "${ntis:-0}" -gt 0 ] || ntis=$(prep "${BESTV[$p]}" "$TMP/tis") # one retry on empty tissue
  echo "[proc]   org_records=$norg tis_records=$ntis" >&2
  [ "${norg:-0}" -gt 0 ] && [ "${ntis:-0}" -gt 0 ] || { echo "WARN: empty prep for $s (org=$norg tis=$ntis)" >&2; continue; }
  rm -rf "$TMP/isec"; bcftools isec -p "$TMP/isec" "$TMP/org.vcf.gz" "$TMP/tis.vcf.gz" 2>/dev/null
  opriv=$(cnt "$TMP/isec/0000.vcf"); tpriv=$(cnt "$TMP/isec/0001.vcf"); shared=$(cnt "$TMP/isec/0002.vcf")
  read jac rec < <(awk -v s="$shared" -v o="$opriv" -v t="$tpriv" 'BEGIN{
    u=s+o+t; tt=s+t;
    printf "%s %s\n", (u>0? sprintf("%.3f",s/u):"NA"), (tt>0? sprintf("%.3f",s/tt):"NA") }') || true
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$p" "$s" "${BESTS[$p]}" "${BESTN[$p]}" "$shared" "$opriv" "$tpriv" "$jac" "$rec" >> "$RES"
done

echo "=== fidelity vs highest-PASS-count tissue replicate ==="; column -t "$RES"
echo FIDELITY2_DONE
