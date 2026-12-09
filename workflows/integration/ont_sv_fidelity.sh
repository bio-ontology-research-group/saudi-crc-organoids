#!/bin/bash
#SBATCH --job-name=crc-sv-fidelity
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/_sv_fidelity_%j.log
# ONT long-read SV fidelity: for each patient with BOTH a cancer-ORGANOID and a cancer-TISSUE ONT
# methylome/SV callset (CRC-10/14/15), SURVIVOR-merge the two Sniffles2 PASS callsets (1 kb window,
# same type) and report shared / organoid-only / tissue-only + recapitulation (fraction of tumour-
# tissue SVs seen in the organoid). WES is exome -> near-zero somatic SVs (documented separately),
# so ONT is the cohort's SV modality. Mirrors the SNV-level fidelity from WES.
set -euo pipefail
source /usr/share/Modules/init/bash
module load survivor/1.0.7 bcftools/1.16

ONT=/encrypted/e3008/organoid/analysis/ont/wfhv
OUT=/encrypted/e3008/organoid/analysis/integration
TMP="$OUT/svf_tmp"; mkdir -p "$TMP"
RES="$OUT/ont_sv_fidelity.tsv"
printf "patient\torganoid_pass_sv\ttissue_pass_sv\tunion\torganoid_present\ttissue_present\tshared\torganoid_only\ttissue_only\tjaccard\ttissue_recapitulation\n" > "$RES"

pass_sort() { bcftools view -f PASS "$1" 2>/dev/null | bcftools sort 2>/dev/null > "$2"; }

for P in CRC-10 CRC-13 CRC-14 CRC-15; do
  o="$ONT/${P}_cancerOrganoid/${P}_cancerOrganoid.wf_sv.vcf.gz"
  t="$ONT/${P}_cancerTissue/${P}_cancerTissue.wf_sv.vcf.gz"
  [ -s "$o" ] && [ -s "$t" ] || { echo "skip $P (missing ONT SV)"; continue; }
  pass_sort "$o" "$TMP/$P.org.vcf"; pass_sort "$t" "$TMP/$P.tis.vcf"
  printf "%s\n%s\n" "$TMP/$P.org.vcf" "$TMP/$P.tis.vcf" > "$TMP/$P.list"
  SURVIVOR merge "$TMP/$P.list" 1000 1 1 0 0 30 "$TMP/$P.merged.vcf" 2>/dev/null
  org=$(grep -vc '^#' "$TMP/$P.org.vcf" || true)
  tis=$(grep -vc '^#' "$TMP/$P.tis.vcf" || true)
  shared=$(grep -v '^#' "$TMP/$P.merged.vcf" | grep -c 'SUPP_VEC=11' || true)
  oonly=$(grep -v '^#' "$TMP/$P.merged.vcf" | grep -c 'SUPP_VEC=10' || true)
  tonly=$(grep -v '^#' "$TMP/$P.merged.vcf" | grep -c 'SUPP_VEC=01' || true)
  tot=$((shared+oonly+tonly)); op=$((shared+oonly)); tp=$((shared+tonly))
  jac=$(awk -v s="$shared" -v t="$tot" 'BEGIN{ if(t>0) printf "%.3f", s/t; else printf "NA" }')
  rec=$(awk -v s="$shared" -v t="$tp" 'BEGIN{ if(t>0) printf "%.3f", s/t; else printf "NA" }')
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$P" "$org" "$tis" "$tot" "$op" "$tp" "$shared" "$oonly" "$tonly" "$jac" "$rec" >> "$RES"
done
echo "=== ONT tissue<->organoid SV fidelity ==="; column -t "$RES"
rm -rf "$TMP"
echo SV_FIDELITY_DONE
