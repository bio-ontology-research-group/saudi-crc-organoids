#!/bin/bash
#SBATCH --job-name=crc-refined
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem=24G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/refined/_refined_%A_%a.log
# ---------------------------------------------------------------------------------------------------
# Purity-aware REFINED somatic callset per patient (cohort-wide version of purity_aware_recall.sh).
# METHODS: For each patient, the union of PASS Mutect2 sites across ALL that patient's cancer samples
# (every organoid passage + every tissue replicate) is force-called (GATK Mutect2 --alleles,
# --force-call-filtered-alleles) jointly across all those cancer samples plus the matched normal. This
# emits per-sample allele depths at every site regardless of the original purity-dependent filters, so
# a mutation called in a high-purity organoid is genotyped in a low-purity tissue (and vice versa) on
# equal footing. Output: refined.<patient>.vcf.gz (all cancer samples + normal). GATK 4.6.2.0.
# ---------------------------------------------------------------------------------------------------
set -uo pipefail
source /usr/share/Modules/init/bash
module load gatk/4.6.2.0 bcftools/1.16 samtools/1.16.1 2>/dev/null
unset GATK_LOCAL_JAR

REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
VC=/encrypted/e3008/organoid/analysis/wes/variant_calling/mutect2
RC=/encrypted/e3008/organoid/analysis/wes/preprocessing/recalibrated
OUT=/encrypted/e3008/organoid/analysis/integration/refined; mkdir -p "$OUT"
PLIST="$OUT/patients.txt"
WORK=/ibex/scratch/projects/c2014/crc-organoid/work/refined_tmp/$SLURM_ARRAY_TASK_ID
mkdir -p "$WORK"; trap 'rm -rf "$WORK"' EXIT

P=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n' "$PLIST")
[ -z "$P" ] && { echo "no patient for task $SLURM_ARRAY_TASK_ID"; exit 0; }
echo "[$(date '+%T')] refined calling patient $P"

# normal sample (from any cancer_vs_normal dir for this patient)
ndir=$(ls -d "$VC/${P}_cancer"*_vs_*/ 2>/dev/null | head -1)
[ -z "$ndir" ] && { echo "no cancer dir for $P"; exit 0; }
nb=$(basename "$ndir"); NRM="${nb##*_vs_}"
ncram="$RC/$NRM/$NRM.recal.cram"
NSM=$(samtools view -H "$ncram" | sed -n 's/.*\tSM:\([^\t]*\).*/\1/p' | head -1)
echo "normal=$NRM SM=$NSM"

# union of PASS sites across all cancer samples; collect cancer CRAMs
: > "$WORK/sites_list.txt"; IargsCancer=()
i=0
for d in "$VC/${P}_cancer"*_vs_*/; do
  [ -d "$d" ] || continue
  b=$(basename "$d"); s="${b%%_vs_*}"
  v=$(ls "$d"/*.mutect2.filtered.vcf.gz 2>/dev/null | head -1); [ -z "$v" ] && continue
  bcftools view -f PASS -G "$v" -Oz -o "$WORK/s$i.vcf.gz" 2>/dev/null; bcftools index -t "$WORK/s$i.vcf.gz"
  echo "$WORK/s$i.vcf.gz" >> "$WORK/sites_list.txt"
  IargsCancer+=(-I "$RC/$s/$s.recal.cram")
  i=$((i+1))
done
echo "cancer samples=$i"
[ "$i" -eq 0 ] && { echo "no cancer samples for $P"; exit 0; }

bcftools concat -a $(cat "$WORK/sites_list.txt") -Ou 2>/dev/null \
  | bcftools norm -m -any -f "$REF" -Ou 2>/dev/null \
  | bcftools sort -Ou 2>/dev/null \
  | bcftools norm -d both -Oz -o "$WORK/union.vcf.gz" 2>/dev/null
bcftools index -t "$WORK/union.vcf.gz"
echo "union sites: $(bcftools view -H "$WORK/union.vcf.gz" | wc -l)"

gatk --java-options "-Xmx20g" Mutect2 -R "$REF" \
  "${IargsCancer[@]}" -I "$ncram" -normal "$NSM" \
  --alleles "$WORK/union.vcf.gz" -L "$WORK/union.vcf.gz" --force-call-filtered-alleles true \
  -O "$OUT/refined.$P.vcf.gz" 2>"$WORK/m2.log" || { echo "Mutect2 FAILED $P"; tail -25 "$WORK/m2.log"; exit 1; }
echo "refined sites: $(bcftools view -H "$OUT/refined.$P.vcf.gz" | wc -l)  samples: $(bcftools query -l "$OUT/refined.$P.vcf.gz" | tr '\n' ' ')"
echo REFINED_DONE
