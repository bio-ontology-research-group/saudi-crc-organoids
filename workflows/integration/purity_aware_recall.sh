#!/bin/bash
#SBATCH --job-name=crc-recall
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem=24G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/recall/_recall_%A_%a.log
# ---------------------------------------------------------------------------------------------------
# Purity-aware somatic re-calling for the flagged organoid/tissue pairs.
#
# METHODS: To test whether an organoid's somatic mutations are present in its low-purity matched tissue
# below the default detection threshold, we force-call (GATK Mutect2 --alleles, --force-call-filtered-
# alleles) the UNION of organoid-PASS and tissue-PASS Mutect2 sites jointly across the organoid, tissue
# and matched-normal CRAMs. This re-interrogates every site in all three samples with local reassembly,
# emitting per-sample allele depths regardless of the original purity-dependent VAF filters. Original
# PASS membership is retained; direct read support (recall_rescue.py) may only add presence at a site
# that was private before force-calling. Rescued recapitulation = cumulative shared / cumulative tissue,
# with the same-pair PASS state and a fixed-original-tissue sensitivity metric reported alongside it.
# Tools: GATK 4.6.2.0, bcftools 1.16. Triples in recall/recall_triples.txt: patient organoid tissue normal.
# ---------------------------------------------------------------------------------------------------
set -euo pipefail
source /usr/share/Modules/init/bash
module load gatk/4.6.2.0 bcftools/1.16 samtools/1.16.1 2>/dev/null
unset GATK_LOCAL_JAR   # the login env points this at a missing bcbio gatk-4.1.7.0 jar; use the module's

REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
VC=/encrypted/e3008/organoid/analysis/wes/variant_calling/mutect2
RC=/encrypted/e3008/organoid/analysis/wes/preprocessing/recalibrated
OUT=${RECALL_OUT:-/encrypted/e3008/organoid/analysis/integration/recall}; mkdir -p "$OUT"
TRIP="$OUT/recall_triples.txt"
WORK=/ibex/scratch/projects/c2014/crc-organoid/work/recall_tmp/$SLURM_ARRAY_TASK_ID
mkdir -p "$WORK"; trap 'rm -rf "$WORK"' EXIT
SCORER=${RECALL_SCORER:-/encrypted/e3008/organoid/workflows/integration/recall_rescue.py}

read PAT ORG TIS NRM < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n' "$TRIP")
[ -z "$ORG" ] && { echo "no triple for task $SLURM_ARRAY_TASK_ID"; exit 0; }
echo "[$(date '+%T')] $PAT  org=$ORG tis=$TIS normal=$NRM"

ovcf=$(ls "$VC/${ORG}_vs_"*/*.mutect2.filtered.vcf.gz | head -1)
tvcf=$(ls "$VC/${TIS}_vs_"*/*.mutect2.filtered.vcf.gz | head -1)
ocram="$RC/$ORG/$ORG.recal.cram"; tcram="$RC/$TIS/$TIS.recal.cram"; ncram="$RC/$NRM/$NRM.recal.cram"

# --- fixed union plus normalized per-sample PASS membership ---
prep_pass() {
  bcftools view -f PASS -G "$1" -Ou 2>/dev/null \
    | bcftools norm -m -any -f "$REF" -Ou 2>/dev/null \
    | bcftools sort -Oz -o "$2" 2>/dev/null
  bcftools index -f -t "$2"
}
ORG_PASS="$OUT/$ORG.organoid.pass.norm.vcf.gz"
TIS_PASS="$OUT/$ORG.tissue.pass.norm.vcf.gz"
UNION="$OUT/$ORG.union.vcf.gz"
prep_pass "$ovcf" "$ORG_PASS"
prep_pass "$tvcf" "$TIS_PASS"
bcftools concat -a "$ORG_PASS" "$TIS_PASS" -Ou 2>/dev/null \
  | bcftools sort -Ou 2>/dev/null \
  | bcftools norm -d both -Oz -o "$UNION" 2>/dev/null
bcftools index -f -t "$UNION"
echo "union sites: $(bcftools view -H "$UNION" | wc -l)"

# --- normal read-group sample name (Mutect2 -normal) ---
NSM=$(samtools view -H "$ncram" | sed -n 's/.*\tSM:\([^\t]*\).*/\1/p' | head -1)
echo "normal SM=$NSM"

# --- joint force-call across organoid + tissue + normal at the union sites ---
FORCED="$OUT/$ORG.forced.vcf.gz"
if [ "${REUSE_FORCED_VCF:-0}" = 1 ] && [ -s "$FORCED" ]; then
  echo "reusing existing forced VCF: $FORCED"
else
  gatk --java-options "-Xmx20g" Mutect2 -R "$REF" \
    -I "$ocram" -I "$tcram" -I "$ncram" -normal "$NSM" \
    --alleles "$UNION" -L "$UNION" \
    --force-call-filtered-alleles true \
    -O "$FORCED" 2>"$WORK/m2.log" || { echo "Mutect2 FAILED for $ORG"; tail -20 "$WORK/m2.log"; exit 1; }
fi

/usr/bin/python3 "$SCORER" "$FORCED" "$ORG_PASS" "$TIS_PASS" "$PAT" "$ORG" "$TIS" \
  > "$OUT/$ORG.rescue.tsv"
echo "=== rescue row ($ORG) ==="; cat "$OUT/$ORG.rescue.tsv"
echo RECALL_DONE
