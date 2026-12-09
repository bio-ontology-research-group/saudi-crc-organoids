#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=m2_orgnorm
#SBATCH --array=0-1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/demask_mutect2/m2_%A_%a.out
#
# De-mask contamination-hidden somatic drivers in CRC-18/19 by re-calling Mutect2 with the
# PROVEN-NORMAL overgrowth organoid as the matched normal (a clean germline proxy), instead of the
# tumour-contaminated normal tissue. Recovers clonal drivers (e.g. CRC-19 TP53 R175H) that Mutect2
# never proposed against the contaminated normal.
set -uo pipefail
module load gatk/4.6.2.0 samtools/1.16.1 bcftools/1.16
unset GATK_LOCAL_JAR GATK_JAR 2>/dev/null || true   # stale bcbio jar in profile breaks gatk module

A=/encrypted/e3008/organoid/analysis
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
GNOMAD=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Annotation/GATKBundle/af-only-gnomad.hg38.vcf.gz
PRE=$A/wes/preprocessing/recalibrated
OUT=$A/integration/demask_mutect2; mkdir -p "$OUT"

TUM=(CRC-19_cancerTissue_M-26-0015 CRC-18_cancerTissue_M-26-0014)
NRM=(CRC-19_cancerOrganoid_M-25-1208 CRC-18_cancerOrganoid_M-25-1207)
i=$SLURM_ARRAY_TASK_ID
T=${TUM[$i]}; N=${NRM[$i]}; PAT=${T%%_*}
TC=$(ls $PRE/$T/*.recal.cram); NC=$(ls $PRE/$N/*.recal.cram)
gatk GetSampleName -R "$REF" -I "$NC" -O "$OUT/${PAT}_sm.txt" || { echo GETSAMPLENAME_FAIL; exit 1; }
SM=$(cat "$OUT/${PAT}_sm.txt"); [ -z "$SM" ] && { echo "empty SM"; exit 1; }
BED=$(ls $A/wes/variant_calling/cnvkit/${T}_vs_*/*target.bed 2>/dev/null | grep -v antitarget | head -1)
[ -z "$BED" ] && BED=$(ls $A/wes/variant_calling/cnvkit/*/*target.bed | grep -v antitarget | head -1)
echo "[$(date)] $PAT  tumour=$T  proven-normal=$N (SM=$SM)  BED=$(basename $BED)"

gatk Mutect2 -R "$REF" -I "$TC" -I "$NC" -normal "$SM" \
  --germline-resource "$GNOMAD" -L "$BED" --interval-padding 100 \
  -O "$OUT/${PAT}_orgnorm.raw.vcf.gz" || { echo MUTECT2_FAIL; exit 1; }
gatk FilterMutectCalls -R "$REF" -V "$OUT/${PAT}_orgnorm.raw.vcf.gz" \
  -O "$OUT/${PAT}_orgnorm.filt.vcf.gz" || { echo FILTER_FAIL; exit 1; }

echo "=== $PAT PASS calls: $(bcftools view -H -f PASS "$OUT/${PAT}_orgnorm.filt.vcf.gz" | wc -l) ==="
echo "=== TP53 R175H locus chr17:7675088 (should now be PASS for CRC-19) ==="
bcftools view -H "$OUT/${PAT}_orgnorm.filt.vcf.gz" chr17:7675088 2>/dev/null | cut -f1-7
echo "[$(date)] DONE $PAT"
