#!/bin/bash
#SBATCH --job-name=crc-ncm-gt
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=1-13%7
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/ncm/_gt_%A_%a.log
# Genotype each CRC-17/18/19 WES sample at the NGSCheckMate common-SNP panel (20,920 SNPs).
# Per-site allele depths -> VAF, used for sample-identity correlation (ncm_correlate.py).
set -euo pipefail
source /usr/share/Modules/init/bash
module load samtools/1.16.1 bcftools/1.16

REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
BED=/encrypted/e3008/organoid/workflows/tools/NGSCheckMate/SNP/SNP_GRCh38_hg38_wChr.bed
LIST=/encrypted/e3008/organoid/analysis/integration/ncm/sample_list.txt
OUT=/encrypted/e3008/organoid/analysis/integration/ncm/vcf
mkdir -p "$OUT"

CRAM=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n' "$LIST")
SAMPLE=$(basename "$CRAM" .recal.cram)
echo "[$(date '+%T')] genotyping $SAMPLE"

# Region-sorted BED for bcftools, then pileup + call at panel sites with allele depths.
# NGSCheckMate panel BED is not coordinate-sorted -> mpileup -R emits in BED order, so sort the
# stream before compressing (else indexing fails on unsorted positions).
bcftools mpileup -f "$REF" -R "$BED" -a FORMAT/AD,FORMAT/DP -Ou "$CRAM" 2>/dev/null \
  | bcftools call -m -Ou 2>/dev/null \
  | bcftools norm -m -any -f "$REF" -Ou 2>/dev/null \
  | bcftools sort -Oz -o "$OUT/$SAMPLE.vcf.gz" - 2>/dev/null
bcftools index -t "$OUT/$SAMPLE.vcf.gz"
echo "[$(date '+%T')] DONE $SAMPLE  sites=$(bcftools view -H "$OUT/$SAMPLE.vcf.gz" 2>/dev/null | wc -l)"
