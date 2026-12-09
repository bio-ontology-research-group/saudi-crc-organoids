#!/bin/bash
# Fast single-pod5 validation of the Dorado 5mC re-basecall before fanning out the full array:
# confirms offline model resolution (--models-directory), MM/ML methylation tags, and alignment.
#SBATCH --job-name=crc-dorado-val
#SBATCH --account=pi-hohndor
#SBATCH --gpus=1
#SBATCH --constraint=a100
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=2:00:00
#SBATCH --output=/encrypted/e3008/organoid/analysis/ont/logs/dorado_validate_%j.log
set -euo pipefail
source /usr/share/Modules/init/bash; module load samtools/1.16.1
DOR=/ibex/sw/rl9g/dorado/1.1.1/linux_binary/dorado-1.1.1-linux-x64/bin/dorado
MODELS=/encrypted/e3008/organoid/refs/dorado_models
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
P5=$(find /encrypted/e3008/BCL/PromethION/encrypted_20241006_P19U1_new/encrypted_20241006_P19U1_D2135_C9/ -ipath '*pod5*' -iname '*.pod5' -print -quit)
OUT=/encrypted/e3008/organoid/analysis/ont/validate
mkdir -p "$OUT"
echo "validating on single pod5: $P5"
"$DOR" basecaller sup,5mCG_5hmCG "$P5" --models-directory "$MODELS" --reference "$REF" --device cuda:all > "$OUT/val.unsorted.bam"
samtools sort -@ 8 -o "$OUT/val.bam" "$OUT/val.unsorted.bam"; samtools index "$OUT/val.bam"
echo ===FLAGSTAT===; samtools flagstat "$OUT/val.bam" | head -6
set +o pipefail
echo ===MM_TAGGED_in_first_5000===; samtools view "$OUT/val.bam" | head -5000 | grep -c 'MM:Z:' || true
echo ===ALIGNED_EXAMPLE===; samtools view "$OUT/val.bam" | awk '$3!="*"' | head -1 | cut -c1-80
echo VALIDATE_DONE
