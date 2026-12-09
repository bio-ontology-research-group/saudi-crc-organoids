#!/bin/bash
#SBATCH --job-name=crc-msi-scan
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/msi/_scan_%j.log
# One-time: scan GRCh38 for homopolymer/microsatellite loci (msisensor-pro reference list).
set -euo pipefail
source /usr/share/Modules/init/bash; module load singularity/3.9.7 2>/dev/null || module load singularity 2>/dev/null
IMG=/encrypted/e3008/organoid/workflows/singularity-cache/msisensor-pro%3A1.3.0--hfef96ef_0.img
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
OUT=/encrypted/e3008/organoid/analysis/integration/msi; mkdir -p "$OUT"
singularity exec -B /encrypted "$IMG" msisensor-pro scan -d "$REF" -o "$OUT/microsatellites.list"
echo "microsatellite loci: $(wc -l < "$OUT/microsatellites.list")"
echo MSI_SCAN_DONE
