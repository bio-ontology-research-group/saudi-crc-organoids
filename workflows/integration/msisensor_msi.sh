#!/bin/bash
#SBATCH --job-name=crc-msi
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem=24G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/msi/_msi_%A_%a.log
# MSIsensor-pro per tumour/normal pair. CRAMs are converted to BAM (with the GRCh38 reference) in
# scratch first, since msisensor-pro reads BAM. Output *.msi summary gives %unstable microsatellites
# (msisensor-pro MSI-High threshold = 20%). Pairs listed in msi/msi_pairs.txt (tumour<TAB>normal).
set -uo pipefail
source /usr/share/Modules/init/bash
module load samtools/1.16.1 2>/dev/null
module load singularity/3.9.7 2>/dev/null || module load singularity 2>/dev/null

IMG=/encrypted/e3008/organoid/workflows/singularity-cache/msisensor-pro%3A1.3.0--hfef96ef_0.img
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
RC=/encrypted/e3008/organoid/analysis/wes/preprocessing/recalibrated
OUT=/encrypted/e3008/organoid/analysis/integration/msi
PAIRS="$OUT/msi_pairs.txt"
WORK=/ibex/scratch/projects/c2014/crc-organoid/work/msi_tmp/$SLURM_ARRAY_TASK_ID
mkdir -p "$WORK"; trap 'rm -rf "$WORK"' EXIT

read T N < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n' "$PAIRS")
[ -z "$T" ] && { echo "no pair for task $SLURM_ARRAY_TASK_ID"; exit 0; }
echo "[$(date '+%T')] MSI tumor=$T normal=$N"

to_bam(){ # sample -> $WORK/sample.bam (+ index)
  samtools view -@6 -T "$REF" -b -o "$WORK/$1.bam" "$RC/$1/$1.recal.cram" 2>/dev/null
  samtools index "$WORK/$1.bam"
}
to_bam "$T"; to_bam "$N"

singularity exec -B /encrypted -B /ibex "$IMG" msisensor-pro msi \
  -d "$OUT/microsatellites.list" -n "$WORK/$N.bam" -t "$WORK/$T.bam" -o "$OUT/$T.msi" -b 6 2>/dev/null

echo "=== $T result ==="; cat "$OUT/$T.msi" 2>/dev/null
echo MSI_PAIR_DONE
