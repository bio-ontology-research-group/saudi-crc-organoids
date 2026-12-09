#!/bin/bash
#SBATCH --job-name=crc-ont-sv
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/ont_sv/_svrg_%A_%a.log
# Purity-aware ONT SV fidelity: force-genotype each organoid's + tissue's Sniffles SVs over their
# single saved union. Original PASS presence is retained; force-genotyping can only add a rescued
# presence. Patients with organoid+tissue ONT: CRC-10, CRC-13, CRC-14, CRC-15.
set -euo pipefail
source /usr/share/Modules/init/bash
module load sniffles/2.2 survivor/1.0.7 bcftools/1.16 samtools/1.16.1 2>/dev/null

REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
WFHV=/encrypted/e3008/organoid/analysis/ont/wfhv
MODBAM=/encrypted/e3008/organoid/analysis/ont/modbam
OUT=${ONT_SV_OUT:-/encrypted/e3008/organoid/analysis/integration/ont_sv}
PATIENTS=${ONT_SV_PATIENTS:-/encrypted/e3008/organoid/analysis/integration/ont_sv/patients.txt}
SCORER=${ONT_SV_SCORER:-/encrypted/e3008/organoid/workflows/integration/ont_sv_rescue.py}
mkdir -p "$OUT"
WORK=/ibex/scratch/projects/c2014/crc-organoid/work/ontsv_tmp/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p "$WORK"; trap 'rm -rf "$WORK"' EXIT

P=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n' "$PATIENTS")
[ -z "$P" ] && exit 0
echo "[$(date '+%T')] ONT SV regenotype $P"

osv="$WFHV/${P}_cancerOrganoid/${P}_cancerOrganoid.wf_sv.vcf.gz"
tsv="$WFHV/${P}_cancerTissue/${P}_cancerTissue.wf_sv.vcf.gz"
obam="$MODBAM/${P}_cancerOrganoid.bam"; tbam="$MODBAM/${P}_cancerTissue.bam"
for f in "$osv" "$tsv" "$obam" "$tbam" "$PATIENTS" "$SCORER"; do
  [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }
done

# PASS SVs -> SURVIVOR union (1kb, >=1 caller, type-aware, min len 30)
bcftools view -f PASS "$osv" 2>/dev/null | bcftools sort -Ov -o "$WORK/o.vcf" 2>/dev/null
bcftools view -f PASS "$tsv" 2>/dev/null | bcftools sort -Ov -o "$WORK/t.vcf" 2>/dev/null
printf "%s\n%s\n" "$WORK/o.vcf" "$WORK/t.vcf" > "$WORK/list.txt"
SURVIVOR merge "$WORK/list.txt" 1000 1 1 0 0 30 "$WORK/union.vcf"
echo "union SVs: $(grep -vc '^#' "$WORK/union.vcf")"

# re-genotype the union in each modBAM
sniffles --input "$obam" --reference "$REF" --genotype-vcf "$WORK/union.vcf" \
  --vcf "$OUT/$P.organoid.regt.vcf" -t 8 2>"$OUT/$P.organoid.sniffles.log"
sniffles --input "$tbam" --reference "$REF" --genotype-vcf "$WORK/union.vcf" \
  --vcf "$OUT/$P.tissue.regt.vcf" -t 8 2>"$OUT/$P.tissue.sniffles.log"
cp "$WORK/union.vcf" "$OUT/$P.survivor_union.vcf"

/usr/bin/python3 "$SCORER" "$OUT/$P.survivor_union.vcf" \
  "$OUT/$P.organoid.regt.vcf" "$OUT/$P.tissue.regt.vcf" "$P" > "$OUT/$P.svrescue.tsv"
echo "=== $P SV rescue ==="; cat "$OUT/$P.svrescue.tsv"
echo ONT_SV_DONE
