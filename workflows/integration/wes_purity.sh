#!/bin/bash
#SBATCH --job-name=crc-purity
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/_purity_%j.log
# Extract tumour-sample somatic-SNV allele fractions (Mutect2 PASS biallelic SNVs) for every cancer
# tissue and cancer organoid, then estimate purity via the clonal-VAF-peak method (see wes_purity.py).
set -euo pipefail
source /usr/share/Modules/init/bash
module load bcftools/1.16

VC=/encrypted/e3008/organoid/analysis/wes/variant_calling/mutect2
OUT=/encrypted/e3008/organoid/analysis/integration
AF="$OUT/_af"; mkdir -p "$AF"; rm -f "$AF"/*.af

for d in "$VC"/*cancer*_vs_*/; do
  [ -d "$d" ] || continue
  b=$(basename "$d"); s="${b%%_vs_*}"
  v=$(ls "$d"/*.mutect2.filtered.vcf.gz 2>/dev/null | head -1); [ -z "$v" ] && continue
  # tumour sample = the 'cancer' sample column in this tumour/normal pair
  tname=$(bcftools query -l "$v" 2>/dev/null | grep -i cancer | head -1)
  [ -z "$tname" ] && continue
  bcftools view -f PASS -v snps -m2 -M2 "$v" 2>/dev/null \
    | bcftools query -s "$tname" -f '[%AF]\n' 2>/dev/null > "$AF/$s.af"
done

/usr/bin/python3 /encrypted/e3008/organoid/workflows/integration/wes_purity.py "$AF" "$OUT/wes_tumor_purity.tsv"
echo "=== somatic-VAF clonality proxy (not PureCN purity) ==="; column -t "$OUT/wes_tumor_purity.tsv"
echo PURITY_DONE
