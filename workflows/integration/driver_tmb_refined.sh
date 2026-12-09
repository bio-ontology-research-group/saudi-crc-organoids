#!/bin/bash
#SBATCH --job-name=crc-drv-tmb
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/refined/_drvtmb_%j.log
# Items 1 & 3 on the refined calls: per-patient driver presence + per-sample somatic load.
set -uo pipefail
source /usr/share/Modules/init/bash
module load bcftools/1.16 2>/dev/null

ANN=/encrypted/e3008/organoid/analysis/wes/annotation/mutect2
INT=/encrypted/e3008/organoid/analysis/integration
OUT="$INT/refined"
DRIVERS="APC TP53 KRAS NRAS BRAF PIK3CA SMAD4 FBXW7 CTNNB1 TCF7L2 SOX9 ARID1A ACVR2A PTEN AMER1"

# driver-gene PASS HIGH/MODERATE sites from existing VEP annotations (exact gene match)
printf "patient\tchrom\tpos\tref\talt\tgene\n" > "$OUT/driver_sites.tsv"
for d in "$ANN"/*cancer*_vs_*/; do
  [ -d "$d" ] || continue
  b=$(basename "$d"); s="${b%%_vs_*}"; pat="${s%%_*}"
  v=$(ls "$d"/*.mutect2.filtered_VEP.ann.vcf.gz 2>/dev/null | head -1); [ -z "$v" ] && continue
  bcftools +split-vep "$v" -d -f '%CHROM\t%POS\t%REF\t%ALT\t%SYMBOL\t%IMPACT\t%FILTER\n' 2>/dev/null \
    | awk -F'\t' -v P="$pat" -v G="$DRIVERS" '
        BEGIN{ n=split(G,a," "); for(i=1;i<=n;i++) D[a[i]]=1 }
        $7=="PASS" && ($6=="HIGH"||$6=="MODERATE") && ($5 in D){ print P"\t"$1"\t"$2"\t"$3"\t"$4"\t"$5 }'
done | sort -u >> "$OUT/driver_sites.tsv"
echo "driver sites: $(($(wc -l < "$OUT/driver_sites.tsv")-1))"

/usr/bin/python3 /encrypted/e3008/organoid/workflows/integration/driver_tmb_refined.py \
  "$OUT" "$OUT/driver_sites.tsv" "$INT"

echo "=== refined per-sample somatic load ==="; column -t "$INT/refined_tmb.tsv"
echo "=== refined driver presence (per patient) ==="; column -t "$INT/refined_drivers.tsv"
echo DRVTMB_DONE
