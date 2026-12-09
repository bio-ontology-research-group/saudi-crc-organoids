#!/bin/bash
#SBATCH --job-name=crc-drivers
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/_drivers_%j.log
# Per-tumour CRC driver-gene somatic mutations from Mutect2 + VEP. For every tumour (cancer tissue
# and cancer organoid, each vs its matched normal), pull PASS variants with HIGH/MODERATE impact in
# canonical CRC driver genes -> one row per (sample, gene) with worst consequence + protein change.
set -euo pipefail
source /usr/share/Modules/init/bash
module load bcftools/1.16

ANN=/encrypted/e3008/organoid/analysis/wes/annotation/mutect2
OUT=/encrypted/e3008/organoid/analysis/integration
RES="$OUT/wes_driver_mutations.tsv"
DRIVERS="APC,TP53,KRAS,NRAS,BRAF,PIK3CA,SMAD4,FBXW7,CTNNB1,TCF7L2,SOX9,ARID1A,ACVR2A,PTEN,AMER1"
printf "sample\tgene\tconsequence\timpact\tprotein_change\n" > "$RES"

for d in "$ANN"/*_vs_*/; do
  b=$(basename "$d"); tumor="${b%%_vs_*}"
  # keep only cancer samples (skip any normal-vs dirs, though mutect2 dirs are tumor_vs_normal)
  case "$tumor" in *cancer*) : ;; *) continue ;; esac
  v=$(ls "$d"/*.mutect2.filtered_VEP.ann.vcf.gz 2>/dev/null | head -1)
  [ -z "$v" ] && continue
  bcftools +split-vep "$v" -d -f '%FILTER\t%SYMBOL\t%Consequence\t%IMPACT\t%HGVSp\n' 2>/dev/null \
    | awk -F'\t' -v S="$tumor" -v G="$DRIVERS" '
        BEGIN{ n=split(G,a,","); for(i=1;i<=n;i++) D[a[i]]=1 }
        $1=="PASS" && ($4=="HIGH"||$4=="MODERATE") && ($2 in D) {
          key=$2; cons=$3; imp=$4; hp=$5
          # keep one row per gene: prefer HIGH over MODERATE, else first seen
          if(!(key in seen) || (imp=="HIGH" && impv[key]!="HIGH")){ seen[key]=cons"\t"imp"\t"hp; impv[key]=imp }
        }
        END{ for(g in seen) print S"\t"g"\t"seen[g] }'
done | sort >> "$RES"

echo "=== CRC driver somatic mutations (HIGH/MODERATE, PASS) ==="; column -t -s $'\t' "$RES" | head -80
echo "rows: $(($(wc -l < "$RES")-1))"
echo DRIVERS_DONE
