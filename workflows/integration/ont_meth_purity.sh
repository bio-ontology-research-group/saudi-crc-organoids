#!/bin/bash
#SBATCH --job-name=crc-ont-meth
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/ont_meth/_methpur_%j.log
# Purity-aware ONT methylation: regress tissue vs organoid differential methylation (both vs matched
# normal) -> slope ~ tissue tumour fraction. Patients with organoid+tissue+normal ONT: CRC-10, CRC-14.
set -uo pipefail
WFHV=/encrypted/e3008/organoid/analysis/ont/wfhv
OUT=/encrypted/e3008/organoid/analysis/integration/ont_meth; mkdir -p "$OUT"
RES="$OUT/ont_meth_purity.tsv"
printf "patient\tn_dmr_cpg\tslope_tissue_tumor_fraction\tpearson_r\tmean_abs_delta_organoid\tmean_abs_delta_tissue\n" > "$RES"

bm(){ ls "$WFHV/$1"/*wf_mods*bedmethyl.gz 2>/dev/null | head -1; }

for P in CRC-10 CRC-13 CRC-14; do
  o=$(bm "${P}_cancerOrganoid"); t=$(bm "${P}_cancerTissue"); n=$(bm "${P}_normalTissue")
  [ -s "$o" ] && [ -s "$t" ] && [ -s "$n" ] || { echo "skip $P (missing bedmethyl)"; continue; }
  echo "[$(date '+%T')] methylation purity $P"
  /usr/bin/python3 /encrypted/e3008/organoid/workflows/integration/ont_meth_purity.py "$o" "$t" "$n" "$P" >> "$RES"
done
echo "=== ONT methylation purity (slope ~ tissue tumour fraction) ==="; column -t "$RES"
echo ONT_METH_DONE
