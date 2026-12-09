#!/bin/bash
#SBATCH --job-name=crc-dmr
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/_diff_methylation_%j.log
# Cancer-vs-normal 5mC differential methylation for every ONT pair that has a matched normal-tissue
# methylome. Tissue tumours and organoids are each compared to that patient's normal tissue.
set -euo pipefail
W=/encrypted/e3008/organoid/analysis/ont/wfhv
S=/encrypted/e3008/organoid/workflows/integration/ont_diff_methylation.py
OUT=/encrypted/e3008/organoid/analysis/integration
RES="$OUT/ont_diff_methylation.tsv"
bm() { echo "$W/$1/$1.wf_mods.bedmethyl.gz"; }

printf "comparison\tn_cpg_compared\tmean_meth_normal\tmean_meth_cancer\tmean_delta\thyper_gt25\thypo_gt25\tstrong_hyper_gt50\tstrong_hypo_gt50\n" > "$RES"

# normal_tissue  cancer_sample  label
run() {
  local norm="$1" canc="$2" label="$3"
  local nf cf; nf=$(bm "$norm"); cf=$(bm "$canc")
  if [ -s "$nf" ] && [ -s "$cf" ]; then
    echo "[$(date '+%T')] $label"
    /usr/bin/python3 "$S" "$nf" "$cf" "$label" "$RES" 5
  else
    echo "skip $label (missing bedMethyl)"
  fi
}

run CRC-09_normalTissue CRC-09_cancerTissue   "CRC-09_cancerTissue_vs_normalTissue"
run CRC-10_normalTissue CRC-10_cancerTissue   "CRC-10_cancerTissue_vs_normalTissue"
run CRC-10_normalTissue CRC-10_cancerOrganoid "CRC-10_cancerOrganoid_vs_normalTissue"
run CRC-14_normalTissue CRC-14_cancerTissue   "CRC-14_cancerTissue_vs_normalTissue"
run CRC-14_normalTissue CRC-14_cancerOrganoid "CRC-14_cancerOrganoid_vs_normalTissue"
run CRC-13_normalTissue CRC-13_cancerTissue   "CRC-13_cancerTissue_vs_normalTissue"
run CRC-13_normalTissue CRC-13_cancerOrganoid "CRC-13_cancerOrganoid_vs_normalTissue"

echo "=== cancer-vs-normal 5mC differential methylation ==="; column -t "$RES"
echo DIFF_METHYLATION_DONE
