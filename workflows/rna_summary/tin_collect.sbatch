#!/bin/bash
#SBATCH --job-name=crc-rna-tin-collect
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=00:10:00
#SBATCH --mem=1G
#SBATCH --output=/encrypted/e3008/organoid/analysis/rna_summary/tin/_collect_%j.log
# Collect the median transcript integrity number of every library into one table.
set -euo pipefail
cd /encrypted/e3008/organoid/analysis/rna_summary/tin
printf 'library\tsample\tmeanTIN\tmedTIN\tsdTIN\n' > ../medtin.tsv
for f in *.summary.txt; do
  tail -n 1 "$f" | awk -F'\t' '{s=$1; sub(/\.markdup\.sorted\.bam$/,"",s); l=s; sub(/.*_/,"",l); print l"\t"s"\t"$2"\t"$3"\t"$4}' >> ../medtin.tsv
done
wc -l ../medtin.tsv
