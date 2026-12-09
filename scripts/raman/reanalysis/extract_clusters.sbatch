#!/bin/bash
#SBATCH --job-name=raman-clusters
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=16:00:00
#SBATCH --output=logs/slurm-%x-%j.log
# Step 2: process all 119 "Spec.Data N.txt" maps (indices of the sorted list from
# extract_clusters.py --list), 4 in parallel, one single-threaded process each.
# Small outputs -> derived/, per-pixel labels -> pixel/ (inside the run dir;
# raw/ is only read). Also records sha256/size of the txt inputs.
set -euo pipefail
umask 077
RAW="/encrypted/e3008/organoid/raw/Raman/Org cluster txt"
source /usr/share/Modules/init/bash
module load python/3.11.0 >/dev/null 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAW
N=$(python3 -I code/extract_clusters.py --raw-dir "$RAW" --list | python3 -I -c 'import json,sys;print(len(json.load(sys.stdin)))')
seq 0 $((N-1)) | xargs -P 4 -I{} sh -c 'python3 -I code/extract_clusters.py --raw-dir "$RAW" --index {} --wip-inventory wip_inventory.json --small-dir derived --pixel-dir pixel > logs/map_{}.log 2>&1 || echo "FAILED {}"'
( cd "$RAW" && find . -maxdepth 1 -type f -name '*.txt' -printf '%f\t%s\n' | sort ) > txt_sizes.tsv
( cd "$RAW" && find . -maxdepth 1 -type f -name '*.txt' -print0 | sort -z | xargs -0 -P 8 -n 8 sha256sum ) | sort -k2 > txt_sha256.txt
echo DONE
