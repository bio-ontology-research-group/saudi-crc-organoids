#!/bin/bash
#SBATCH --job-name=raman-tca-nmf
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/slurm-%x-%j.log
# Step 9: NMF stand-in for WITec TCA on one map per line x condition (map list in
# code/tca_maps.json). Writes only map-level summaries (tca_nmf.json).
set -euo pipefail
umask 077
source /usr/share/Modules/init/bash
module load python/3.11.0 >/dev/null 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -I code/tca_nmf.py --raw-dir "/encrypted/e3008/organoid/raw/Raman/Org cluster txt" \
  --maps code/tca_maps.json --pixel-dir pixel --small-dir derived --out tca_nmf.json
echo DONE
