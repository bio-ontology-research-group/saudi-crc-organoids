#!/bin/bash
#SBATCH --job-name=raman-wip-inv
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=slurm-%x-%j.log
# Inventory every WITec .wip/.wid file (tag headers only) and extract small TDGraphs
# (<= 64 pixels: single spectra, cluster averages) plus TDText metadata.
# Run from the run directory (copied scripts in ./code); raw/ is read only.
set -euo pipefail
umask 077
RAW=/encrypted/e3008/organoid/raw/Raman
source /usr/share/Modules/init/bash
module load python/3.11.0 >/dev/null 2>&1
mkdir -p wip_extract
python3 -I code/wip_reader.py "$RAW"/*.wip "$RAW"/*.wid --out wip_inventory.json
python3 -I code/wip_reader.py --extract "$RAW"/*.wip "$RAW"/*.wid --out wip_extract
sha256sum "$RAW"/*.wip "$RAW"/*.wid > wip_sha256.txt
echo DONE
