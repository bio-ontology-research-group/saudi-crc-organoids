#!/bin/bash
#SBATCH --job-name=raman-wip-axes
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/slurm-%x-%j.log
# Full-precision Raman-shift axes, spectral-transformation parameters and
# acquisition text of every TDGraph in every .wip (session identification).
set -euo pipefail
umask 077
RAW=/encrypted/e3008/organoid/raw/Raman
source /usr/share/Modules/init/bash
module load python/3.11.0 >/dev/null 2>&1
python3 -I code/wip_reader.py --axes "$RAW"/*.wip "$RAW"/*.wid --out wip_axes.json
echo DONE
