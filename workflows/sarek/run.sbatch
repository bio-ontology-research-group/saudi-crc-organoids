#!/bin/bash
#SBATCH --job-name=crc-sarek
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=14-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/encrypted/e3008/organoid/analysis/wes/_driver_%j.log
# Driver job: lightweight; nf-core/sarek spawns heavy tasks via the Slurm executor.
set -euo pipefail

source /usr/share/Modules/init/bash
module load nextflow/25.10.4 singularity/3.9.7

export NXF_SINGULARITY_CACHEDIR=/encrypted/e3008/organoid/workflows/singularity-cache
export SINGULARITY_CACHEDIR=$NXF_SINGULARITY_CACHEDIR
export NXF_OFFLINE=true
export NXF_HOME=/ibex/scratch/projects/c2014/crc-organoid/.nextflow

PIPE=/encrypted/e3008/organoid/workflows/pipelines/sarek-3.8.1/3_8_1
WORK=/ibex/scratch/projects/c2014/crc-organoid/work/sarek
HERE=/encrypted/e3008/organoid/workflows
mkdir -p "$WORK" /encrypted/e3008/organoid/analysis/wes

nextflow run "$PIPE" \
    -profile singularity \
    -c "$HERE/common/ibex.config" \
    -params-file "$HERE/sarek/params.yaml" \
    -work-dir "$WORK" \
    -resume \
    -with-report "/encrypted/e3008/organoid/analysis/wes/pipeline_info/exec_report.html" \
    -with-trace  "/encrypted/e3008/organoid/analysis/wes/pipeline_info/trace.txt" \
    -with-timeline "/encrypted/e3008/organoid/analysis/wes/pipeline_info/timeline.html"
