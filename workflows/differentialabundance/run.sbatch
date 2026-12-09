#!/bin/bash
#SBATCH --job-name=crc-de
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/encrypted/e3008/organoid/analysis/rna_de/_driver_%j.log
set -euo pipefail

source /usr/share/Modules/init/bash
module load nextflow/25.10.4 singularity/3.9.7

export NXF_SINGULARITY_CACHEDIR=/encrypted/e3008/organoid/workflows/singularity-cache
export SINGULARITY_CACHEDIR=$NXF_SINGULARITY_CACHEDIR
export NXF_OFFLINE=true
export NXF_HOME=/ibex/scratch/projects/c2014/crc-organoid/.nextflow

PIPE=/encrypted/e3008/organoid/workflows/pipelines/differentialabundance-2.0.0/2_0_0
WORK=/ibex/scratch/projects/c2014/crc-organoid/work/differentialabundance
HERE=/encrypted/e3008/organoid/workflows
mkdir -p "$WORK" /encrypted/e3008/organoid/analysis/rna_de/pipeline_info

nextflow run "$PIPE" \
    -profile singularity \
    -c "$HERE/common/ibex.config" \
    -params-file "$HERE/differentialabundance/params.yaml" \
    -work-dir "$WORK" \
    -resume \
    -with-report "/encrypted/e3008/organoid/analysis/rna_de/pipeline_info/exec_report.html" \
    -with-trace  "/encrypted/e3008/organoid/analysis/rna_de/pipeline_info/trace.txt"
