#!/bin/bash
# nf-core/quantms 1.2.0 — DIA-NN label-free DIA quantification of the 13 CRC cancer-organoid
# timsTOF .d runs (CRC-10/13/14/15). MUST run under Nextflow 24.x: quantms 1.2.0 uses the old
# DSL2 'path ... optional true' syntax that NF>=25 rejects (and nf-core download >=3.5 needs
# NF>=25 — the catch-22 we worked around by cloning + manual image staging).
#SBATCH --job-name=crc-quantms
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/encrypted/e3008/organoid/analysis/proteomics/_driver_%j.log
set -euo pipefail

source /usr/share/Modules/init/bash
module load nextflow/24.10.6 singularity/3.9.7
export NXF_SINGULARITY_CACHEDIR=/encrypted/e3008/organoid/workflows/singularity-cache
export SINGULARITY_CACHEDIR=$NXF_SINGULARITY_CACHEDIR
export NXF_HOME=/ibex/scratch/projects/c2014/crc-organoid/.nextflow

PIPE=/encrypted/e3008/organoid/workflows/pipelines/quantms-1.2.0/1_2_0
WORK=/ibex/scratch/projects/c2014/crc-organoid/work/quantms
HERE=/encrypted/e3008/organoid/workflows
mkdir -p "$WORK" /encrypted/e3008/organoid/analysis/proteomics/pipeline_info
# Nextflow refuses to overwrite an existing -with-trace file; clear stale reports on rerun.
rm -f /encrypted/e3008/organoid/analysis/proteomics/pipeline_info/trace.txt

nextflow run "$PIPE" \
    -profile singularity \
    -c "$HERE/common/ibex.config" \
    --input  "$HERE/proteomics/crc_organoid_dia.sdrf.tsv" \
    --database /encrypted/e3008/organoid/refs/proteomics/uniprot_human_reviewed.fasta \
    --root_folder /encrypted/e3008/organoid/raw/PROTEOMICS \
    --local_input_type d \
    --acquisition_method dia \
    --add_decoys \
    --outdir /encrypted/e3008/organoid/analysis/proteomics \
    -work-dir "$WORK" \
    -resume \
    -with-trace "/encrypted/e3008/organoid/analysis/proteomics/pipeline_info/trace.txt"
