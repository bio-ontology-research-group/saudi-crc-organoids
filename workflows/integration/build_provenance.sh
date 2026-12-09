#!/bin/bash
#SBATCH --job-name=crc-provenance
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=/encrypted/e3008/organoid/analysis/integration/_provenance_%j.log
# Reproducibility record: pinned pipeline versions, container image digests, and sha256 checksums
# of the key (small) result tables/VCFs/reports. The bulk BAM/modBAM/bedMethyl files are excluded
# from checksumming (regenerable; pod5/fastq on /encrypted are the source of truth).
set -euo pipefail
source /usr/share/Modules/init/bash; module load samtools/1.16.1 2>/dev/null
A=/encrypted/e3008/organoid/analysis
WF=/encrypted/e3008/organoid/workflows
PROV="$A/integration/PROVENANCE.md"
MAN="$A/integration/MANIFEST.sha256"

cat > "$PROV" <<'EOF'
# CRC organoid multi-omics — provenance & reproducibility record

## Pinned, container-based pipelines
| Pipeline | Version | Purpose |
|---|---|---|
| nf-core/sarek | 3.8.1 | WES somatic (Mutect2/Strelka2/Manta/CNVkit) + germline (DeepVariant/HaplotypeCaller) + VEP/snpEff |
| nf-core/rnaseq | 3.26.0 | RNA-seq quant (STAR + Salmon, GRCh38/GENCODE) |
| nf-core/differentialabundance | 2.0.0 | DESeq2 paired DE (blocking=patient) |
| nf-core/quantms | 1.2.0 | DIA-MS proteomics (DIA-NN), run under nextflow/24.10.6 |
| epi2me-labs/wf-human-variation | v2.8.0 | ONT germline SNV (Clair3), SV (Sniffles2), CNV (Spectre), 5mC (modkit) |
| Dorado | 1.1.1 | ONT basecalling, model dna_r10.4.1_e8.2_400bps_sup@v5.2.0 + 5mCG_5hmCG |

Reference: GATK GRCh38 (Homo_sapiens_assembly38.fasta). WES capture: TruSeq Exome.
Deep ONT samples (CRC-13/14/15) basecalled via 3-way pod5 sharding on 2-GPU half-nodes + samtools merge
(identical sup-model output; see workflows/ont/{build_shards,dorado_shard,dorado_merge}).

## Singularity image digests
EOF
ls -la "$WF/singularity-cache" 2>/dev/null | awk '/\.img$/{printf "- %s (%.0f MB)\n", $NF, $5/1e6}' >> "$PROV"

# --- checksums of key result artifacts (exclude bulk BAM/modBAM/bedMethyl) ---
: > "$MAN"
{
  find "$A/wes/variant_calling" -name '*.vcf.gz' 2>/dev/null
  find "$A/wes/annotation" -name '*.vcf.gz' 2>/dev/null
  find "$A/rna_de/tables" -name '*.tsv' 2>/dev/null
  find "$A/rna" -name '*.tsv' 2>/dev/null | grep -iE 'gene|tpm|counts'
  find "$A/proteomics" -name '*.tsv' 2>/dev/null
  find "$A/ont/wfhv" -name '*.wf_snp.vcf.gz' -o -name '*.wf_sv.vcf.gz' -o -name '*.wf_cnv.vcf.gz' 2>/dev/null
  find "$A/integration" -name '*.tsv' -o -name '*.md' 2>/dev/null
} 2>/dev/null | sort -u | while read -r f; do
  [ -s "$f" ] && sha256sum "$f"
done >> "$MAN"

echo "PROVENANCE -> $PROV"
echo "MANIFEST   -> $MAN ($(wc -l < "$MAN") files checksummed)"
echo PROVENANCE_DONE
