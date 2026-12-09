# ONT long-read — variants, SV, CNV, 5mC methylation

Workflow: **epi2me-labs/wf-human-variation v2.8.0** (Singularity), per sample. Each PromethION
sample dir has `pod5/`, `fastq_pass/`, and `basecall-sup/reads.fastq`. **No Dorado modBAM exists**
on disk, so 5mC methylation requires a re-basecall of the pod5.

## Step 1 — re-basecall for methylation (GPU)
`dorado basecaller --modified-bases 5mCG_5hmCG sup <pod5_dir>` → aligned modBAM (MM/ML tags),
on the `gpu` partition. `dorado_rebasecall.sbatch` does this per sample into
`/encrypted/e3008/organoid/analysis/ont/modbam/<sample>.bam`.

## Step 2 — wf-human-variation
Per sample: `--snp --sv --cnv --mod` (Clair3 SNV, Sniffles2 SV, CNV, modkit 5mC) against GRCh38.
Somatic mode (`--snp` ClairS / SV somatic) where a tumor+normal ONT pair exists:
- CRC-09 tissue: D2135 (cancer) / D2136 (normal)
- CRC-10: tissue + blood (20241212) + cancer organoid P4 (20250210)
- CRC-13 tissue (20250316/0317/0318/0407) — **pod5 restored by BCL 2026-07-11** (fastq verified
  byte-identical to the prior copies), copied to `/encrypted/e3008/organoid/encrypted_2025*`. Now pod5-backed: cancer tissue = 4 flowcells merged (1D PAY71875 + 2G PBC44855 +
  3D PAW15099 + 3F PBC52704), normal tissue = 20250316 1F PBC44986. Aggregated pod5 under
  `analysis/ont/pod5_agg/CRC-13_{cancerTissue,normalTissue}`; rows appended to `ont_runs.tsv`.
  Re-basecalled (8-way sharded, sup,5mCG_5hmCG) → merged modBAMs → **wf-human-variation DONE
  2026-07-13** (cancerTissue 32.3x, normalTissue 7.9x). CRC-13 now has ONT tumour-vs-normal SV + 5mC
  (tissue) and organoid--tissue SV fidelity (cumulative rescued recap 0.910); integrated into the report.
- CRC-14 tissue: D4738 (cancer) / D4737 (normal); CRC-14/15 organoids (20260607)
- CRC-15: D4736 (cancer organoid, 20260607) + D4740 (cancer tissue, 20260614); no ONT normal is
  available, so SV fidelity is possible but 5mC tumour-vs-normal regression is not.

Germline SV/methylation from normal/blood ONT; differential methylation (modkit dmr) cancer vs normal.
Current processed report denominators (updated 2026-07-13): ONT SV organoid--tissue fidelity is
CRC-10/13/14/15; ONT methylation regression is CRC-10/13/14. Report ONT tables enumerate the full
ONT cohort (CRC-09/10/13/14/15) with N/A(reason) for gaps (CRC-09 no organoid ONT; CRC-15 no ONT
normal), per the no-drop reporting rule.

## Scope notes
- ONT runs `20231004` and `encrypted_20240604` are **NOT CRC** (confirmed) — excluded.
- Sample→patient/type mapping: the public metadata graph, <http://phenomebrowser.net/crc-organoids/>.
Results → `/encrypted/e3008/organoid/analysis/ont/`.
