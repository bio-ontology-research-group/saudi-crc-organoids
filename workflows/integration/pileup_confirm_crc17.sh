#!/bin/bash
# Allele-specific confirmation of the CRC-17 organoid drivers in the matched TISSUE (even below PASS).
# bcftools mpileup with BAQ off (-B) and permissive quality for maximum low-VAF sensitivity; reports
# ref,alt allelic depth (AD) and VAF for the EXACT organoid alt allele at each driver locus.
set -uo pipefail
module load bcftools/1.16 2>/dev/null
REF=/encrypted/e3008/organoid/refs/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
PRE=/encrypted/e3008/organoid/analysis/wes/preprocessing/recalibrated
# locus = chrom:pos:ref:alt:label
LOCI="chr5:112838399:C:A:APC_stop1 chr5:112839474:C:T:APC_stop2 chr12:25245347:C:T:KRAS chr17:7673802:C:T:TP53 chr17:72123652:G:GCC:SOX9_fs"
for s in CRC-17_cancerOrganoid_M-26-0011 CRC-17_cancerTissue_M-26-0013 CRC-17_cancerTissue_M-25-1203 CRC-17_normalTissue_M-25-1202; do
  cram=$(ls $PRE/$s/*.recal.cram 2>/dev/null | head -1)
  echo "=== $s ==="
  for L in $LOCI; do
    IFS=: read c p r a lab <<< "$L"
    out=$(bcftools mpileup -B -d 20000 -q 1 -Q 13 -f "$REF" -r "$c:$p-$p" -a FORMAT/AD "$cram" 2>/dev/null \
          | bcftools norm -m- -f "$REF" 2>/dev/null \
          | bcftools query -f '%REF %ALT [%AD]\n' 2>/dev/null \
          | awk -v A="$a" '$2==A{print $3}' | head -1)
    if [ -n "$out" ]; then
      ref_d=${out%,*}; alt_d=${out#*,}
      vaf=$(awk -v r="$ref_d" -v t="$alt_d" 'BEGIN{d=r+t; printf (d>0)?"%.3f":"NA", (d>0)?t/d:0}')
      printf "  %-10s %s:%s %s>%s : alt=%s ref=%s VAF=%s\n" "$lab" "$c" "$p" "$r" "$a" "$alt_d" "$ref_d" "$vaf"
    else
      # report total depth even when zero alt observed
      dp=$(bcftools mpileup -B -d 20000 -q 1 -Q 13 -f "$REF" -r "$c:$p-$p" "$cram" 2>/dev/null | bcftools query -f '[%DP]\n' 2>/dev/null | head -1)
      printf "  %-10s %s:%s %s>%s : alt=0 (depth=%s) — not detected\n" "$lab" "$c" "$p" "$r" "$a" "${dp:-NA}"
    fi
  done
done
