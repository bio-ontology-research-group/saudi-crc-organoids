#!/bin/bash
# GENCODE v47 GRCh38 (fasta + GTF) for nf-core/rnaseq, and a GENCODE-derived exome target BED
# (exons merged, +/-50 bp, primary chromosomes) used as sarek --intervals until the official
# Illumina TruSeq Exome manifest is supplied.
set -u
REFS=/encrypted/e3008/organoid/refs
GC=$REFS/gencode
IV=$REFS/intervals
LOG=/encrypted/e3008/organoid/workflows/logs
mkdir -p "$GC" "$IV"
BASE=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47

echo "=== $(date '+%F %T') gencode staging start ===" | tee -a "$LOG/gencode.log"
[ -f "$GC/GRCh38.primary_assembly.genome.fa" ] || {
  wget -q -O "$GC/GRCh38.primary_assembly.genome.fa.gz" "$BASE/GRCh38.primary_assembly.genome.fa.gz" >> "$LOG/gencode.log" 2>&1 \
    && gunzip -f "$GC/GRCh38.primary_assembly.genome.fa.gz"; echo "fasta exit=$?" | tee -a "$LOG/gencode.log"; }
[ -f "$GC/gencode.v47.primary_assembly.annotation.gtf" ] || {
  wget -q -O "$GC/gencode.v47.primary_assembly.annotation.gtf.gz" "$BASE/gencode.v47.primary_assembly.annotation.gtf.gz" >> "$LOG/gencode.log" 2>&1 \
    && gunzip -f "$GC/gencode.v47.primary_assembly.annotation.gtf.gz"; echo "gtf exit=$?" | tee -a "$LOG/gencode.log"; }

# Build exome target BED: all exon features, BED-ize, sort, pad +/-50, merge overlaps.
GTF=$GC/gencode.v47.primary_assembly.annotation.gtf
BED=$IV/exome_targets_GRCh38.bed
if [ -f "$GTF" ] && [ ! -s "$BED" ]; then
  echo "--- building exome BED from GTF" | tee -a "$LOG/gencode.log"
  awk -F'\t' '$3=="exon" && $1 ~ /^chr([0-9]+|X|Y|M)$/ {s=$4-1-50; if(s<0)s=0; print $1"\t"s"\t"$5+50}' "$GTF" \
    | sort -k1,1 -k2,2n \
    | /usr/bin/python3 -c '
import sys
cur=None
for line in sys.stdin:
    c,s,e=line.split(); s=int(s); e=int(e)
    if cur and c==cur[0] and s<=cur[2]:
        cur=(c,cur[1],max(cur[2],e))
    else:
        if cur: print("%s\t%d\t%d"%cur)
        cur=(c,s,e)
if cur: print("%s\t%d\t%d"%cur)
' > "$BED"
  echo "    BED lines=$(wc -l < "$BED")  span_bp=$(awk '{n+=$3-$2}END{print n}' "$BED")" | tee -a "$LOG/gencode.log"
fi
echo "=== $(date '+%F %T') gencode staging done ===" | tee -a "$LOG/gencode.log"
du -sh "$GC" 2>/dev/null | tee -a "$LOG/gencode.log"
echo "GENCODE_DONE $(date '+%F %T')" | tee -a "$LOG/gencode_master.log"
