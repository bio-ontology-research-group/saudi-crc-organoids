#!/bin/bash
# Collate MSIsensor-pro per-sample summaries into a cohort MSI table, and the purity-aware-recall
# rescue rows into one table. Run after both job arrays finish. (Light; run on login is fine.)
set -uo pipefail
MSI=/encrypted/e3008/organoid/analysis/integration/msi
REC=/encrypted/e3008/organoid/analysis/integration/recall

# --- MSI: each *.msi summary has header + a data line: Total  Somatic  %unstable ---
# msisensor-pro MSI-High cutoff = 20% (>=20 MSI-H, else MSS).
printf "patient\tsample_type\tsample\ttotal_sites\tunstable_sites\tpct_unstable\tMSI_status\n" > "$MSI/cohort_msi.tsv"
for f in "$MSI"/*.msi; do
  [ -e "$f" ] || continue
  s=$(basename "$f" .msi)
  pat=${s%%_*}; typ=$(echo "$s" | cut -d_ -f2)
  read tot uns pct < <(awk 'NR==2{print $1, $2, $3}' "$f")
  [ -z "${pct:-}" ] && continue
  st=$(awk -v p="$pct" 'BEGIN{ printf (p+0>=20)?"MSI-High":"MSS" }')
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$pat" "$typ" "$s" "$tot" "$uns" "$pct" "$st" >> "$MSI/cohort_msi.tsv"
done
echo "=== COHORT MSI (msisensor-pro) ==="; column -t "$MSI/cohort_msi.tsv" | sort -k1,1
echo "MSI-High samples: $(awk -F'\t' 'NR>1 && $7=="MSI-High"' "$MSI/cohort_msi.tsv" | wc -l)"

# --- recall rescue rows ---
printf "patient\torganoid\ttissue\tunion_sites\tbefore_org_present\tbefore_tis_present\tbefore_shared\tbefore_org_only\tbefore_tis_only\tbefore_recapitulation\tbefore_jaccard\tafter_org_present\tafter_tis_present\tafter_shared\trescued_in_organoid\trescued_in_tissue\trecap_rescued\tjaccard_rescued\tfixed_tissue_shared_after\tfixed_tissue_recap_after\torg_with_tis_support\tforced_sites\tmissing_forced_union_sites\tignored_forced_outside_union\n" > "$REC/recall_rescue_summary.tsv"
cat "$REC"/*.rescue.tsv 2>/dev/null >> "$REC/recall_rescue_summary.tsv"
echo; echo "=== PURITY-AWARE RECALL (rescued concordance) ==="; column -t "$REC/recall_rescue_summary.tsv"
echo COLLECT_DONE
