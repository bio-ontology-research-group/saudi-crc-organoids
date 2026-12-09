#!/bin/sh
# Run Manola's 27 Oct pipeline on the 94 cluster-average spectra and compare it
# with what she reported and with our independent re-analysis (REPORT.md).
#   run_delivered/   her code unmodified, inputs/spectra (raw-count blank): stops at the blank guard
#   run_rawblank/    her code with ONE change (patches/rawblank.diff): the raw-offset guard
#                    limit raised so the raw-count blank is accepted       <- the main run
#   run_normblank/   her code unmodified, blank replaced by our Shape/unit-intensity stand-in
#                    for the missing 'Norm_' export (make_norm_blank.py): rejected by her RMS check
#   run_normdelivered/ her code UNMODIFIED, inputs/spectra_normdelivered = the same 94 spectra
#                    with the 'Norm_' blank export she delivered on 1 Nov (H_N, REPORT.md (f))
#   run_hermatrix/   her stage 2 unmodified, run on her own stage-1 matrix (xlsx sheet 2)
#   run_ourspectra/  her code (as run_rawblank) on OUR K-means cluster means of the 93 maps
#   ours_93_given/   our ../analysis.py on her 93 maps with her blank and her reference
#   ours_93_surrogate/ our ../analysis.py on her 93 maps with our 18 Oct surrogates
# The last three need the gitignored per-map cluster means from IBEX (../README.md):
#   DERIVED=../../../research/2026-10-18/raman/local-derived/derived sh run_manola.sh
# Run from anywhere. Local, CPU only, about 6 minutes.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
PIPE="$HERE/../../../from-manola/2026-10-27/pipeline/raman_paper_pipeline"
DERIVED=${DERIVED:-"$HERE/../../../research/2026-10-18/raman/local-derived/derived"}
cd "$HERE"
mkdir -p logs
python3 -I prepare_inputs.py | tee logs/prepare_inputs.log
python3 -I make_norm_blank.py | tee logs/make_norm_blank.log
python3 -I map_names.py | tee logs/map_names.log

fresh() {
    rm -rf "$1"; mkdir -p "$1"
    cp "$PIPE"/*.py "$PIPE"/spectra_manifest.csv "$1"/
}

fresh run_delivered
( cd run_delivered && RAMAN_RAW_DIR="$HERE/inputs/spectra" python3 run_stage1.py ) \
    > logs/delivered_stage1.log 2>&1 || echo "run_delivered: stage 1 failed as recorded in logs/delivered_stage1.log"

fresh run_rawblank
( cd run_rawblank && patch -s -p1 < "$HERE/patches/rawblank.diff" )
( cd run_rawblank && RAMAN_RAW_DIR="$HERE/inputs/spectra" python3 run_stage1.py ) > logs/rawblank_stage1.log 2>&1
( cd run_rawblank && python3 run_stage2.py ) > logs/rawblank_stage2.log 2>&1

fresh run_normblank
( cd run_normblank && RAMAN_RAW_DIR="$HERE/inputs/spectra_norm_blank" python3 run_stage1.py ) \
    > logs/normblank_stage1.log 2>&1 || echo "run_normblank: stage 1 failed as recorded in logs/normblank_stage1.log"

# her code unmodified with the 'Norm_' blank she delivered on 1 Nov (prepare_inputs.py)
fresh run_normdelivered
( cd run_normdelivered && RAMAN_RAW_DIR="$HERE/inputs/spectra_normdelivered" python3 run_stage1.py ) \
    > logs/normdelivered_stage1.log 2>&1
( cd run_normdelivered && python3 run_stage2.py ) > logs/normdelivered_stage2.log 2>&1

# stage 2 alone, on HER processed matrix (xlsx sheet 2) with the blank from run_rawblank
fresh run_hermatrix
python3 -I stage1_from_her_matrix.py run_rawblank/out run_hermatrix/out
( cd run_hermatrix && python3 run_stage2.py ) > logs/hermatrix_stage2.log 2>&1

# her code on our extraction, and our code on her list (needs $DERIVED)
python3 -I export_our_spectra.py "$DERIVED" | tee logs/export_our_spectra.log
fresh run_ourspectra
( cd run_ourspectra && patch -s -p1 < "$HERE/patches/rawblank.diff" )
( cd run_ourspectra && RAMAN_RAW_DIR="$HERE/inputs/spectra_ours" python3 run_stage1.py ) > logs/ourspectra_stage1.log 2>&1
( cd run_ourspectra && python3 run_stage2.py ) > logs/ourspectra_stage2.log 2>&1
python3 -I ../analysis.py --derived "$DERIVED" --out ours_93_given --include include_93.txt \
    --substrate given --blank run_rawblank/out/blank.npy \
    --reference CRC10_ENA_P7_cancer_01_Scan_LA_004_Spec_Data_1 > logs/ours_93_given.log 2>&1
python3 -I ../analysis.py --derived "$DERIVED" --out ours_93_surrogate --include include_93.txt \
    > logs/ours_93_surrogate.log 2>&1

# the .py copies are identical to the delivered package (checked in compare_manola.py); keep only out/
for d in run_delivered run_rawblank run_normblank run_normdelivered run_hermatrix run_ourspectra; do
    find "$d" -maxdepth 1 -name '*.py' -delete; rm -rf "$d/__pycache__"
done
python3 -I compare_manola.py | tee logs/compare_manola.log
python3 -I final_numbers.py
python3 -I clusters_vs_ours.py "$DERIVED" > logs/clusters_vs_ours.log
python3 -I compare_ours.py > logs/compare_ours.log
