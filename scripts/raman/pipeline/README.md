# Organoid Raman pipeline

Analysis code for the patient-derived colorectal organoid Raman dataset:
94 organoid cluster-average spectra, four lines, cancer versus normal.

Two scripts run the whole thing:

```bash
export RAMAN_RAW_DIR=/path/to/spectra     # the only path you must set
python3 run_stage1.py                     #  ~8 seconds
python3 run_stage2.py                     #  ~2 minutes
```

Both write to `out/`. Everything else resolves relative to this folder, so
the package runs from wherever you put it.

Requires Python 3.9+, numpy, scipy and matplotlib. Nothing else.

## What it takes as input

**One organoid cluster-average spectrum per organoid**, as two columns —
wavenumber and intensity — already processed on the instrument in WITec
Project 7: cosmic-ray removal, Shape (rolling-circle) background subtraction
at shape size 140, normalisation to unit total intensity.

Those spectra therefore sit on a floor of zero with values of order 10⁻³,
not on a raw detector offset of several hundred counts. That is not visible
from the filename, so `calibrate.check_already_processed` tests every file
and refuses raw `Spec.Data_1` exports with an explanatory message. Without
that guard, pointing the pipeline at raw exports would silently give
different numbers.

Two reference measurements must be in the same folder: the **polystyrene
dish blank** (`bckgr-petri_dish-hbss-bottom--Spectrum--007`, the `Norm_`
export) and the **substrate-free organoid reference**
(`CRC10_ENA_P7_cancer-01--Scan_LA--004`). Both globs are in `config.py`.

## The files

| file | what it does |
|---|---|
| `config.py` | every tunable value in the pipeline. Nothing else hard-codes a number. |
| `spectra_manifest.csv` | the explicit list of spectra and the inclusion decisions |
| `core.py` | Voigt profile via the Faddeeva function, single-peak fitting, iterative polynomial baseline |
| `calibrate.py` | blank calibration against literature polystyrene, per-spectrum cytochrome alignment, held-out validation |
| `preprocess.py` | the five-step chain and the acquisition-group fingerprint |
| `substrate.py` | the shape-match scan, substrate-feature removal, the two validations |
| `run_stage1.py` | runs the above, writes the processed matrix and the log |
| `stats.py` | Cliff's delta, Mann–Whitney, Benjamini–Hochberg, Kruskal–Wallis, Spearman, gap-to-scatter, the session-confound check, the p-value floor |
| `pca.py` | the two deflations, decomposition, component table, per-line component selection |
| `voigt.py` | the fitting loop, detection rates, per-window residuals (windows are in `config.py`) |
| `figures.py` | the four manuscript PDFs and the fit panels |
| `run_stage2.py` | runs the above, writes the tables and figures |

## What comes out (`out/`)

**Stage one:** `spectra_matrix.npy` (94 × 751), `spectra_names.json`,
`spectra_meta.json`, `processing_log.csv`, `blank.npy`.

**Stage two:** `Table1_PCA.csv`, `voigt_band_table.csv`, `FigA_scree.pdf`,
`FigB_loadings.pdf`, `FigC_mean_spectra.pdf`, `FigD_scores.pdf`,
`fitpanels_<line>.pdf`.

## What it does, and why

**Calibration.** The substrate blank is calibrated against published
polystyrene line positions, accepted below 1 cm⁻¹ rms. Every spectrum is
then aligned on the two resonance-enhanced cytochrome *c* bands at 748 and
1128 cm⁻¹. Phenylalanine cannot be used for this: the polystyrene lines at
1001.4 and 1031.8 cm⁻¹ sit on top of it, so its apparent position moves with
the substrate burden. A band held out of the calibration tests it, because
agreement among replicates measures precision and only a held-out band tests
accuracy.

**Preprocessing**, identical for every spectrum: align, interpolate onto a
uniform 2 cm⁻¹ grid over 350–1850, Savitzky–Golay (7, 3), iterative
degree-5 polynomial baseline, normalise to unit area. Not vector
normalisation.

**Substrate correction.** The amount of blank to subtract is not read off
any single polystyrene line — amounts implied by different lines of the same
blank disagree by more than an order of magnitude, because 1450 sits under
the CH₂ band, 795.8 under DNA O–P–O, and 1001.4/1031.8 under phenylalanine.
Instead the amount is scanned and the value best restoring the shape of the
substrate-free reference is kept. Two validations run every time: the shape
correlation must improve for every spectrum, and a band held out of the
comparison must converge rather than collapse.

**PCA** with two fixed deflations applied before the decomposition rather
than left for the algorithm to discover: the degree-5 polynomial subspace
(residual baseline curvature, which otherwise dominated the first component)
and the substrate blank as a unit vector, whose projection becomes a
per-spectrum substrate amount reported against every component.

**Voigt fitting** in 14 windows whose edges sit at local minima of the
cohort mean spectrum, not at round wavenumbers. Only literature-assigned
components; flanking bands included even when not of interest; Amide I and
Amide III decomposed; the water band at 1640 in every fit. Heights are
measured from the fitted local baseline, Amide I as areas.

## Things the code states rather than leaves implicit

**P-value floors.** With three spectra against four the smallest attainable
two-sided Mann–Whitney p is 0.057 — no result can reach 0.05 however large
the real effect. `stats.smallest_attainable_p` returns the floor for any
pair of group sizes so it can be reported rather than implied.

**Selection bias.** The per-line discriminating components are chosen using
the same spectra that then measure the separation.
`pca.pick_discriminating_components` says so; statistics on those components
are descriptive, not inferential.

**Rotation was rejected.** `PCA_ROTATE` records the decision and the
reasons, and is not a live option: a single unrotated component gives the
same effect size and p value, and the rotation angle would be fitted on the
same spectra used to measure the separation.

**Three windows exceed the 5% residual guideline** (500–586, 586–656,
840–892) and each run flags them, so a reader is not left to notice it.

**Two calibration lines are fitted with zero degrees of freedom.** At the
native spacing the windows for the polystyrene lines at 1001 and 1602 cm⁻¹
hold six points for six free parameters, so the fit is exactly determined
and has no residual by which to judge it; 620 and 1032 have seven. These
were used in the published calibration and are reproduced unchanged, but
every one prints a note.

**One spectrum was exported without the instrument normalisation.**
`CRC15-P7-cancer--Scan_LA--028` has a channel sum of 1.76 × 10⁴ instead of
about 1. It is accepted with a note, because the pipeline normalises to unit
area; the published result is unaffected.

## The manifest is data, not logic

Several inclusion decisions were judgements no rule reproduces, so they live
in `spectra_manifest.csv` with a reason in the `note` column. Of 95 organoid
spectra: **94 included**; **one excluded** —
`Full_org-CRC14-cancer--Scan_LA--001`, weak cytochrome anchor (S/N 2.4 at
1127 cm⁻¹, below the threshold of 3), so its alignment is unreliable; and
`CRC13-cancer-ena-P6-2ndwell--Scan_LA--024`, removed earlier as a group-mean
outlier and later reinstated, is currently **in**. Set `INCLUDE_024 = False`
to drop it — that changes the PCA, the band table and all figures.

## Verification

Run against the delivered spectra, every output matches the published one
exactly:

| output | result |
|---|---|
| processed matrix | identical, maximum absolute difference 0 |
| processing log | 470 of 470 cells |
| `Table1_PCA.csv` | 170 of 170 cells |
| Voigt band table | 2548 of 2548 cells |

## Scope

This package covers the analysis from the organoid cluster-average spectra
onward — the pipeline the paper used. Turning raw hyperspectral maps into
those cluster averages was done on the instrument, and the separate Python
work reproducing that step is **not** included here: its band values differ
from WITec's in the 1400–1750 cm⁻¹ region, so the two routes are not
interchangeable and should not be mixed in one analysis.
