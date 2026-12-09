"""
Configuration for the organoid Raman pipeline.

Every tunable value used anywhere in the pipeline lives here. Nothing below
this file hard-codes a number. Change a value here and re-run; do not edit
the analysis modules.
"""
import os
import numpy as np

# ---------------------------------------------------------------- paths ----
# RAW_DIR is the ONLY path you must set: the folder holding the organoid
# cluster-average spectra, the substrate blank and the dish-free reference.
# Everything else resolves relative to this file, so the package runs from
# wherever you put it.
HERE = os.path.dirname(os.path.abspath(__file__))

RAW_DIR = os.environ.get('RAMAN_RAW_DIR', os.path.join(HERE, 'spectra')) + os.sep
OUT_DIR = os.path.join(HERE, 'out') + os.sep
MANIFEST = os.path.join(HERE, 'spectra_manifest.csv')

# Set to 0 unless your filenames carry a prefix that is not part of the
# spectrum name. The delivered set has an 8-character hash plus a hyphen.
FILENAME_PREFIX_LEN = int(os.environ.get('RAMAN_PREFIX_LEN', 9))

# ------------------------------------------------- input data assumption ----
# IMPORTANT. The spectra this pipeline reads have ALREADY been processed on
# the instrument, in WITec Project 7:
#     cosmic-ray removal -> Shape (rolling-circle) background subtraction at a
#     shape size of 140 detector data points -> normalisation to unit total
#     intensity.
# They are therefore on a near-zero floor with values of order 1e-3, NOT raw
# detector counts of order 500. Pointing this pipeline at raw 'Spec.Data_1'
# exports will silently give different numbers, so the loader checks for it.
# Raise this limit only if you know your spectra legitimately carry an offset.
MAX_ACCEPTABLE_OFFSET = 10.0  # intensity FLOOR above which input is called raw

# -------------------------------------------------------- common x grid ----
# Uniform 2 cm-1 grid. Finer than the native spacing (3.7-4.4 cm-1), so
# interpolation onto it loses nothing.
GRID_START, GRID_STOP, GRID_STEP = 350.0, 1852.0, 2.0
GRID = np.arange(GRID_START, GRID_STOP, GRID_STEP)

# ------------------------------------------------------- preprocessing ----
SG_WINDOW = 7          # Savitzky-Golay window, in grid points
SG_ORDER = 3           # Savitzky-Golay polynomial order
BASELINE_DEGREE = 5    # iterative polynomial baseline, degree
BASELINE_ITERATIONS = 30

# --------------------------------------------------------- calibration ----
# Literature polystyrene line positions (cm-1) and the windows used to fit
# them in the substrate blank.
PS_LITERATURE = [620.4, 795.8, 1001.4, 1031.8, 1154.5, 1450.2, 1602.3]
PS_FIT_WINDOWS = [(620, 604, 638), (795, 778, 814), (1001, 986, 1016),
                  (1032, 1018, 1048), (1155, 1138, 1172), (1450, 1430, 1470),
                  (1602, 1594, 1618)]
PS_CALIBRATION_MAX_RMS = 1.0   # accept the blank calibration below this, cm-1

# Resonance-enhanced cytochrome c bands used to align every spectrum.
# Phenylalanine is NOT usable here: 1001.4 and 1031.8 polystyrene lines sit on
# top of it, so its apparent position moves with the substrate burden.
CYT_ANCHOR_LOW = dict(target=748.30, guess=748, tol=6, lo=733, hi=766)
CYT_ANCHOR_HIGH = dict(target=1127.53, guess=1127, tol=8, lo=1110, hi=1146)
ANCHOR_MIN_SN = 3.0    # below this the alignment is called unreliable

# Band held OUT of the calibration, used only to test it. Agreement among
# replicates measures precision; only a held-out band tests accuracy.
VALIDATION_BAND = dict(name='phenylalanine ring breathing', expected=1003.0,
                       guess=1003, tol=6, lo=990, hi=1016)

# --------------------------------------------------- reference spectra ----
# Substrate-free organoid spectrum, the shape target for the dish correction.
REFERENCE_GLOB = '*CRC10_ENA_P7_cancer-01--Scan_LA--004*'
# Substrate blank. The 'Norm_' export is used because the blank must be on the
# same processing footing as the spectra.
BLANK_GLOB = '*bckgr-petri_dish-hbss-bottom--Spectrum--007*'

# --------------------------------------------- substrate (dish) removal ----
# Amount of blank subtracted is scanned over this range and the value
# maximising the shape correlation with the substrate-free reference is kept.
# Do NOT scale on a single polystyrene line: amounts implied by different
# lines of the same blank disagree by more than an order of magnitude,
# because 1450 sits under the CH2 band, 795.8 under DNA O-P-O, and
# 1001.4/1031.8 under phenylalanine.
DISH_SCAN = np.arange(0.0, 0.501, 0.004)

# Substrate-derived features removed after the subtraction. Both were shown to
# be substrate-derived on four independent grounds: they co-vary with dish
# burden at a fixed ratio to each other, they are absent from the standard
# band tables, they appear alongside the polystyrene lines in the component
# structure of uncorrected data, and they are confined to one acquisition
# configuration.
SUBSTRATE_FEATURES = [(414, 398, 430), (892, 876, 912)]
SUBSTRATE_FEATURE_MIN_SN = 2.5

# ------------------------------------------------------------ decisions ----
# CRC13-cancer-ena-P6-2ndwell--Scan_LA--024 was removed at an earlier stage as
# a group-mean outlier, then reinstated with the batch of substrate-carrying
# spectra. It is currently IN. This is a judgement, not a rule, which is why
# it is a switch rather than buried logic. Setting it False changes the PCA,
# the band table and all figures.
INCLUDE_024 = True
SPECTRUM_024 = 'CRC13-cancer-ena-P6-2ndwell--Scan_LA--024'

LINES = ['CRC10', 'CRC13', 'CRC14', 'CRC15']

# ============================================================== STAGE TWO ====

# ---------------------------------------------------------------- PCA ----
# Two non-biological directions are removed as FIXED axes before the
# decomposition, rather than being left for the algorithm to discover:
#   (a) the polynomial subspace up to this degree - residual baseline
#       curvature, which otherwise dominated the first component;
#   (b) the substrate blank, reduced to a unit vector.
PCA_POLY_DEGREE = 5
PCA_VARIANCE_TARGET = 95.0     # retain components up to this cumulative %
PCA_MAX_COMPONENTS_REPORTED = 10
# A component whose |Spearman rho| with the per-spectrum substrate amount
# exceeds this is treated as substrate-associated and not used to pick the
# per-line discriminating axes.
PCA_MAX_DISH_RHO = 0.25
PCA_PICK_FROM_FIRST = 12       # search this many components when picking

# Component rotation was tested and REJECTED: a single unrotated component
# gives the same effect size and p value, the angle is fitted on the same
# spectra used to measure the separation, and where group covariances differ
# the rotation reflects one group's shape rather than a difference between
# two. Kept here as a record of the decision.
PCA_ROTATE = False

# ------------------------------------------------------- Voigt fitting ----
# Window edges sit at local minima of the cohort mean spectrum, NOT at round
# wavenumbers: an edge on a band flank forces the baseline to tilt and biases
# every height in the window.
#
# Components are literature-assigned only. No component is added at a maximum
# found in the data alone. Flanking bands that overlap a window are included
# even when they are not of interest, because otherwise the baseline absorbs
# them.
#
# Each entry: (centre, centre_tolerance, (gauss_min, gauss_max), assignment)
VOIGT_WINDOWS = [
    ("500-586", 500, 586, [
        (522, 12, (6, 30), 'S-S gauche-gauche-gauche'),
        (545, 12, (6, 30), 'S-S gauche-gauche-trans'),
        (578, 12, (6, 32), 'tryptophan ring deformation')]),
    ("586-656", 586, 656, [
        (602, 10, (6, 32), 'cholesterol / phospholipid'),
        (643, 8, (5, 24), 'tyrosine ring')]),
    ("656-708", 656, 708, [
        (672, 8, (5, 26), 'C-S / guanine'),
        (686, 8, (5, 26), 'guanine ring'),
        (698, 8, (5, 26), 'C-S / cholesterol')]),
    ("708-772", 708, 772, [
        (718, 8, (4, 22), 'choline / phospholipid'),
        (748, 6, (4, 20), 'cytochrome c')]),
    ("772-840", 772, 840, [
        (784, 8, (4, 24), 'DNA O-P-O sym'),
        (824, 8, (4, 24), 'DNA O-P-O asym'),
        (834, 8, (4, 22), 'tyrosine / DNA backbone')]),
    ("840-892", 840, 892, [
        (854, 8, (4, 24), 'proline / tyrosine ring'),
        (878, 8, (4, 22), 'hydroxyproline / tryptophan')]),
    ("892-1022", 892, 1022, [
        (904, 8, (4, 24), 'C-C skeletal'),
        (924, 8, (4, 24), 'C-C proline ring'),
        (938, 8, (4, 24), 'C-C backbone alpha-helix'),
        (966, 8, (4, 26), 'C-C / polysaccharide'),
        (980, 8, (4, 24), 'C-C beta-sheet'),
        (1003, 5, (4, 16), 'phenylalanine ring breathing')]),
    ("1022-1112", 1022, 1112, [
        (1031, 6, (4, 20), 'phenylalanine C-H in-plane'),
        (1044, 8, (4, 22), 'C-N / C-O'),
        (1065, 8, (4, 26), 'C-C skeletal, lipid'),
        (1088, 8, (4, 28), 'DNA PO2 sym')]),
    ("1112-1184", 1112, 1184, [
        (1128, 6, (4, 22), 'cytochrome c'),
        (1155, 8, (4, 24), 'C-C / C-N'),
        (1172, 8, (4, 22), 'tyrosine')]),
    # Amide III is decomposed into four components, not treated as one band.
    ("1184-1278", 1184, 1278, [
        (1210, 10, (5, 28), 'phenylalanine / tryptophan C-C6H5'),
        (1230, 10, (6, 32), 'Amide III beta-sheet'),
        (1250, 10, (6, 32), 'Amide III random coil'),
        (1265, 10, (6, 30), 'Amide III alpha-helix')]),
    ("1278-1380", 1278, 1380, [
        (1302, 8, (4, 26), 'CH2 twist, lipid'),
        (1314, 8, (4, 24), 'cytochrome c'),
        (1337, 8, (4, 26), 'adenine / guanine')]),
    # The CH region is fitted as three separate components. 1460 moves
    # opposite to its neighbours in one line, which a combined treatment
    # would hide.
    ("1380-1508", 1380, 1508, [
        (1420, 8, (4, 24), 'CH deformation'),
        (1440, 6, (4, 22), 'CH2 deformation, lipid'),
        (1450, 6, (4, 22), 'CH2 / CH3 deformation, protein'),
        (1460, 6, (4, 22), 'CH3 deformation'),
        (1483, 10, (5, 28), 'guanine / adenine')]),
    ("1508-1600", 1508, 1600, [
        (1552, 10, (4, 28), 'tryptophan / Amide II'),
        (1586, 6, (4, 24), 'cytochrome c')]),
    # Amide I decomposed into alpha-helix, beta-sheet and random coil, with
    # the water band at 1640 included in every fit and constrained broad.
    ("1600-1742", 1600, 1742, [
        (1610, 8, (4, 24), 'tyrosine / tryptophan ring'),
        (1620, 8, (5, 26), 'tryptophan ring'),
        (1640, 8, (25, 48), 'water'),
        (1654, 6, (6, 26), 'Amide I alpha-helix'),
        (1668, 8, (6, 26), 'Amide I beta-sheet'),
        (1689, 10, (6, 30), 'Amide I random coil'),
        (1726, 12, (5, 32), 'ester C=O, lower')]),
]

# Bands reported as AREA rather than height: secondary-structure fractions
# are compared by area. Everything else is the Voigt height above the fitted
# local baseline.
VOIGT_AREA_BANDS = {1640, 1654, 1668, 1689}

VOIGT_LORENTZ_MAX = 30.0       # upper bound on the Lorentzian FWHM
VOIGT_MAXFEV = 20000
VOIGT_DETECTION_SN = 3.0       # component counts as detected above this
VOIGT_MIN_DETECTION_PERCENT = 50.0   # below this a band is not reportable

# The baseline in each window. A straight line with free intercept and slope
# NESTS both alternatives (flat is slope zero; none is both zero), so it can
# never genuinely fit worse. This ran as 'linear' everywhere.
VOIGT_BASELINE = 'linear'      # 'linear' | 'flat' | 'none'

# ---------------------------------------------------------- statistics ----
FDR_Q = 0.10                   # Benjamini-Hochberg threshold
