#!/usr/bin/env python3
"""Build an SDRF for nf-core/quantms (DIA-NN, label-free DIA) from the CRC cancer-organoid
timsTOF .d runs. HeLa QC runs are excluded. Columns follow the quantms DIA template
(PXD026600.sdrf.tsv). All samples are cancer organoids (CRC-10/13/14/15) — there is no normal
proteome, so this is a single-condition quant (no protein-level cancer-vs-normal), and the
factor is the patient line so per-patient protein quant is grouped.

Usage: build_proteomics_sdrf.py <proteomics_dir> <out.sdrf.tsv>
"""
import sys, os, glob, re

pdir, out = sys.argv[1], sys.argv[2]
dfiles = sorted(glob.glob(os.path.join(pdir, "*.d")))
# Exclude HeLa QC runs, and CRC10_CORG_double (a non-standard double-injection run whose .d
# segfaults DIA-NN on load; CRC-10 still has its A/B/C triplicate).
dfiles = [d for d in dfiles
          if not os.path.basename(d).lower().startswith("hela")
          and "CORG_double" not in os.path.basename(d)]

HEADER = ["Source Name", "Characteristics[organism]", "Characteristics[organism part]",
    "Characteristics[age]", "Characteristics[strain]", "Characteristics[developmental stage]",
    "Characteristics[cell line]", "Characteristics[cell type]", "Characteristics[sex]",
    "Characteristics[disease]", "characteristics[mass]", "characteristics[spiked compound]",
    "Characteristics[biological replicate]", "Material Type", "assay name", "technology type",
    "comment[data file]", "comment[file uri]", "comment[technical replicate]",
    "comment[fraction identifier]", "comment[proteomics data acquisition method]",
    "comment[label]", "comment[instrument]", "comment[modification parameters]",
    "comment[modification parameters]", "comment[cleavage agent details]",
    "comment[dissociation method]", "comment[collision energy]",
    "comment[precursor mass tolerance]", "comment[fragment mass tolerance]",
    "factor value[phenotype]"]

def parse(bn):
    # CRC10A_Slot2-1_1_23944.d -> patient CRC-10, rep A ; CRC10_CORG_double_... -> CRC-10 rep D
    m = re.match(r"CRC0*(\d+)([A-C])?", bn)
    pat = f"CRC-{int(m.group(1)):02d}"
    if "CORG_double" in bn:
        rep = "double"
    else:
        rep = m.group(2) or "A"
    return pat, rep

rep_idx = {"A": 1, "B": 2, "C": 3, "double": 4}
rows = []
for i, d in enumerate(dfiles, 1):
    bn = os.path.basename(d)
    pat, rep = parse(bn)
    tr = rep_idx.get(rep, 1)
    rows.append([
        f"{pat}_cancerOrganoid", "Homo sapiens", "colon",
        "not available", "not available", "not available",
        "not applicable", "organoid", "not available",
        "colorectal carcinoma", "not available", "not available",
        "1", "organoid", f"run {i}", "proteomic profiling by mass spectrometry",
        bn, f"file://{d}", "1",
        "1", "NT=Data-Independent Acquisition;AC=NCIT:C161786",
        "AC=MS:1002038;NT=label free sample", "NT=timsTOF Pro;AC=MS:1003005",
        "NT=Oxidation;MT=Variable;TA=M;AC=UNIMOD:35",
        "NT=Carbamidomethyl;MT=Fixed;TA=C;AC=UNIMOD:4",
        "AC=MS:1001313;NT=Trypsin", "NT=CID;AC=MS:1000133", "not available",
        "20 ppm", "20 ppm",
        pat])

with open(out, "w") as fh:
    fh.write("\t".join(HEADER) + "\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")

print(f"{len(rows)} cancer-organoid runs -> {out}", file=sys.stderr)
for r in rows:
    print("  ", r[16], "->", r[0], file=sys.stderr)
