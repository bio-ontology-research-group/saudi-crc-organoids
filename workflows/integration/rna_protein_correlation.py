#!/usr/bin/env python3
"""RNA <-> protein concordance for the CRC cancer-organoid lines that have both modalities
(CRC-10/13/14/15). Per patient line: average RNA TPM across that line's cancer-organoid
samples, average protein-group abundance across its A/B/C replicates, match by gene symbol,
and report Spearman rho across shared quantified genes. Pure stdlib (Spearman is rank-based).

Usage: rna_protein_correlation.py <rna_gene_tpm.tsv> <diann_pg_matrix.tsv> <out.tsv>
"""
import sys, re, math
from collections import defaultdict

rna_path, prot_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
PATIENTS = ["CRC-10", "CRC-13", "CRC-14", "CRC-15"]

def spearman(xs, ys):
    n = len(xs)
    if n < 10: return None
    def rank(v):
        order = sorted(range(n), key=lambda i: v[i])
        r = [0.0]*n; i = 0
        while i < n:
            j = i
            while j+1 < n and v[order[j+1]] == v[order[i]]: j += 1
            avg = (i+j)/2.0 + 1.0
            for k in range(i, j+1): r[order[k]] = avg
            i = j+1
        return r
    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx)/n, sum(ry)/n
    num = sum((rx[i]-mx)*(ry[i]-my) for i in range(n))
    dx = math.sqrt(sum((rx[i]-mx)**2 for i in range(n)))
    dy = math.sqrt(sum((ry[i]-my)**2 for i in range(n)))
    return num/(dx*dy) if dx and dy else None

# --- RNA: gene_name -> per-patient mean TPM over cancerOrganoid samples ---
with open(rna_path) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    # columns: gene_id, gene_name, <samples...>
    samp_cols = {i: hdr[i] for i in range(2, len(hdr))}
    pat_cols = {p: [i for i, s in samp_cols.items()
                    if s.startswith(p + "_cancerOrganoid")] for p in PATIENTS}
    rna = {p: {} for p in PATIENTS}      # patient -> gene -> mean TPM
    for line in fh:
        f = line.rstrip("\n").split("\t")
        gene = f[1]
        for p in PATIENTS:
            cols = pat_cols[p]
            if not cols: continue
            vals = [float(f[i]) for i in cols if f[i] not in ("", "NA")]
            if vals: rna[p][gene] = sum(vals)/len(vals)

# --- Protein: Genes -> per-patient mean abundance over A/B/C ---
with open(prot_path) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    genes_col = hdr.index("Genes")
    scols = {i: hdr[i] for i in range(genes_col+1, len(hdr))}
    def pat_of(s):
        m = re.match(r"CRC0*(\d+)", s)
        return f"CRC-{int(m.group(1)):02d}" if m else None
    pcols = defaultdict(list)
    for i, s in scols.items():
        p = pat_of(s.split("_")[0])
        if p in PATIENTS: pcols[p].append(i)
    prot = {p: {} for p in PATIENTS}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        g = f[genes_col].split(";")[0].strip()
        if not g: continue
        for p in PATIENTS:
            vals = [float(f[i]) for i in pcols[p] if i < len(f) and f[i] not in ("", "NA")]
            if vals: prot[p][g] = prot[p].get(g, 0.0) + sum(vals)/len(vals)

# --- correlate per patient ---
rows = [("patient", "n_shared_genes", "spearman_rho")]
for p in PATIENTS:
    shared = sorted(set(rna[p]) & set(prot[p]))
    shared = [g for g in shared if rna[p][g] > 0 and prot[p][g] > 0]
    xs = [math.log2(rna[p][g]+1) for g in shared]
    ys = [math.log2(prot[p][g]+1) for g in shared]
    rho = spearman(xs, ys)
    rows.append((p, str(len(shared)), f"{rho:.4f}" if rho is not None else "NA"))

with open(out_path, "w") as fh:
    for r in rows: fh.write("\t".join(r) + "\n")
for r in rows: print("\t".join(r), file=sys.stderr)
