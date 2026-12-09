#!/usr/bin/env Rscript
# CRC intrinsic subtype (CRIS) classification of every RNA-seq sample (cancer/normal,
# tissue/organoid) via CMScaller nearest-template prediction against the Isella 2017 CRIS templates.
#
# METHODS: Gene-level counts (nf-core/rnaseq STAR+Salmon `salmon.merged.gene_counts`) were collapsed
# to gene symbols (summing counts of duplicate symbols) and classified with CMScaller using
# `templates.CRIS` (558 genes; Isella et al. 2017) in RNA-seq mode (log2 transform, quantile
# normalization, nearest-template prediction, 1000 permutations). FDR > 0.05 is reported NA.
#
# Usage: cris_subtype.R <gene_counts.tsv> <out.tsv>
suppressMessages(library(CMScaller))
a <- commandArgs(trailingOnly = TRUE)
mat_file <- a[1]; out <- a[2]

x <- read.delim(mat_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("gene_id", "gene_name") %in% colnames(x)))
samp <- setdiff(colnames(x), c("gene_id", "gene_name"))
emat <- as.matrix(x[, samp]); mode(emat) <- "numeric"
sym <- x$gene_name
keep <- !is.na(sym) & sym != ""
emat <- rowsum(emat[keep, , drop = FALSE], group = sym[keep])

res <- CMScaller(emat, templates = CMScaller::templates.CRIS, rowNames = "symbol",
                 RNAseq = TRUE, nPerm = 1000, seed = 1, FDR = 0.05,
                 doPlot = FALSE, verbose = TRUE)

df <- data.frame(sample = rownames(res), res, check.names = FALSE, row.names = NULL)
write.table(df, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", out, "with", nrow(df), "samples\n")
print(table(prediction = res$prediction, useNA = "ifany"))
