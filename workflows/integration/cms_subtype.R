#!/usr/bin/env Rscript
# CRC Consensus Molecular Subtype (CMS) classification of every RNA-seq sample (cancer/normal,
# tissue/organoid) via CMScaller nearest-template prediction.
#
# METHODS: Gene-level counts (nf-core/rnaseq STAR+Salmon `salmon.merged.gene_counts`) were collapsed
# to gene symbols (summing counts of duplicate symbols), mapped to Entrez IDs (CMScaller::replaceGeneId),
# and classified with CMScaller (Eide et al. 2017) in RNA-seq mode (nearest-template prediction,
# 1000 permutations), giving each sample a CMS call (CMS1 immune/MSI, CMS2 canonical, CMS3 metabolic,
# CMS4 mesenchymal) or NA when prediction FDR > 0.05.
#
# Usage: cms_subtype.R <gene_counts.tsv> <out.tsv>
suppressMessages(library(CMScaller))
a <- commandArgs(trailingOnly = TRUE)
mat_file <- a[1]; out <- a[2]

x <- read.delim(mat_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("gene_id", "gene_name") %in% colnames(x)))
samp <- setdiff(colnames(x), c("gene_id", "gene_name"))
emat <- as.matrix(x[, samp]); mode(emat) <- "numeric"
sym <- x$gene_name
keep <- !is.na(sym) & sym != ""
emat <- rowsum(emat[keep, , drop = FALSE], group = sym[keep])      # sum dup symbols -> unique symbols

emat_ent <- tryCatch(replaceGeneId(emat, id.in = "symbol", id.out = "entrez"),
                     error = function(e) { message("replaceGeneId failed: ", conditionMessage(e)); NULL })
if (!is.null(emat_ent)) {
  emat_ent <- emat_ent[!is.na(rownames(emat_ent)) & rownames(emat_ent) != "NA", , drop = FALSE]
  res <- CMScaller(emat_ent, RNAseq = TRUE, FDR = 0.05, doPlot = FALSE, verbose = TRUE)
} else {
  res <- CMScaller(emat, RNAseq = TRUE, rowNames = "symbol", FDR = 0.05, doPlot = FALSE, verbose = TRUE)
}

df <- data.frame(sample = rownames(res), res, check.names = FALSE, row.names = NULL)
write.table(df, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", out, "with", nrow(df), "samples\n")
print(table(prediction = res$prediction, useNA = "ifany"))
