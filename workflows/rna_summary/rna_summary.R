#!/usr/bin/env Rscript
# Summary transcriptome analyses of the CRC organoid cohort on the 74-library
# nf-core/rnaseq 3.26.0 matrix: PCA, DE gene counts of the paired DESeq2 contrasts,
# Hallmark gene-set enrichment, per-patient pairwise comparisons, stem-cell markers.
# Writes summary tables only (no read-level data).
suppressMessages({library(edgeR); library(fgsea); library(data.table)})
set.seed(20261209)
B   <- "/encrypted/e3008/organoid"
HERE <- file.path(B, "workflows/rna_summary")
OUT <- file.path(B, "analysis/rna_summary"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
counts <- fread(file.path(B, "workflows/de/gene_counts.tsv"))
feat   <- fread(file.path(B, "workflows/de/features.tsv"))
obs    <- fread(file.path(B, "workflows/de/de_observations.csv"))
vst    <- fread(file.path(B, "analysis/rna_de/tables/processed_abundance/contrasts/all.vst.tsv"))
sym <- setNames(feat$gene_name, feat$gene_id)
obs[, lib := sub(".*_(M-[0-9]+-[0-9]+)$", "\\1", sample)]
stopifnot(nrow(obs) == 74)

## 1. PCA on variance-stabilised counts, top 500 most variable genes, all 74 libraries
vm <- as.matrix(vst[, obs$sample, with = FALSE]); rownames(vm) <- vst$gene_id
v  <- apply(vm, 1, var); top <- order(v, decreasing = TRUE)[1:500]
pc <- prcomp(t(vm[top, ]), center = TRUE, scale. = FALSE)
ve <- pc$sdev^2 / sum(pc$sdev^2)
fwrite(data.table(obs[, .(sample, lib, patient, sample_type, run)], pc$x[, 1:4]), file.path(OUT, "pca_coordinates.tsv"), sep = "\t")
fwrite(data.table(PC = 1:6, variance_explained = ve[1:6]), file.path(OUT, "pca_variance.tsv"), sep = "\t")

## 2. DE gene counts of the paired DESeq2 contrasts (nf-core/differentialabundance)
## 3. Hallmark gene-set enrichment, genes ranked by sign(log2FC) * -log10(P)
gmt <- gmtPathways(file.path(HERE, "h.all.v2026.1.Hs.symbols.gmt"))
con <- c("tissue_cancer_vs_normal", "organoid_cancer_vs_normal", "fidelity_organoid_vs_tissue")
de_n <- list(); gs <- list()
for (cn in con) {
  r <- fread(file.path(B, "analysis/rna_de/tables/differential/contrasts", paste0(cn, "_study.deseq2.results.tsv")))
  col <- if (cn == "fidelity_organoid_vs_tissue") "fidelity_grp" else if (grepl("^tissue", cn)) "tissue_grp" else "organoid_grp"
  used <- obs[get(col) != "" & !is.na(get(col))]
  de_n[[cn]] <- data.table(contrast = cn, patients = uniqueN(used$patient), libraries = nrow(used),
    tested = sum(!is.na(r$padj)), fdr05 = sum(r$padj < 0.05, na.rm = TRUE),
    fdr05_lfc1 = sum(r$padj < 0.05 & abs(r$log2FoldChange) > 1, na.rm = TRUE),
    up = sum(r$padj < 0.05 & r$log2FoldChange > 1, na.rm = TRUE),
    down = sum(r$padj < 0.05 & r$log2FoldChange < -1, na.rm = TRUE))
  r <- r[!is.na(pvalue) & !is.na(log2FoldChange)]
  r[, score := sign(log2FoldChange) * -log10(pmax(pvalue, 1e-300))]
  r[, symbol := sym[gene_id]]
  r <- r[!is.na(symbol) & symbol != ""][order(-abs(score))][!duplicated(symbol)]
  rk <- sort(setNames(r$score, r$symbol), decreasing = TRUE)
  f <- as.data.table(fgsea(gmt, rk, minSize = 15, maxSize = 500))
  f[, leadingEdge := NULL]; f[, contrast := cn]
  gs[[cn]] <- f
}
fwrite(rbindlist(de_n), file.path(OUT, "paired_deseq2_gene_counts.tsv"), sep = "\t")
fwrite(rbindlist(gs)[order(contrast, padj)], file.path(OUT, "hallmark_fgsea.tsv"), sep = "\t")

## 4. Per-patient pairwise comparisons: one library per sample type and patient,
##    edgeR exact test with a fixed biological coefficient of variation of 0.4
sel <- readLines(file.path(HERE, "per_patient_libraries.txt"))
po <- obs[lib %in% sel]; stopifnot(nrow(po) == length(sel))
cm <- as.matrix(counts[, obs$sample, with = FALSE]); rownames(cm) <- counts$gene_id
cmp <- list(c("cancerOrganoid", "normalOrganoid"), c("cancerTissue", "normalTissue"), c("cancerOrganoid", "normalTissue"))
pp <- list(); sets <- list()
for (p in sort(unique(po$patient))) for (k in cmp) {
  a <- po[patient == p & sample_type == k[1]]; b <- po[patient == p & sample_type == k[2]]
  if (nrow(a) != 1 || nrow(b) != 1) next
  y <- DGEList(counts = round(cm[, c(b$sample, a$sample)]), group = factor(c("ref", "target"), levels = c("ref", "target")))
  y <- y[rowSums(cpm(y) > 1) >= 1, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  et <- topTags(exactTest(y, dispersion = 0.4^2), n = Inf)$table
  sets[[paste(p, k[1], k[2])]] <- list(up = rownames(et)[et$FDR < 0.05 & et$logFC > 1], down = rownames(et)[et$FDR < 0.05 & et$logFC < -1])
  pp[[length(pp) + 1]] <- data.table(patient = p, target = k[1], reference = k[2], target_lib = a$lib, reference_lib = b$lib,
    target_run = a$run, reference_run = b$run, tested = nrow(et),
    de = sum(et$FDR < 0.05 & abs(et$logFC) > 1), up = sum(et$FDR < 0.05 & et$logFC > 1), down = sum(et$FDR < 0.05 & et$logFC < -1))
}
fwrite(rbindlist(pp), file.path(OUT, "per_patient_edger_counts.tsv"), sep = "\t")
# overlap of the tissue and the organoid cancer-versus-normal gene lists of each patient
jac <- function(x, y) length(intersect(x, y)) / length(union(x, y))
jj <- rbindlist(lapply(sort(unique(po$patient)), function(p) {
  ti <- sets[[paste(p, "cancerTissue", "normalTissue")]]; og <- sets[[paste(p, "cancerOrganoid", "normalOrganoid")]]
  if (is.null(ti) || is.null(og)) return(NULL)
  ta <- c(ti$up, ti$down); oa <- c(og$up, og$down)
  data.table(patient = p, tissue_de = length(ta), organoid_de = length(oa), shared = length(intersect(ta, oa)),
             shared_same_direction = length(intersect(ti$up, og$up)) + length(intersect(ti$down, og$down)),
             jaccard_all = jac(ta, oa), jaccard_up = jac(ti$up, og$up), jaccard_down = jac(ti$down, og$down)) }))
fwrite(jj, file.path(OUT, "per_patient_jaccard.tsv"), sep = "\t")

## 5. Intestinal stem-cell and Wnt-target genes: VST value of every library,
##    tests on per-patient means (one value per patient and sample type)
mk <- c("LGR5", "ASCL2", "AXIN2", "EPHB2", "CD44", "OLFM4")
ids <- sapply(mk, function(g) feat$gene_id[feat$gene_name == g][1])
long <- rbindlist(lapply(mk, function(g) data.table(obs[, .(sample, lib, patient, sample_type, run)], gene = g, vst = vm[ids[g], obs$sample])))
fwrite(long, file.path(OUT, "stem_markers_vst.tsv"), sep = "\t")
pm <- long[, .(vst = mean(vst)), by = .(gene, patient, sample_type)]
tests <- rbindlist(lapply(list(c("normalOrganoid", "normalTissue"), c("cancerOrganoid", "cancerTissue"), c("cancerOrganoid", "normalOrganoid"), c("cancerTissue", "normalTissue")), function(k)
  rbindlist(lapply(mk, function(g) { x <- pm[gene == g & sample_type == k[1]]$vst; y <- pm[gene == g & sample_type == k[2]]$vst
    data.table(gene = g, group1 = k[1], group2 = k[2], n1 = length(x), n2 = length(y), median1 = median(x), median2 = median(y),
               p = wilcox.test(x, y, exact = FALSE)$p.value) }))))
tests[, padj := p.adjust(p, "BH"), by = .(group1, group2)]
fwrite(tests, file.path(OUT, "stem_markers_tests.tsv"), sep = "\t")

writeLines(capture.output(sessionInfo()), file.path(OUT, "R_sessionInfo.log"))
cat("done\n")
