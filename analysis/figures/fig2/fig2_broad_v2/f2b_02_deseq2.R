#!/usr/bin/env Rscript
# =============================================================================
# Fig 2F input, REVISED broad groups (reviewer response, 2026-12-09): pseudobulk DESeq2 DGE (RNA) and DTE (iso) for all 36 pairwise
# contrasts of the 9 broad groups (code/broad_celltype_groups.R). Same rules as code/DGE_DTE_deseq2.R (old 7-group run,
# output/DE_lineage_no_mt): organoid x group pseudobulks with >= 50 cells; >= 2 pseudobulks per side or the contrast is skipped;
# counts rounded after aggregation; features with >= 10 counts in >= 3 pseudobulks; design ~ lineage (the group); results for A vs B
# (positive log2FC = higher in A), alpha 0.05.
# Input: output/DE_broad_v2_no_mt/pseudobulk_cache.rds (f2b_01_markers_and_pseudobulk.R). No Seurat object needed.
# Output: output/DE_broad_v2_no_mt/<A>_vs_<B>/{RNA,iso}_{full,sig}_results.csv + {RNA,iso}_sample_metadata.csv (same names and columns
#         as DE_lineage_no_mt), contrast_summary.csv, {RNA,iso}_pseudobulk_all.csv.gz (all organoid x group pseudobulks, >= 50 cells).
# Resumable: contrasts with both full-results files are skipped. Run from the project root (~1-1.5 h, single core):
#   Rscript analysis/figures/fig2/fig2_broad_v2/f2b_02_deseq2.R
# =============================================================================
suppressPackageStartupMessages({ library(DESeq2); library(data.table) })
ROOT <- getwd(); DE_DIR_F2B <- file.path(ROOT, "output/DE_broad_v2_no_mt")
source(file.path(ROOT, "code/broad_celltype_groups.R"))
t0 <- Sys.time(); tick <- function(msg) message(sprintf("[%5.1f min] %s", as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

PB <- readRDS(file.path(DE_DIR_F2B, "pseudobulk_cache.rds"))
stopifnot(identical(PB$groups, BROAD_ORDER))
MIN_CELLS <- 50
meta <- PB$meta[n_cells >= MIN_CELLS]
cat("pseudobulks with >=", MIN_CELLS, "cells per group:\n"); print(meta[, .N, by = group][match(BROAD_ORDER, group)])
for (a in c("RNA", "iso")) {
  f <- file.path(DE_DIR_F2B, paste0(a, "_pseudobulk_all.csv.gz"))
  if (!file.exists(f)) fwrite(as.data.table(PB[[tolower(a)]][, meta$pb], keep.rownames = "feature"), f)
}

run_one <- function(assay, A, B, out_dir) {
  cm <- meta[group %in% c(A, B)]
  nA <- sum(cm$group == A); nB <- sum(cm$group == B)
  if (nA < 2 || nB < 2) { message("  skip ", assay, ": too few pseudobulks (", A, " ", nA, ", ", B, " ", nB, ")"); return(NULL) }
  cd <- data.frame(sample_id = cm$pb, organoid = cm$sample, lineage = factor(cm$group, levels = c(B, A)), n_cells = cm$n_cells,
                   row.names = cm$pb)
  cnt <- round(PB[[tolower(assay)]][, cm$pb, drop = FALSE]); storage.mode(cnt) <- "integer"
  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = cd, design = ~ lineage)
  dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.table(as.data.frame(results(dds, contrast = c("lineage", A, B), alpha = 0.05)), keep.rownames = "feature")
  res[, `:=`(assay = assay, condition_1 = A, condition_2 = B)]; setorder(res, padj, na.last = TRUE)
  fwrite(res, file.path(out_dir, paste0(assay, "_full_results.csv")))
  fwrite(res[!is.na(padj) & padj < 0.05], file.path(out_dir, paste0(assay, "_sig_results.csv")))
  fwrite(cd, file.path(out_dir, paste0(assay, "_sample_metadata.csv")))
  res
}

contrasts <- t(combn(BROAD_ORDER, 2))
summ <- list()
for (k in seq_len(nrow(contrasts))) {
  A <- contrasts[k, 1]; B <- contrasts[k, 2]; ct <- paste0(A, "_vs_", B)
  out_dir <- file.path(DE_DIR_F2B, ct); dir.create(out_dir, showWarnings = FALSE)
  done <- all(file.exists(file.path(out_dir, c("RNA_full_results.csv", "iso_full_results.csv"))))
  if (done) { g <- fread(file.path(out_dir, "RNA_full_results.csv")); i <- fread(file.path(out_dir, "iso_full_results.csv")); tick(paste("already done:", ct)) }
  else { tick(paste0("contrast ", k, "/", nrow(contrasts), ": ", ct)); g <- run_one("RNA", A, B, out_dir); i <- run_one("iso", A, B, out_dir) }
  cm <- meta[group %in% c(A, B)]
  summ[[ct]] <- data.table(contrast = ct, A = A, B = B,
    pseudobulks_A = sum(cm$group == A), pseudobulks_B = sum(cm$group == B),
    cells_A = sum(cm[group == A, n_cells]), cells_B = sum(cm[group == B, n_cells]),
    genes_tested = if (is.null(g)) NA_integer_ else sum(!is.na(g$padj)), DGE = if (is.null(g)) NA_integer_ else sum(g$padj < 0.05, na.rm = TRUE),
    isoforms_tested = if (is.null(i)) NA_integer_ else sum(!is.na(i$padj)), DTE = if (is.null(i)) NA_integer_ else sum(i$padj < 0.05, na.rm = TRUE))
  fwrite(rbindlist(summ), file.path(DE_DIR_F2B, "contrast_summary.csv"))
}
print(rbindlist(summ))
tick("all contrasts done")
