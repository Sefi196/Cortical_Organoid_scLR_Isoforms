#!/usr/bin/env Rscript
# =============================================================================
# Fig S5 stage 2 (slow, run once): isoform pseudobulks from the merged no-MT object
#   lineage   organoid x broad group (the 9 REVISED broad groups, code/broad_celltype_groups.R, 2026-12-10; "Other" dropped),
#             >= 20 cells. The old 7-lineage version is kept as s5_pseudobulks_old_groups.rds.
#   organoid  whole organoid (all cells), used for the matching covariates
# Saved as one RDS for s5_03_lineage_tests.R.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(qs)
  library(data.table)
})

ROOT_DIR <- "."
OUT_DIR_S5 <- file.path(ROOT_DIR, "analysis/figures/figS5")
source(file.path(ROOT_DIR, "code/broad_celltype_groups.R"))
LINEAGES <- BROAD_ORDER
MIN_CELLS <- 20

obj <- qread(file.path(ROOT_DIR, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"))
counts <- LayerData(obj, assay = "iso", layer = "counts")
meta <- as.data.table(obj@meta.data, keep.rownames = "cell")[, .(cell, sample = orig.ident, lineage = broad_group(celltype), time_point)]
rm(obj); invisible(gc())
stopifnot(identical(meta$cell, colnames(counts)))

agg <- function(cells, group) {
  lv <- sort(unique(group))
  m <- counts[, cells, drop = FALSE] %*% sparseMatrix(i = seq_along(group), j = match(group, lv), x = 1,
                                                      dims = c(length(group), length(lv)))
  m <- as.matrix(m); colnames(m) <- lv; m
}

lin <- meta[lineage %in% LINEAGES]
lin[, pb := paste(sample, lineage, sep = "|")]
keep <- lin[, .N, by = pb][N >= MIN_CELLS, pb]
lin <- lin[pb %in% keep]
PB_lin <- agg(lin$cell, lin$pb)
info_lin <- unique(lin[, .(pb, sample, lineage, time_point)])[, n_cells := lin[, .N, by = pb][match(pb, lin[, .N, by = pb]$pb), N]]
info_lin <- info_lin[match(colnames(PB_lin), pb)]

PB_org <- agg(meta$cell, meta$sample)

saveRDS(list(PB_lin = PB_lin, info_lin = info_lin, PB_org = PB_org,
             n_cells_detected = tabulate(counts@i + 1L, nbins = nrow(counts)), n_cells_total = ncol(counts)),
        file.path(OUT_DIR_S5, "s5_pseudobulks.rds"))
print(info_lin[, .(pseudobulks = .N, organoids = uniqueN(sample), cells = sum(n_cells)), by = lineage])
message("saved ", file.path(OUT_DIR_S5, "s5_pseudobulks.rds"))
