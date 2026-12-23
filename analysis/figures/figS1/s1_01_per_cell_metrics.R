#!/usr/bin/env Rscript
# =============================================================================
# Fig S1 stage 1: per-cell detection metrics from the merged no-MT object.
# Slow (loads the 2.8 GB object); run once, the plotting script reads the CSV.
#
# Per cell: genes detected (RNA assay, counts > 0), isoforms detected (iso
# assay, counts > 0; MT isoforms already removed), UMIs per assay, and the
# number of detected isoforms that are novel (BambuTx).
# Computed straight from the counts layers, not from meta.data nFeature_*,
# so it cannot be stale after the MT filtering.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(qs)
  library(data.table)
})

ROOT_DIR <- "."
OUT_DIR_S1 <- file.path(ROOT_DIR, "analysis/figures/figS1")
dir.create(OUT_DIR_S1, recursive = TRUE, showWarnings = FALSE)

obj <- qread(file.path(ROOT_DIR, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"))
message("cells: ", ncol(obj))

# counts may be split into per-sample layers (Seurat v5); stitch them per cell
assay_metrics <- function(assay) {
  lyr <- grep("^counts", Layers(obj[[assay]]), value = TRUE)
  message(assay, " counts layers: ", paste(lyr, collapse = ", "))
  rbindlist(lapply(lyr, function(l) {
    m <- as(LayerData(obj, assay = assay, layer = l), "CsparseMatrix")
    novel <- grepl("^BambuTx", rownames(m))
    data.table(
      cell     = colnames(m),
      n_umi    = colSums(m),
      n_feat   = diff(m@p),
      n_novel  = if (any(novel)) colSums(m[novel, , drop = FALSE] > 0) else NA_real_
    )
  }))
}

rna <- assay_metrics("RNA")
iso <- assay_metrics("iso")
stopifnot(!anyDuplicated(rna$cell), !anyDuplicated(iso$cell))

meta <- as.data.table(obj@meta.data, keep.rownames = "cell")[
  , .(cell, sample = orig.ident, time_point, celltype)]

out <- merge(meta, rna[, .(cell, rna_umi = n_umi, genes = n_feat)], by = "cell")
out <- merge(out, iso[, .(cell, iso_umi = n_umi, isoforms = n_feat, novel_isoforms = n_novel)], by = "cell")
stopifnot(nrow(out) == ncol(obj))

fwrite(out, file.path(OUT_DIR_S1, "s1_per_cell_metrics.csv"))
message("median genes/cell: ", median(out$genes), " | median isoforms/cell: ", median(out$isoforms))
message("written: ", file.path(OUT_DIR_S1, "s1_per_cell_metrics.csv"))
