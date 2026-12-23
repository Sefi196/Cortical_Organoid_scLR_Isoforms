#!/usr/bin/env Rscript
# =============================================================================
# Fig 2 check: how many of the genes / isoforms in the merged no-MT object are
# actually detected? Per-feature total counts and number of cells with > 0.
# Slow (loads the 2.8 GB object); writes small per-feature CSVs for reuse.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(qs)
  library(data.table)
})

ROOT_DIR <- "."
OUT_DIR_F2C <- file.path(ROOT_DIR, "analysis/figures/fig2/landscape_checks")
dir.create(OUT_DIR_F2C, recursive = TRUE, showWarnings = FALSE)

obj <- qread(file.path(ROOT_DIR, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"))

feature_detection <- function(assay) {
  m <- as(LayerData(obj, assay = assay, layer = "counts"), "CsparseMatrix")
  mt <- as(t(m), "CsparseMatrix")          # features as columns -> fast per-feature counts
  data.table(feature = rownames(m), total_counts = colSums(mt), n_cells = diff(mt@p))
}

genes <- feature_detection("RNA")
isos  <- feature_detection("iso")
isos[, novel := grepl("^BambuTx", feature)]

fwrite(genes, file.path(OUT_DIR_F2C, "f2_gene_detection.csv"))
fwrite(isos,  file.path(OUT_DIR_F2C, "f2_isoform_detection.csv"))

summ <- function(d, label) {
  cat(sprintf("%s: %s total | >0 counts %s | >=1 full count %s | >=5 cells %s | >=10 counts & >=5 cells %s\n",
              label, nrow(d), sum(d$total_counts > 0), sum(d$total_counts >= 1),
              sum(d$n_cells >= 5), sum(d$total_counts >= 10 & d$n_cells >= 5)))
}
summ(genes, "genes")
summ(isos, "isoforms (all)")
summ(isos[novel == FALSE], "isoforms (known)")
summ(isos[novel == TRUE], "isoforms (novel)")
