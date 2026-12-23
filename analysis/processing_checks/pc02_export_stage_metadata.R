#!/usr/bin/env Rscript
# =============================================================================
# pc02 (2026-12-23) - read-only export of what the code workbook's processing pages show, from the FINAL saved objects
# (nothing is re-run and no object is changed):
#   per time point (harm_iso_<stage>.with_meta*.qs, the objects Figure 1 starts from): cell, organoid, Seurat cluster, subcluster,
#   annotated cell type, UMAP before integration (umap) and after Harmony (umap.harm)
#   -> analysis/processing_checks/pc02_cells_<stage>.csv
#   isoform features with and without mitochondrial isoforms (with_meta vs no_mt objects): counts of isoforms, MT isoforms removed,
#   novel (Bambu) isoforms, genes with isoforms -> analysis/processing_checks/pc02_isoform_feature_summary.csv
# Run from the project root (~2 min): Rscript --vanilla analysis/processing_checks/pc02_export_stage_metadata.R
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(qs); library(data.table) })
ROOT <- "."
SO <- file.path(ROOT, "output/seurat_objects"); OUT <- file.path(ROOT, "analysis/processing_checks")
FINAL <- c(one_month = "one_month/harm_iso_one_month.with_meta.qs", three_month = "three_month/harm_iso_three_month.with_meta.qs",
           six_month = "six_month/harm_iso_six_month.with_meta_upadted_subclsutering.qs")
NOMT <- c(one_month = "no_mt_iso_assays/harm_iso_one_month_no_mt.qs", three_month = "no_mt_iso_assays/harm_iso_three_month_no_mt.qs",
          six_month = "no_mt_iso_assays/harm_iso_six_month_no_mt.qs")
feat <- list()
for (st in names(FINAL)) {
  o <- qread(file.path(SO, FINAL[[st]])); md <- o@meta.data
  e1 <- Embeddings(o, "umap"); e2 <- Embeddings(o, "umap.harm")
  d <- data.table(cell = colnames(o), organoid = sub("^org_", "", md$sample), seurat_cluster = as.character(md$seurat_clusters),
                  subcluster = as.character(md$seurat_clusters_subclustered), celltype = as.character(md$celltype),
                  umap1 = e1[, 1], umap2 = e1[, 2], harm1 = e2[, 1], harm2 = e2[, 2])
  out <- file.path(OUT, sprintf("pc02_cells_%s.csv", st)); stopifnot(!file.exists(out)); fwrite(d, out)
  iso_all <- rownames(o[["iso"]]); rm(o); invisible(gc())
  n <- qread(file.path(SO, NOMT[[st]])); iso_nomt <- rownames(n[["iso"]]); n_cells_nomt <- ncol(n); rm(n); invisible(gc())
  gene_of <- function(x) sub("^[^-]*-", "", x)      # iso feature names are <transcript>-<gene>
  removed <- setdiff(iso_all, iso_nomt)
  feat[[st]] <- data.table(stage = st, cells = nrow(d), cells_no_mt_object = n_cells_nomt, isoforms_before = length(iso_all),
    isoforms_after = length(iso_nomt), removed = length(removed), removed_all_MT = all(grepl("^MT-", gene_of(removed))),
    removed_genes = paste(sort(unique(gene_of(removed))), collapse = " "),
    novel_bambu_isoforms = sum(grepl("^BambuTx", iso_nomt)), genes_with_isoforms = length(unique(gene_of(iso_nomt))),
    novel_bambu_genes = sum(grepl("^(BambuGene|unstranded\\.Gene)", unique(gene_of(iso_nomt)))))
  cat(st, "done\n")
}
out <- file.path(OUT, "pc02_isoform_feature_summary.csv"); stopifnot(!file.exists(out)); fwrite(rbindlist(feat), out)
print(rbindlist(feat)[, -"removed_genes"])
