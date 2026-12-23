#!/usr/bin/env Rscript
# pc01c (2026-12-23) - read-only: the final 6-month object (harm_iso_six_month.with_meta_upadted_subclsutering.qs, 04-08) is saved by
# assign_cell_types_6_month.qmd from a variable `obj` the notebook never creates. Compare it with the candidate sources:
# harm_iso_six_month_old_subclusters.qs (isoform assay, 02-04) and new_subclsutering_harm_six_month.qs (third-pass subclusters, 04-02).
# Output: analysis/processing_checks/pc01c_six_month_final_object.txt. Run from the project root (~1 min).
suppressPackageStartupMessages({ library(Seurat); library(qs) })
SO <- "output/seurat_objects/six_month"
OUT <- "analysis/processing_checks/pc01c_six_month_final_object.txt"
stopifnot(!file.exists(OUT)); sink(OUT, split = TRUE)
F <- qread(file.path(SO, "harm_iso_six_month.with_meta_upadted_subclsutering.qs"))
for (cand in c("harm_iso_six_month_old_subclusters.qs", "harm_iso_six_month.with_meta_old_subclusters.qs", "new_subclsutering_harm_six_month.qs")) {
  C <- qread(file.path(SO, cand)); cat("\n==== final vs", cand, "====\n")
  cat("cells same order:", identical(colnames(F), colnames(C)), "| assays:", paste(Assays(C), collapse = ","), "\n")
  for (a in intersect(Assays(F), Assays(C))) {
    s <- function(o) { x <- o[[a]]; sum(sapply(grep("^counts", Layers(x), value = TRUE), function(l) sum(LayerData(x, layer = l)))) }
    cat(sprintf("  %s counts equal: %s\n", a, isTRUE(all.equal(s(F), s(C)))))
  }
  for (r in intersect(Reductions(F), Reductions(C)))
    cat(sprintf("  %s embedding identical: %s\n", r, isTRUE(all.equal(Embeddings(F, r), Embeddings(C, r)[colnames(F), ], check.attributes = FALSE))))
  cat("  metadata only in final:", paste(setdiff(names(F@meta.data), names(C@meta.data)), collapse = ", "), "\n")
  cat("  metadata only in candidate:", paste(setdiff(names(C@meta.data), names(F@meta.data)), collapse = ", "), "\n")
  sh <- intersect(names(F@meta.data), names(C@meta.data))
  cat("  shared columns that differ:", paste(Filter(function(cl) !identical(as.character(F@meta.data[[cl]]), as.character(C@meta.data[colnames(F), cl])), sh), collapse = ", "), "\n")
  rm(C); invisible(gc())
}
sink()
