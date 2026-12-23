#!/usr/bin/env Rscript
# =============================================================================
# pc01 (2026-12-23) - two saved objects in the processing chain have no script that writes them. This compares each with the object
# it was made from, to record exactly what was added (for the code workbook's processing pages). Read-only: nothing is overwritten.
#   1. output/seurat_objects/{one,three}_month/harm_iso_<stage>.with_meta.qs  (2026-02-04)
#      vs harm_iso_<stage>.qs (add_iso_assay notebook, 01-29/01-31) and harm_<stage>.qs (annotation notebook, 02-04)
#   2. output/seurat_objects/merged_all_stages/merged_all_broad_inter.qs (2026-04-10)
#      vs merged_rna_iso_all_stages_updated_subclusters.qs (merge notebook, 04-02) and the lineage / broad maps in setup.r
# Output: analysis/processing_checks/pc01_check_unscripted_objects.txt
# Run from the project root (~20 min, reads ~16 GB): Rscript --vanilla analysis/processing_checks/pc01_check_unscripted_objects.R
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(qs); library(Matrix) })
ROOT <- "."
SO <- file.path(ROOT, "output/seurat_objects")
OUT <- file.path(ROOT, "analysis/processing_checks/pc01_check_unscripted_objects.txt")
sink(OUT, split = TRUE)
cat("pc01 run", format(Sys.time()), "\n")

summ <- function(o) list(cells = colnames(o), md = o@meta.data, assays = Assays(o), reductions = Reductions(o),
  dims = sapply(Assays(o), function(a) paste(dim(o[[a]]), collapse = " x ")),
  sums = sapply(Assays(o), function(a) { x <- o[[a]]; ls <- grep("^counts", Layers(x), value = TRUE)
                                          sum(sapply(ls, function(l) sum(LayerData(x, layer = l)))) }),
  emb = lapply(setNames(Reductions(o), Reductions(o)), function(r) Embeddings(o, r)))
rd <- function(p) { t0 <- Sys.time(); o <- qread(p); s <- summ(o); rm(o); invisible(gc())
  cat(sprintf("  read %s (%.1f min)\n", basename(p), as.numeric(difftime(Sys.time(), t0, units = "mins")))); s }

compare <- function(A, B, la, lb) {
  cat(sprintf("  cells: %s %d | %s %d | same set %s | same order %s\n", la, length(A$cells), lb, length(B$cells),
              setequal(A$cells, B$cells), identical(A$cells, B$cells)))
  cat("  assays:", la, paste(A$assays, collapse = ","), "|", lb, paste(B$assays, collapse = ","), "\n")
  for (a in intersect(A$assays, B$assays))
    cat(sprintf("    %s: dims %s vs %s; count sums %.0f vs %.0f; equal %s\n", a, A$dims[a], B$dims[a], A$sums[a], B$sums[a],
                isTRUE(all.equal(A$sums[a], B$sums[a]))))
  cat("  reductions:", la, paste(A$reductions, collapse = ","), "|", lb, paste(B$reductions, collapse = ","), "\n")
  for (r in intersect(A$reductions, B$reductions)) {
    common <- intersect(rownames(A$emb[[r]]), rownames(B$emb[[r]]))
    cat(sprintf("    %s: identical embedding %s\n", r, isTRUE(all.equal(A$emb[[r]][common, ], B$emb[[r]][common, ], check.attributes = FALSE))))
  }
  added <- setdiff(names(B$md), names(A$md)); dropped <- setdiff(names(A$md), names(B$md))
  cat("  metadata columns added in", lb, ":", if (length(added)) paste(added, collapse = ", ") else "none", "\n")
  cat("  metadata columns dropped:", if (length(dropped)) paste(dropped, collapse = ", ") else "none", "\n")
  common <- intersect(A$cells, B$cells)
  chg <- Filter(function(cl) !identical(as.character(A$md[common, cl]), as.character(B$md[common, cl])), intersect(names(A$md), names(B$md)))
  cat("  shared columns with changed values:", if (length(chg)) paste(chg, collapse = ", ") else "none", "\n")
  invisible(list(added = added, changed = chg, common = common))
}

for (stage in c("one_month", "three_month")) {
  cat("\n==== ", stage, ": harm_iso_<stage>.qs -> harm_iso_<stage>.with_meta.qs ====\n", sep = "")
  A <- rd(file.path(SO, stage, sprintf("harm_iso_%s.qs", stage)))
  B <- rd(file.path(SO, stage, sprintf("harm_iso_%s.with_meta.qs", stage)))
  r <- compare(A, B, "harm_iso", "with_meta")
  H <- rd(file.path(SO, stage, sprintf("harm_%s.qs", stage)))
  cat("  -- are the added/changed columns copies of the annotation object harm_<stage>.qs? --\n")
  cat(sprintf("  harm_<stage>.qs cells %d; shared with with_meta %d\n", length(H$cells), length(intersect(H$cells, B$cells))))
  cc <- intersect(H$cells, B$cells)
  for (cl in c(r$added, r$changed)) {
    if (cl %in% names(H$md)) cat(sprintf("    %-28s identical to harm_<stage>.qs: %s\n", cl,
                                         identical(as.character(H$md[cc, cl]), as.character(B$md[cc, cl]))))
    else cat(sprintf("    %-28s not in harm_<stage>.qs\n", cl))
  }
  if ("celltype" %in% names(B$md)) { cat("  celltype table (with_meta):\n"); print(table(B$md$celltype, useNA = "ifany")) }
  rm(A, B, H); invisible(gc())
}

cat("\n==== merged: merged_rna_iso_all_stages_updated_subclusters.qs -> merged_all_broad_inter.qs ====\n")
A <- rd(file.path(SO, "merged_all_stages/merged_rna_iso_all_stages_updated_subclusters.qs"))
B <- rd(file.path(SO, "merged_all_stages/merged_all_broad_inter.qs"))
r <- compare(A, B, "updated_subclusters", "broad_inter")
# setup.r maps (lines 343-394), copied here to test whether the added columns are exactly these maps
lineage_map <- c("aRG" = "Progenitors", "aRG (cycling)" = "Progenitors", "oRG" = "Neural_Progenitors", "IPs" = "Neural_Progenitors",
  "Progenitors neurons" = "Neural_Progenitors", "Subcortical progenitors" = "Progenitors", "oRG/Astroglia" = "Astroglia", "Astroglia" = "Astroglia",
  "Oligo progenitors" = "Oligo", "DL PNs" = "Deep_layer", "Newborn DL PNs" = "Deep_layer", "CFuPNs" = "Deep_layer", "Newborn CFuPNs" = "Deep_layer",
  "Preplate/Subplate Neurons" = "Other", "CPNs" = "Upper_layer", "Newborn CPNs" = "Upper_layer", "IN progenitors" = "Interneurons",
  "Immature IN" = "Interneurons", "Cajal-Retzius" = "Other", "CH" = "Other", "pre-delaminating Neural Crest" = "Other", "unknownn" = "Other")
broad_map <- c("aRG" = "Progenitors", "aRG (cycling)" = "Progenitors", "oRG" = "Progenitors", "IPs" = "Progenitors", "Progenitors neurons" = "Neuron",
  "Subcortical progenitors" = "Other", "oRG/Astroglia" = "Astroglia", "Astroglia" = "Astroglia", "Oligo progenitors" = "Oligo", "DL PNs" = "Neuron",
  "Newborn DL PNs" = "Neuron", "CFuPNs" = "Neuron", "Newborn CFuPNs" = "Neuron", "Preplate/Subplate Neurons" = "Other", "CPNs" = "Neuron",
  "Newborn CPNs" = "Neuron", "IN progenitors" = "Neuron", "Immature IN" = "Neuron", "Cajal-Retzius" = "Other", "CH" = "Other",
  "pre-delaminating Neural Crest" = "Other")
md <- B$md
if ("lineage" %in% names(md)) {
  exp_l <- ifelse(md$celltype %in% names(lineage_map), lineage_map[md$celltype], "Other")
  cat("  lineage == setup.r lineage_map:", identical(unname(as.character(md$lineage)), unname(exp_l)),
      "| mismatches", sum(as.character(md$lineage) != exp_l, na.rm = TRUE), "\n")
  print(table(md$celltype, md$lineage, useNA = "ifany"))
}
if ("broad_class" %in% names(md)) {
  exp_b <- ifelse(md$celltype %in% names(broad_map), broad_map[md$celltype], "Other")
  cat("  broad_class == setup.r broad_map:", identical(unname(as.character(md$broad_class)), unname(exp_b)), "\n")
}
for (cl in setdiff(r$added, c("lineage", "broad_class"))) { cat("  other added column", cl, ":\n"); print(head(table(md[[cl]], useNA = "ifany"), 30)) }
cat("\npc01 done", format(Sys.time()), "\n")
sink()
