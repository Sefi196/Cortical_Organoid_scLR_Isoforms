#!/usr/bin/env Rscript
# pc02b (2026-12-23) - read-only: isoform totals in the merged no-MT object (Results quote 223,433 isoforms; the iso assay holds 223,447).
# Output: analysis/processing_checks/pc02b_isoform_total.txt. Run from the project root (~1 min).
suppressPackageStartupMessages({ library(Seurat); library(qs); library(Matrix) })
ROOT <- "."
OUT <- file.path(ROOT, "analysis/processing_checks/pc02b_isoform_total.txt"); stopifnot(!file.exists(OUT))
o <- qread(file.path(ROOT, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"))
x <- o[["iso"]]; ls <- grep("^counts", Layers(x), value = TRUE)
rs <- Reduce(`+`, lapply(ls, function(l) { m <- LayerData(x, layer = l); s <- setNames(numeric(nrow(x)), rownames(x)); s[rownames(m)] <- Matrix::rowSums(m); s }))
nm <- rownames(x); novel <- grepl("^BambuTx", nm)
res <- c(isoforms_in_assay = length(nm), with_reads = sum(rs > 0), zero_in_all_cells = sum(rs == 0),
         novel_in_assay = sum(novel), novel_with_reads = sum(novel & rs > 0))
writeLines(c("pc02b isoform totals, merged no-MT object (harm_iso_all_stages_no_mt.qs)", paste(names(res), res, sep = ": ")), OUT)
cat(readLines(OUT), sep = "\n")
