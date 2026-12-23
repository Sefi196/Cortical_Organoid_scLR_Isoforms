#!/usr/bin/env Rscript
# =============================================================================
# rw38a - export the organoid isoform data for scDRS (rw38_scdrs.py) (2026-10-28).
#   counts   iso assay raw counts, all 9,613 cells, isoforms detected in >= 10 cells; written as the three CSC arrays of the
#            features x cells matrix (x float64, i int32, p int64) so Python rebuilds it without a 1.5 GB MatrixMarket file
#   obs      cell, organoid, cell type, lineage, age, n_genes (isoforms detected per cell, all isoforms)
#   sets     complete risk lists (All tabs, base ENST) and SFARI score-1 canonical isoforms, restricted to the exported isoforms
# Output: output/risk_where_expressed/scdrs/input/. Run from the project root (~2 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(SeuratObject); library(readxl) })
ROOT <- getwd(); D <- file.path(ROOT, "output/risk_where_expressed/scdrs/input"); dir.create(D, recursive = TRUE, showWarnings = FALSE)
MERGED_QS <- file.path(ROOT, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs")
WB <- file.path(ROOT, "data/iso_risk/isoform_level_corroborated_hits_10-4-26.xlsx")
SFARI <- file.path(ROOT, "data/external_risk_lists/SFARI-Gene_genes_05-05-2022release_06-07-2022export.csv")
CANONICAL <- file.path(ROOT, "data/isoform_df_ensembl_canonical_no_MT.rds")
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD")
base_enst <- function(x) sub("^((ENST)\\d+)(?:\\.[0-9]+)?(?:[-_].*)?$", "\\1", x, perl = TRUE)

obj <- qs::qread(MERGED_QS)
counts <- LayerData(obj[["iso"]], layer = "counts")
meta <- as.data.table(obj@meta.data, keep.rownames = "cell")[, .(cell, organoid = sample, celltype, lineage, time_point)]
rm(obj); invisible(gc())
stopifnot(identical(meta$cell, colnames(counts)))
meta[, n_genes := diff(counts@p)]
keep <- tabulate(counts@i + 1L, nbins = nrow(counts)) >= 10
X <- as(counts[keep, ], "CsparseMatrix")
cat(sprintf("cells %d, isoforms %d (detected in >= 10 cells), non-zeros %s\n", ncol(X), nrow(X), format(length(X@x), big.mark = ",")))
writeBin(as.double(X@x), file.path(D, "x.float64")); writeBin(as.integer(X@i), file.path(D, "i.int32"))
writeBin(as.double(X@p), file.path(D, "p.float64"))   # p can exceed int32 range in principle; stored as float64, cast in Python
writeLines(rownames(X), file.path(D, "features.txt"))
fwrite(meta, file.path(D, "obs.csv"))
fb <- base_enst(rownames(X))
sets <- rbindlist(lapply(DIS, function(d) data.table(set = d, feature = rownames(X)[fb %in% base_enst(read_excel(WB, sheet = paste0(d, "_All"))$Transcript_ID)])))
sf <- fread(SFARI); sg <- sf[`gene-score` == 1, `gene-symbol`]
can <- as.data.table(readRDS(CANONICAL))[is_canonical == TRUE]
sets <- rbind(sets, data.table(set = "SFARI", feature = intersect(can[sub("^[^-]+-", "", feature) %in% sg, feature], rownames(X))))
fwrite(sets, file.path(D, "gene_sets.tsv"), sep = "\t")
print(sets[, .N, by = set])
cat("wrote", D, "\n")
