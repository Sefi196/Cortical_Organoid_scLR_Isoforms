#!/usr/bin/env Rscript
# =============================================================================
# rc03b - 1-month PGP1 reference counts with cell-type labels: Paulsen et al. 2022 (Nature; Single Cell Portal SCP1129), PGP1 SUV420H1
# experiment, CONTROL (wt) organoids only, 35 d.i.v. (2026-12-11).
# Needs three SCP1129 files downloaded by the user (portal login) into data/external/Paulson/:
#   gene_sorted-expression_SUV_PGP1_1m.txt (MM coordinate, 2.5 GB), expression_SUV_PGP1_1m_genes.txt, expression_SUV_PGP1_1m_barcodes.txt
# plus meta_all.txt (CellType, Condition, nUMI). If the matrix holds log-normalised values instead of UMIs, raw UMIs are recovered exactly
# from the per-cell nUMI (scale 1e6 or 1e4 tried; must give integers that re-sum to nUMI), as for the Velasco GEO tables in rc03.
# Output: data/external/Paulson/pgp1_ref_1m_counts_paulsen_labels.qs = list(counts = dgCMatrix genes x cells, meta)
# Run from the project root in the background (~10 min; one core).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(qs) })
ROOT <- getwd(); D <- file.path(ROOT, "data/external/Paulson")
MTX <- file.path(D, "gene_sorted-expression_SUV_PGP1_1m.txt")
stopifnot(file.exists(MTX), file.exists(file.path(D, "expression_SUV_PGP1_1m_genes.txt")), file.exists(file.path(D, "expression_SUV_PGP1_1m_barcodes.txt")))

meta <- fread(file.path(D, "meta_all.txt"), skip = 2, header = FALSE, col.names = names(fread(file.path(D, "meta_all.txt"), nrows = 0)))
meta <- meta[donor_id == "PGP1" & Condition == "wt", .(cell = NAME, organoid = biosample_id, celltype = CellType, nUMI = as.numeric(nUMI),
                                                      nGene = as.numeric(nGene))]
stopifnot(nrow(meta) == 23237)

genes <- fread(file.path(D, "expression_SUV_PGP1_1m_genes.txt"), header = FALSE)
genes <- if (ncol(genes) >= 2) genes[[2]] else genes[[1]]                      # 10x genes file: id + symbol, or symbol only
bcs <- fread(file.path(D, "expression_SUV_PGP1_1m_barcodes.txt"), header = FALSE)[[1]]
n_comment <- 0L; con <- file(MTX, "r"); repeat { l <- readLines(con, 1); if (!startsWith(l, "%")) break; n_comment <- n_comment + 1L }; close(con)
dims <- as.numeric(strsplit(trimws(l), "\\s+")[[1]])
tr <- fread(MTX, skip = n_comment + 1L, header = FALSE, col.names = c("i", "j", "x"), showProgress = FALSE)
stopifnot(dims[1] == length(genes), dims[2] == length(bcs), nrow(tr) == dims[3])
keep_j <- which(bcs %in% meta$cell); stopifnot(length(keep_j) == nrow(meta))
tr <- tr[j %in% keep_j]
m <- sparseMatrix(i = tr$i, j = match(tr$j, keep_j), x = tr$x, dims = c(length(genes), length(keep_j)),
                  dimnames = list(make.unique(genes), bcs[keep_j])); rm(tr); invisible(gc())
meta <- meta[match(colnames(m), cell)]

if (max(abs(m@x - round(m@x))) < 1e-6) {
  cat("matrix holds integer counts\n")
} else {
  ok <- FALSE
  for (sf in c(1e6, 1e4)) {
    y <- expm1(m@x) * rep(meta$nUMI, diff(m@p)) / sf
    if (max(abs(y - round(y))) < 1e-6) { m@x <- round(y); ok <- TRUE; cat(sprintf("log1p(UMI / nUMI x %g) back-converted to UMIs\n", sf)); break }
  }
  if (!ok) stop("matrix is neither integer counts nor log1p-normalised with scale 1e6 / 1e4; inspect by hand")
}
m <- drop0(m)
cat(sprintf("UMI totals match meta nUMI: %.4f of cells; genes match nGene: %.4f\n", mean(abs(colSums(m) - meta$nUMI) < 0.5),
            mean(diff(m@p) == meta$nGene)))
meta[, age := "1 month"]
qsave(list(counts = m, meta = meta), file.path(D, "pgp1_ref_1m_counts_paulsen_labels.qs"))
print(meta[, .(cells = .N, median_UMI = median(nUMI)), by = organoid])
cat("saved", file.path(D, "pgp1_ref_1m_counts_paulsen_labels.qs"), "\n")
