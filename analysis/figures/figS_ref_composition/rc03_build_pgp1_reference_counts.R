#!/usr/bin/env Rscript
# =============================================================================
# rc03 - PGP1 short-read reference counts with cell-type labels, 3 and 6 months (2026-12-11).
# Expression: Velasco et al. 2019 GEO GSE129519 dense UMI tables (public, no login), PGP1 3 mon (2 batches) and 6 mon (2 batches),
#   downloaded to data/external/velasco_GSE129519/. These are the same organoids Uzquiano et al. 2022 reused: every Uzquiano PGP1
#   organoid matched one GEO sample with 100% of its barcodes (Org46-48 = PGP1.3mon X1-X3, Org49-51 = PGP1.3mon.batch2 X1-X3,
#   Org79-81 = PGP1.6mon X1-X3, Org82-83 = PGP1.6mon.batch3 X1-X2; batch3 X3, 11,022 cells, is not in Uzquiano and is dropped).
# Labels: Uzquiano CellType per cell (rc01 -> data/external/uzquiano/uzquiano_PGP1_3m_6m_celltypes.tsv).
# The GEO tables are NOT counts: value = ln(1 + UMI / nUMI x 1e6) (log1p CPM). Raw UMIs are recovered exactly as expm1(value) x nUMI / 1e6,
#   with nUMI from Uzquiano meta_all (verified: recovered values are integers to 1e-11 and re-sum to nUMI; nGene matches).
# Output: data/external/velasco_GSE129519/pgp1_ref_3m_6m_counts_uzquiano_labels.qs = list(counts = dgCMatrix genes x cells, meta)
# Run from the project root in the background (~15-20 min; dense tables are read one at a time).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(qs) })
ROOT <- getwd(); D <- file.path(ROOT, "data/external/velasco_GSE129519")
uz <- fread(file.path(ROOT, "data/external/uzquiano/uzquiano_PGP1_3m_6m_celltypes.tsv"))
uz[, barcode := sub("^\\d+_([ACGT]+)_.*$", "\\1", cell)]
um <- fread(file.path(ROOT, "data/external/uzquiano/meta_all uz.txt"), skip = 2, header = FALSE, select = c(1, 4, 5),
            col.names = c("cell", "nGene_meta", "nUMI_meta"))
uz <- merge(uz, um, by = "cell"); stopifnot(nrow(uz) == 45420 + 35967)
MATCH <- data.table(organoid = c(paste0("Org", 46:51), paste0("Org", 79:83)),
                    geo_file = c(rep("PGP1.3mon", 3), rep("PGP1.3mon.batch2", 3), rep("PGP1.6mon", 3), rep("PGP1.6mon.batch3", 2)),
                    geo_x = c("X1", "X2", "X3", "X1", "X2", "X3", "X1", "X2", "X3", "X1", "X2"))
uz <- merge(uz, MATCH, by = "organoid"); stopifnot(nrow(uz) == 45420 + 35967)

mats <- list(); genes0 <- NULL
for (f in unique(MATCH$geo_file)) {
  t0 <- Sys.time()
  dt <- fread(file.path(D, sprintf("GSE129519_expression_%s.txt.gz", f)), showProgress = FALSE)
  genes <- dt[[1]]; dt[, 1 := NULL]
  key <- data.table(col = names(dt), geo_x = sub("^.+_(X\\d+)_[ACGT]+$", "\\1", names(dt)), barcode = sub("^.+_X\\d+_([ACGT]+)$", "\\1", names(dt)))
  key <- merge(key, uz[geo_file == f, .(geo_x, barcode, cell)], by = c("geo_x", "barcode"))   # keep labelled cells only
  m <- as(as.matrix(dt[, key$col, with = FALSE]), "CsparseMatrix"); rm(dt); invisible(gc())
  dimnames(m) <- list(genes, key$cell)
  if (is.null(genes0)) genes0 <- genes else stopifnot(identical(genes, genes0))
  nu <- uz[match(key$cell, cell), nUMI_meta]
  m@x <- expm1(m@x) * rep(nu, diff(m@p)) / 1e6                                  # log1p(CPM) -> UMI counts
  stopifnot(max(abs(m@x - round(m@x))) < 1e-6); m@x <- round(m@x)
  stopifnot(all(abs(Matrix::colSums(m) - nu) < 0.5), all(diff(m@p) == uz[match(key$cell, cell), nGene_meta]))
  cat(sprintf("%s: %d genes x %d labelled cells (%.1f min)\n", f, nrow(m), ncol(m), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  mats[[f]] <- m
}
counts <- do.call(cbind, mats); rm(mats); invisible(gc())
meta <- uz[match(colnames(counts), cell), .(cell, age, organoid, donor_id, celltype, geo_file, geo_x, barcode)]
stopifnot(ncol(counts) == nrow(uz), !anyNA(meta$celltype))
meta[, nUMI := colSums(counts)]
qsave(list(counts = counts, meta = meta), file.path(D, "pgp1_ref_3m_6m_counts_uzquiano_labels.qs"))
print(meta[, .(cells = .N, median_UMI = median(nUMI)), by = .(age, organoid)])
cat("saved", file.path(D, "pgp1_ref_3m_6m_counts_uzquiano_labels.qs"), "\n")
