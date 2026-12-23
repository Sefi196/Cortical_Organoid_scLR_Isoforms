#!/usr/bin/env Rscript
# =============================================================================
# rc09 - MetaNeighbor cell-type replicability score: our long-read cell types vs published PGP1 short-read organoid cell types,
# per time point (2026-12-15). One standard summary number for "how similar are the cell types" (JSD only compares proportions,
# so MetaNeighbor AUROC is used instead).
#  MetaNeighborUS (Crow et al., 2018, Nat Commun; unsupervised, fast_version = TRUE): for every pair (our type A, reference type B),
#  AUROC of how well cells of A rank cells of B above the other reference cells (neighbour voting on Spearman correlation over
#  variable genes), averaged over both training directions (symmetric_output). 0.5 = chance, 1 = perfect; matched types >= 0.9 are
#  conventionally called replicable. Also one_vs_best = TRUE: AUROC of B against the SECOND-best reference type only (stricter;
#  > 0.5 = A's best match is clearly B rather than its closest competitor).
# Genes: shared genes (no MT-/ribosomal RP[SL]) that are variable in BOTH datasets (MetaNeighbor::variableGenes, min_recurrence = 2).
# Cells: all of our non-Unknown cells; reference non-Unknown types with >= 50 cells, capped at 1,500 cells per type (seed 1; same as rc04).
# Expected match = same name (rc04_correlation.csv 'expected', i.e. rc02 harmonisation), as boxed in FigS_reference_correlation.pdf.
# Inputs: rc04_ours_rna_counts.qs (our RNA counts), rc03/rc03b reference counts, rc04_correlation.csv.
# Outputs (this folder): rc09_metaneighbor_auroc.csv (all our x reference pairs, both scores), rc09_metaneighbor_summary.csv,
#   rc09.log. Run from the project root: Rscript analysis/figures/figS_ref_composition/rc09_metaneighbor.R > .../rc09.log 2>&1
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(qs); library(MetaNeighbor); library(SummarizedExperiment) })
ROOT <- getwd(); OUT_DIR_RC09 <- file.path(ROOT, "analysis/figures/figS_ref_composition")
REF_QS <- c(velasco = file.path(ROOT, "data/external/velasco_GSE129519/pgp1_ref_3m_6m_counts_uzquiano_labels.qs"),
            paulsen = file.path(ROOT, "data/external/Paulson/pgp1_ref_1m_counts_paulsen_labels.qs"))
MIN_REF_CELLS <- 50; CAP_PER_TYPE <- 1500; DROP <- "Unknown"; AGES <- c("1 month", "3 months", "6 months")

O <- qread(file.path(OUT_DIR_RC09, "rc04_ours_rna_counts.qs"))
REF <- list(); REF["1 month"] <- list(qread(REF_QS[["paulsen"]]))
R36 <- qread(REF_QS[["velasco"]])
for (a in c("3 months", "6 months")) { k <- R36$meta$age == a; REF[[a]] <- list(counts = R36$counts[, k], meta = R36$meta[k]) }
rm(R36); invisible(gc())
EXP <- fread(file.path(OUT_DIR_RC09, "rc04_correlation.csv"))[, .(age, ours, ref, r, expected)]

res <- list()
for (a in AGES) {
  t0 <- Sys.time(); R <- REF[[a]]
  om <- O$meta[age == a & !celltype %in% c(DROP, "pre-delaminating Neural Crest")]   # 2026-12-16: neural crest left out, as rc04
  rtab <- R$meta[!celltype %in% DROP, .N, by = celltype][N >= MIN_REF_CELLS]
  set.seed(1); rm_ <- R$meta[celltype %in% rtab$celltype][, .SD[sample(.N, min(.N, CAP_PER_TYPE))], by = celltype]
  shared <- intersect(rownames(O$counts), rownames(R$counts)); shared <- shared[!grepl("^MT-|^RP[SL]\\d", shared)]
  # log-normalised (log1p CP10k) per dataset; MetaNeighbor fast version ranks within each cell, so only variable-gene choice uses it
  lognorm <- function(m) { m <- as(m, "CsparseMatrix"); m@x <- log1p(m@x / rep.int(colSums(m), diff(m@p)) * 1e4); m }
  X <- cbind(lognorm(O$counts[shared, om$cell]), lognorm(R$counts[shared, rm_$cell]))
  study <- c(rep("ours", nrow(om)), rep("ref", nrow(rm_))); ctype <- c(om$celltype, rm_$celltype)
  se <- SummarizedExperiment(assays = list(logcounts = X))
  vg <- variableGenes(dat = se, exp_labels = study)
  cat(sprintf("\n== %s: ours %d cells / %d types; reference %d cells (capped) / %d types; %d shared genes, %d variable in both\n",
              a, nrow(om), uniqueN(om$celltype), nrow(rm_), nrow(rtab), length(shared), length(vg)))
  run <- function(ovb) MetaNeighborUS(var_genes = vg, dat = se, study_id = study, cell_type = ctype, fast_version = TRUE,
                                      one_vs_best = ovb, symmetric_output = TRUE)
  m_all <- run(FALSE); m_best <- run(TRUE)
  pick <- function(m, nm) { rr <- grep("^ours\\|", rownames(m)); cc <- grep("^ref\\|", colnames(m))
    d <- as.data.table(as.table(m[rr, cc, drop = FALSE])); setnames(d, c("ours", "ref", nm))
    d[, `:=`(ours = sub("^ours\\|", "", ours), ref = sub("^ref\\|", "", ref))]; d }
  d <- merge(pick(m_all, "auroc"), pick(m_best, "auroc_vs_best"), by = c("ours", "ref"), all = TRUE)
  d[, age := a]; res[[a]] <- d
  cat(sprintf("   %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
D <- rbindlist(res)
D <- merge(D, EXP, by = c("age", "ours", "ref"), all.x = TRUE); stopifnot(!anyNA(D$expected))
fwrite(D[order(age, ours, -auroc), .(age, ours, ref, auroc = round(auroc, 3), auroc_vs_best = round(auroc_vs_best, 3), r, expected)],
       file.path(OUT_DIR_RC09, "rc09_metaneighbor_auroc.csv"))

# ---- per our cell type: best reference hit, AUROC of the name-matched type ----
S <- D[, .SD[order(-auroc)][1, .(best_ref = ref, best_auroc = round(auroc, 3))], by = .(age, ours)]
S <- merge(S, D[expected == TRUE, .SD[order(-auroc)][1, .(expected_ref = ref, auroc_expected = round(auroc, 3),
                                                     auroc_vs_best_expected = round(auroc_vs_best, 3))], by = .(age, ours)],
           by = c("age", "ours"), all.x = TRUE)
S[, best_is_expected := !is.na(expected_ref) & best_auroc == auroc_expected]
fwrite(S, file.path(OUT_DIR_RC09, "rc09_metaneighbor_summary.csv"))
cat("\nPer cell type:\n"); print(S)
cat("\nSummary per age (named counterparts only for 'expected' columns):\n")
print(S[, .(n_types = .N, n_named = sum(!is.na(expected_ref)),
            median_auroc_expected = round(median(auroc_expected, na.rm = TRUE), 3), min_auroc_expected = round(min(auroc_expected, na.rm = TRUE), 3),
            n_expected_ge_0.9 = sum(auroc_expected >= 0.9, na.rm = TRUE), n_best_is_expected = sum(best_is_expected),
            median_best_auroc_any = round(median(best_auroc), 3), min_best_auroc_any = round(min(best_auroc), 3),
            median_vs_best_expected = round(median(auroc_vs_best_expected, na.rm = TRUE), 3)), by = age])
cat("\nAll ages pooled: median AUROC of name-matched pairs =", round(median(S$auroc_expected, na.rm = TRUE), 3),
    "; median best AUROC (any reference type) =", round(median(S$best_auroc), 3), "\n")
