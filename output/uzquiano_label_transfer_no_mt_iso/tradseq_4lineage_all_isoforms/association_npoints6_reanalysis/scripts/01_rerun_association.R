# 01 - Rerun tradeSeq associationTest with nPoints = 6 on the EXISTING fitted SCE.
#
# Why: the original run (tradeSeq_CFuPN_CPN_Astroglia_GlialPrec_all_isoforms.R, section 7)
# used the defaults nPoints = 2 * nknots = 16 and inverse = "Chol". That gives 15 start-vs-point
# contrasts per lineage, more than the ~8 spline coefficients that support a lineage, so the Wald
# covariance matrix is singular, the Cholesky inversion fails, and the test returns NA - for about
# half of all transcripts per lineage (16,105-16,198 valid of 32,115). nPoints = 6 (5 contrasts)
# keeps the contrast matrix full rank. Nothing else changes: no refit, same SCE, same l2fc = 0,
# contrastType = "start", inverse = "Chol", BH per p-value column with the original naming.
#
# Writes (never overwrites the original checkpoint):
#   checkpoints/full_tests_4lineage_all_isoforms_assoc_npoints6.rds  (original checkpoint with only
#       unthresholded$assoc replaced; settings gain assoc_nPoints / assoc_inverse)
#   association/association_npoints6_full_table.csv.gz
#   association/association_valid_na_significant_by_lineage.csv
#   association/old_vs_new_hit_overlap_by_lineage.csv, old_vs_new_hit_status_per_transcript.csv.gz
#   association/validation_ARGLU1.csv

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(tradeSeq)
})

SOURCE_OUT <- file.path(
  ".",
  "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms"
)
RE_OUT <- file.path(SOURCE_OUT, "association_npoints6_reanalysis")
SCE_FILE <- file.path(SOURCE_OUT, "full_sce_4lineage_all_isoforms.rds")      # referenced, not copied
TEST_FILE <- file.path(SOURCE_OUT, "full_tests_4lineage_all_isoforms.rds")   # read only
NEW_TEST_FILE <- file.path(RE_OUT, "checkpoints", "full_tests_4lineage_all_isoforms_assoc_npoints6.rds")
RAW_ASSOC_CACHE <- file.path(RE_OUT, "checkpoints", "associationTest_npoints6_raw.rds")
ASSOC_OUT <- file.path(RE_OUT, "association")
dir.create(ASSOC_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(NEW_TEST_FILE), recursive = TRUE, showWarnings = FALSE)

FDR_CUTOFF <- 0.05
N_POINTS_ASSOC <- 6L
INVERSE <- "Chol"

say <- function(...) { cat(sprintf(...), "\n", sep = ""); flush.console() }

# Same helpers as the original script (section 7)
adjusted_name <- function(pvalue_column) paste0("padj.", sub("^pvalue", "", pvalue_column))
adjust_bh_one <- function(result) {
  result <- as.data.frame(result)
  for (pvalue_column in grep("^pvalue", colnames(result), value = TRUE)) {
    result[[adjusted_name(pvalue_column)]] <- p.adjust(result[[pvalue_column]], method = "BH")
  }
  result
}

old <- readRDS(TEST_FILE)
lineage_names <- old$settings$lineage_names
stopifnot(identical(lineage_names, c("CFuPN", "CPN", "Astroglia", "GlialPrec")))

# ── Run (cached the instant it returns) ─────────────────────────────────────────────────
if (file.exists(RAW_ASSOC_CACHE)) {
  say("Loading cached raw associationTest result: %s", RAW_ASSOC_CACHE)
  assoc_raw <- readRDS(RAW_ASSOC_CACHE)
} else {
  sce <- readRDS(SCE_FILE)
  conv <- SummarizedExperiment::rowData(sce)$tradeSeq$converged
  say("SCE: %d transcripts x %d cells; converged %d / %d; nknots %d",
      nrow(sce), ncol(sce), sum(conv), length(conv), tradeSeq::nknots(sce))
  t0 <- Sys.time()
  assoc_raw <- associationTest(
    sce,
    global = TRUE,
    lineages = TRUE,
    l2fc = 0,
    nPoints = N_POINTS_ASSOC,
    contrastType = "start",
    inverse = INVERSE
  )
  saveRDS(assoc_raw, RAW_ASSOC_CACHE)
  say("associationTest done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
  write.csv(data.frame(n_transcripts = length(conv), n_converged = sum(conv),
                       n_not_converged = sum(!conv), nknots = tradeSeq::nknots(sce)),
            file.path(ASSOC_OUT, "gam_convergence.csv"), row.names = FALSE)
  rm(sce); invisible(gc())
}

assoc_new <- adjust_bh_one(assoc_raw)
stopifnot(identical(rownames(assoc_new), rownames(old$unthresholded$assoc)))

# ── Updated checkpoint: copy, replace only unthresholded$assoc ──────────────────────────
new_ckpt <- old
new_ckpt$unthresholded$assoc <- assoc_new
new_ckpt$settings$assoc_nPoints <- N_POINTS_ASSOC
new_ckpt$settings$assoc_inverse <- INVERSE
new_ckpt$settings$assoc_note <- paste(
  "unthresholded$assoc rerun", format(Sys.Date()), "with nPoints = 6, inverse = 'Chol';",
  "all other tests (and effect_1.5_fold) are the original, unchanged."
)
saveRDS(new_ckpt, NEW_TEST_FILE)

# ── Tables ───────────────────────────────────────────────────────────────────────────────
tab <- data.frame(transcript_id = rownames(assoc_new), assoc_new, check.names = FALSE)
gz <- gzfile(file.path(ASSOC_OUT, "association_npoints6_full_table.csv.gz"), "w")
write.csv(tab, gz, row.names = FALSE); close(gz)

old_assoc <- old$unthresholded$assoc
count_rows <- list(); status_rows <- list(); overlap_rows <- list()
for (i in seq_along(lineage_names)) {
  lin <- lineage_names[i]
  col <- paste0("padj._", i)
  p_old <- old_assoc[[col]]; p_new <- assoc_new[[col]]
  s_old <- !is.na(p_old) & p_old < FDR_CUTOFF
  s_new <- !is.na(p_new) & p_new < FDR_CUTOFF
  count_rows[[lin]] <- data.frame(
    lineage = lin, lineage_index = i, padj_column = col,
    old_valid = sum(!is.na(p_old)), old_NA = sum(is.na(p_old)), old_FDR05 = sum(s_old),
    new_valid = sum(!is.na(p_new)), new_NA = sum(is.na(p_new)), new_FDR05 = sum(s_new)
  )
  overlap_rows[[lin]] <- data.frame(
    lineage = lin,
    hit_both = sum(s_old & s_new),
    hit_old_only = sum(s_old & !s_new),
    hit_new_only = sum(!s_old & s_new),
    new_only_was_NA_before = sum(!s_old & s_new & is.na(p_old)),
    new_only_was_tested_ns_before = sum(!s_old & s_new & !is.na(p_old)),
    old_hits_retained_pct = round(100 * sum(s_old & s_new) / max(1, sum(s_old)), 2),
    jaccard = round(sum(s_old & s_new) / max(1, sum(s_old | s_new)), 4)
  )
  status_rows[[lin]] <- data.frame(
    transcript_id = rownames(assoc_new), lineage = lin,
    old_FDR = p_old, new_FDR = p_new,
    status = ifelse(s_old & s_new, "both", ifelse(s_old, "old_only", ifelse(s_new, "new_only", "neither")))
  )
}
counts <- do.call(rbind, count_rows)
counts <- rbind(counts, data.frame(
  lineage = "global", lineage_index = NA, padj_column = "padj.",
  old_valid = sum(!is.na(old_assoc$padj.)), old_NA = sum(is.na(old_assoc$padj.)),
  old_FDR05 = sum(old_assoc$padj. < FDR_CUTOFF, na.rm = TRUE),
  new_valid = sum(!is.na(assoc_new$padj.)), new_NA = sum(is.na(assoc_new$padj.)),
  new_FDR05 = sum(assoc_new$padj. < FDR_CUTOFF, na.rm = TRUE)))
write.csv(counts, file.path(ASSOC_OUT, "association_valid_na_significant_by_lineage.csv"), row.names = FALSE)
write.csv(do.call(rbind, overlap_rows), file.path(ASSOC_OUT, "old_vs_new_hit_overlap_by_lineage.csv"), row.names = FALSE)
gz <- gzfile(file.path(ASSOC_OUT, "old_vs_new_hit_status_per_transcript.csv.gz"), "w")
write.csv(do.call(rbind, status_rows), gz, row.names = FALSE); close(gz)

# ── Validation against expected values ─────────────────────────────────────────────────
expected <- data.frame(lineage = lineage_names,
                       exp_valid = c(32099, 32101, 32105, 32083),
                       exp_sig = c(18824, 15336, 11577, 1929))
val <- merge(counts[counts$lineage %in% lineage_names, c("lineage", "new_valid", "new_FDR05")], expected)
val$valid_diff_pct <- round(100 * (val$new_valid - val$exp_valid) / val$exp_valid, 2)
val$sig_diff_pct <- round(100 * (val$new_FDR05 - val$exp_sig) / val$exp_sig, 2)
print(val)
arg <- assoc_new[c("ENST00000400198.8-ARGLU1", "ENST00000472226.2-ARGLU1"), paste0("padj._", 1:4)]
colnames(arg) <- lineage_names
write.csv(data.frame(transcript_id = rownames(arg), arg), file.path(ASSOC_OUT, "validation_ARGLU1.csv"), row.names = FALSE)
print(signif(arg, 3))
print(do.call(rbind, overlap_rows))
if (any(abs(val$valid_diff_pct) > 1 | abs(val$sig_diff_pct) > 2)) {
  stop("Association counts differ substantially from the expected values - stop and diagnose.")
}
say("Validation passed. Wrote %s", NEW_TEST_FILE)
