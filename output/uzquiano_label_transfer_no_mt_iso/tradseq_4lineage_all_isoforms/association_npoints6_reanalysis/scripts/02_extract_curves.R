# 02 - Fitted-curve extraction for the new association hits (NO refit).
#
# Recipe copied from herring_style_joint_isoform_trends.R section 4 (the checkpoint the final
# lineage-specific Herring analysis reads): tradeSeq::predictSmooth(nPoints = 100) on the existing
# fitted SCE, clip negative predictions to 0, log1p, row-scale each transcript-lineage curve to
# 0-1, drop flat curves (range <= 1e-8). Pairs = new lineage-specific associationTest FDR < 0.05
# (padj._1..4 from 01), converged transcripts only. The old 1.5-fold test is not used.
#
# Also keeps the UNSCALED log1p fitted curves and adds temporal amplitude per pair:
#   amplitude_log1p = max - min of log1p(fitted)            (natural-log units)
#   amplitude_log2fc = amplitude_log1p / log(2)              = log2((1 + max) / (1 + min))
# No amplitude threshold is applied; 02_amplitude_cutoff_diagnostic.csv shows what cutoffs would do.
#
# Writes checkpoints/joint_scaled_curves_100points.rds (same structure as the original, plus
# `log1p_curves`), curves/ tables and a coverage check of the ORIGINAL checkpoint.

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(tradeSeq)
  library(ggplot2)
})

SOURCE_OUT <- file.path(
  ".",
  "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms"
)
RE_OUT <- file.path(SOURCE_OUT, "association_npoints6_reanalysis")
SCE_FILE <- file.path(SOURCE_OUT, "full_sce_4lineage_all_isoforms.rds")
ANNOTATION_FILE <- file.path(SOURCE_OUT, "full_isoform_input_manifest.csv")
OLD_CURVES <- file.path(SOURCE_OUT, "herring_style_joint_isoform_trends/checkpoints/joint_scaled_curves_100points.rds")
NEW_TESTS <- file.path(RE_OUT, "checkpoints/full_tests_4lineage_all_isoforms_assoc_npoints6.rds")
CURVE_CHECKPOINT <- file.path(RE_OUT, "checkpoints/joint_scaled_curves_100points.rds")
RAW_FITTED_CACHE <- file.path(RE_OUT, "checkpoints/predictSmooth_100points_raw.rds")
CURVE_OUT <- file.path(RE_OUT, "curves")
dir.create(CURVE_OUT, recursive = TRUE, showWarnings = FALSE)

LINEAGE_NAMES <- c("CFuPN", "CPN", "Astroglia", "GlialPrec")
FDR_CUTOFF <- 0.05
N_POINTS <- 100L
PREDICT_CHUNK_SIZE <- 1500L
FLAT_RANGE_EPSILON <- 1e-8
AMPLITUDE_CUTOFFS_LOG2FC <- c(0, 0.1, 0.25, 0.5, 0.585, 0.75, 1, 1.5, 2)

say <- function(...) { cat(sprintf(...), "\n", sep = ""); flush.console() }
scale_rows_01 <- function(x) {   # verbatim from the joint script
  row_min <- apply(x, 1, min, na.rm = TRUE)
  row_max <- apply(x, 1, max, na.rm = TRUE)
  row_range <- row_max - row_min
  scaled <- sweep(x, 1, row_min, FUN = "-")
  scaled <- sweep(scaled, 1, row_range, FUN = "/")
  scaled[!is.finite(scaled)] <- NA_real_
  list(matrix = scaled, range = row_range)
}

tests <- readRDS(NEW_TESTS)
assoc <- tests$unthresholded$assoc
sce <- readRDS(SCE_FILE)
converged <- SummarizedExperiment::rowData(sce)$tradeSeq$converged
names(converged) <- rownames(sce)

significant_by_lineage <- list()
for (i in seq_along(LINEAGE_NAMES)) {
  fdr <- setNames(assoc[[paste0("padj._", i)]], rownames(assoc))
  ids <- names(fdr)[!is.na(fdr) & fdr < FDR_CUTOFF]
  ids <- intersect(ids, rownames(sce))
  ids <- ids[converged[ids] %in% TRUE]
  significant_by_lineage[[LINEAGE_NAMES[i]]] <- ids[order(fdr[ids], ids)]
}
unique_significant <- unique(unlist(significant_by_lineage, use.names = FALSE))
say("Unique significant transcripts across lineages: %d", length(unique_significant))

# ── Does the original curve checkpoint already cover the new pairs? ────────────────────
old_ck <- readRDS(OLD_CURVES)
old_pairs <- rownames(old_ck$scaled_curves)
coverage <- do.call(rbind, lapply(LINEAGE_NAMES, function(l) {
  need <- paste(significant_by_lineage[[l]], l, sep = "___LINEAGE___")
  data.frame(lineage = l, new_significant_pairs = length(need),
             present_in_original_checkpoint = sum(need %in% old_pairs),
             missing_from_original_checkpoint = sum(!need %in% old_pairs),
             original_checkpoint_pairs = sum(old_ck$pair_metadata$lineage == l))
}))
write.csv(coverage, file.path(CURVE_OUT, "01_original_curve_checkpoint_coverage.csv"), row.names = FALSE)
print(coverage)
rm(old_ck); invisible(gc())

# ── predictSmooth (cached the moment it finishes) ────────────────────────────────────
if (file.exists(RAW_FITTED_CACHE)) {
  fitted_all <- readRDS(RAW_FITTED_CACHE)
  stopifnot(all(unique_significant %in% rownames(fitted_all)))
} else {
  chunks <- split(unique_significant, ceiling(seq_along(unique_significant) / PREDICT_CHUNK_SIZE))
  fitted_chunks <- vector("list", length(chunks))
  t0 <- Sys.time()
  for (k in seq_along(chunks)) {
    fitted_chunks[[k]] <- as.matrix(tradeSeq::predictSmooth(models = sce, gene = chunks[[k]],
                                                            nPoints = N_POINTS, tidy = FALSE))
    say("predictSmooth chunk %d/%d (%.1f min elapsed)", k, length(chunks),
        as.numeric(difftime(Sys.time(), t0, units = "mins")))
  }
  fitted_all <- do.call(rbind, fitted_chunks)
  if (anyDuplicated(rownames(fitted_all))) stop("predictSmooth returned duplicate rows.")
  saveRDS(fitted_all, RAW_FITTED_CACHE)
}
fitted_all <- fitted_all[unique_significant, , drop = FALSE]
stopifnot(ncol(fitted_all) == N_POINTS * length(LINEAGE_NAMES))
rm(sce); invisible(gc())

annotation <- read.csv(ANNOTATION_FILE, stringsAsFactors = FALSE, check.names = FALSE)
annotation <- annotation[!duplicated(annotation$transcript_id), , drop = FALSE]

pair_curve_list <- list(); log_curve_list <- list(); meta_list <- list(); input_rows <- list()
for (i in seq_along(LINEAGE_NAMES)) {
  lineage <- LINEAGE_NAMES[i]
  ids <- significant_by_lineage[[lineage]]
  cols <- ((i - 1L) * N_POINTS + 1L):(i * N_POINTS)
  fitted <- fitted_all[ids, cols, drop = FALSE]
  fitted[fitted < 0] <- 0
  logged <- log1p(fitted)
  sr <- scale_rows_01(logged)
  flat <- !is.finite(sr$range) | sr$range <= FLAT_RANGE_EPSILON | !stats::complete.cases(sr$matrix)
  retained <- ids[!flat]
  pair_id <- paste(retained, lineage, sep = "___LINEAGE___")
  scaled <- sr$matrix[!flat, , drop = FALSE]; rownames(scaled) <- pair_id
  colnames(scaled) <- sprintf("pt_%03d", seq_len(N_POINTS))
  lg <- logged[!flat, , drop = FALSE]; rownames(lg) <- pair_id; colnames(lg) <- colnames(scaled)
  pair_curve_list[[lineage]] <- scaled; log_curve_list[[lineage]] <- lg
  fdr <- setNames(assoc[[paste0("padj._", i)]], rownames(assoc))
  amp <- sr$range[!flat]
  meta_list[[lineage]] <- data.frame(
    pair_id = pair_id, transcript_id = retained, lineage = lineage,
    association_FDR = unname(fdr[retained]), excluded_flat_in_lineage = FALSE,
    amplitude_log1p = unname(amp), amplitude_log2fc = unname(amp) / log(2),
    fitted_max_log1p = apply(lg, 1, max), fitted_min_log1p = apply(lg, 1, min),
    stringsAsFactors = FALSE)
  input_rows[[lineage]] <- data.frame(lineage = lineage, pvalue_column = paste0("pvalue_", i),
                                      adjusted_pvalue_column = paste0("padj._", i),
                                      n_FDR_05_converged = length(ids), n_flat_excluded = sum(flat),
                                      n_curves_clustered = length(retained))
}
scaled_curves <- do.call(rbind, pair_curve_list)
log1p_curves <- do.call(rbind, log_curve_list)
pair_metadata <- do.call(rbind, meta_list); rownames(pair_metadata) <- NULL
input_summary <- do.call(rbind, input_rows); rownames(input_summary) <- NULL

annotation_columns <- intersect(c("transcript_id", "gene_symbol", "is_novel", "n_isoforms_in_gene",
                                  "n_cells_detecting", "pct_detecting", "mean_expression",
                                  "lineage_tau", "gene_lineage_tau", "specificity_advantage"),
                                colnames(annotation))
ann <- annotation[match(pair_metadata$transcript_id, annotation$transcript_id), annotation_columns, drop = FALSE]
ann$transcript_id <- NULL
pair_metadata <- cbind(pair_metadata, ann)
stopifnot(identical(rownames(scaled_curves), pair_metadata$pair_id))

saveRDS(list(scaled_curves = scaled_curves, log1p_curves = log1p_curves,
             pair_metadata = pair_metadata, input_summary = input_summary,
             settings = list(FDR_CUTOFF = FDR_CUTOFF, N_POINTS = N_POINTS,
                             association = "associationTest nPoints = 6, inverse = Chol, l2fc = 0",
                             transformation = "clip negative predictions; log1p; row scale 0-1")),
        CURVE_CHECKPOINT)
write.csv(input_summary, file.path(CURVE_OUT, "02_curve_input_summary.csv"), row.names = FALSE)
gz <- gzfile(file.path(CURVE_OUT, "03_pair_amplitude.csv.gz"), "w")
write.csv(pair_metadata[, c("pair_id", "transcript_id", "gene_symbol", "lineage", "association_FDR",
                            "amplitude_log1p", "amplitude_log2fc", "fitted_max_log1p", "fitted_min_log1p")],
          gz, row.names = FALSE); close(gz)

# ── Amplitude diagnostic (no threshold imposed) ───────────────────────────────────────
old_ids <- readRDS(OLD_CURVES)$pair_metadata$pair_id
pair_metadata$in_old_analysis <- pair_metadata$pair_id %in% old_ids
diag <- do.call(rbind, lapply(LINEAGE_NAMES, function(l) do.call(rbind, lapply(AMPLITUDE_CUTOFFS_LOG2FC, function(cut) {
  m <- pair_metadata[pair_metadata$lineage == l, ]
  data.frame(lineage = l, min_amplitude_log2fc = cut, n_pairs_retained = sum(m$amplitude_log2fc >= cut),
             pct_retained = round(100 * mean(m$amplitude_log2fc >= cut), 1),
             n_new_pairs_retained = sum(m$amplitude_log2fc >= cut & !m$in_old_analysis),
             n_old_pairs_retained = sum(m$amplitude_log2fc >= cut & m$in_old_analysis))
}))))
write.csv(diag, file.path(CURVE_OUT, "04_amplitude_cutoff_diagnostic.csv"), row.names = FALSE)
print(diag[diag$min_amplitude_log2fc %in% c(0, 0.25, 0.585, 1), ])

pair_metadata$analysis_set <- ifelse(pair_metadata$in_old_analysis, "also in original analysis", "new with nPoints = 6")
p <- ggplot(pair_metadata, aes(amplitude_log2fc, fill = analysis_set)) +
  geom_histogram(bins = 60, position = "stack", colour = NA) +
  geom_vline(xintercept = c(0.25, 0.585, 1), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  facet_wrap(~ lineage, scales = "free_y") +
  scale_x_continuous(limits = c(0, 4), oob = scales::squish) +
  scale_fill_manual(values = c("also in original analysis" = "grey55", "new with nPoints = 6" = "#D95F02"), name = NULL) +
  labs(x = "Temporal amplitude, log2((1 + max) / (1 + min)) of fitted curve (squished at 4)",
       y = "Transcript-lineage pairs",
       title = "Temporal amplitude of association-significant curves (no cutoff applied)",
       subtitle = "Dashed: 1.19x, 1.5x, 2x. New hits recovered by nPoints = 6 vs pairs already in the original analysis.") +
  theme_bw(base_size = 8) + theme(legend.position = "bottom")
ggsave(file.path(CURVE_OUT, "05_amplitude_distribution.pdf"), p, width = 8, height = 5.5)
say("Wrote %s (%d pairs)", CURVE_CHECKPOINT, nrow(scaled_curves))
