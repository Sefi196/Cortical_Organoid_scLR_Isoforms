# Rebuild Uzquiano-projected isoform specificity atlas from the current
# MT-filtered, renormalized iso assay.
#
# This does not redo the Uzquiano mapping. It reuses the projection metadata in
# query_seurat_FINAL.rds and replaces the expression source with the current
# no-MT merged object's iso assay.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(readr)
  library(tibble)
  library(qs)
})

set.seed(2026)

# ── Paths ────────────────────────────────────────────────────────────────────
ROOT_DIR <- "."

OLD_DIR <- file.path(ROOT_DIR, "output/uzquiano_label_transfer_new")
OUT_DIR <- file.path(ROOT_DIR, "output/uzquiano_label_transfer_no_mt_iso")

QUERY_FINAL_RDS <- file.path(OLD_DIR, "query_seurat_FINAL.rds")
OLD_ATLAS_RDS <- file.path(OLD_DIR, "atlas_phase2.rds")

NO_MT_MERGED_QS <- file.path(
  ROOT_DIR,
  "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ───────────────────────────────────────────────────────────────
SEG_CONF_THRESH <- 0.4
PCT_DETECTING_MIN <- 5
MEAN_EXPR_DETECTING_MIN <- 0.2
SPEC_ADV_THRESHOLD <- 0.2

segment_labels <- c(
  "1" = "seg1_Astroglia_branch",
  "2" = "seg2_CFuPN_branch",
  "3" = "seg3_CPN_branch",
  "4" = "seg4_GlialPrec_branch",
  "5" = "seg5_neuronal_trunk",
  "6" = "seg6_glial_trunk",
  "7" = "seg7_root"
)

# ── Helpers ─────────────────────────────────────────────────────────────────
extract_gene_symbol <- function(iso_names) {
  ifelse(grepl("-", iso_names), sub("^[^-]+-", "", iso_names), iso_names)
}

flag_mt_features <- function(feature_names, gene_symbols = extract_gene_symbol(feature_names)) {
  grepl("^MT-", gene_symbols, ignore.case = TRUE) |
    grepl("-MT-", feature_names, ignore.case = TRUE) |
    grepl("^MT-", feature_names, ignore.case = TRUE)
}

compute_tau <- function(x) {
  x <- as.numeric(x)
  if (any(is.na(x)) || max(x) <= 0) return(NA_real_)
  if (length(x) < 2) return(NA_real_)
  x_hat <- x / max(x)
  sum(1 - x_hat) / (length(x) - 1)
}

classify_tail <- function(x, threshold = SPEC_ADV_THRESHOLD) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x <= -threshold ~ "left_constitutive",
    x >= threshold ~ "right_lineage_specific",
    TRUE ~ "middle_tracks_gene"
  )
}

safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  cor(x[ok], y[ok])
}

build_atlas_phase1 <- function(query_seurat, expression_object) {
  atlas_cell_mask <- query_seurat$urd_in_scope &
    !is.na(query_seurat$matched_segment) &
    query_seurat$matched_segment_conf >= SEG_CONF_THRESH

  atlas_cell_ids <- colnames(query_seurat)[atlas_cell_mask]
  atlas_segments <- as.character(query_seurat$matched_segment[atlas_cell_mask])

  missing_cells <- setdiff(atlas_cell_ids, colnames(expression_object))
  if (length(missing_cells) > 0) {
    stop("No-MT expression object is missing ", length(missing_cells), " projected atlas cells.")
  }

  iso_data <- GetAssayData(expression_object, assay = "iso", layer = "data")[
    ,
    atlas_cell_ids,
    drop = FALSE
  ]

  iso_names <- rownames(iso_data)
  gene_symbols <- extract_gene_symbol(iso_names)
  is_mt <- flag_mt_features(iso_names, gene_symbols)

  if (any(is_mt)) {
    message("Removing ", sum(is_mt), " residual MT isoform rows before atlas rebuild.")
    iso_data <- iso_data[!is_mt, , drop = FALSE]
    iso_names <- rownames(iso_data)
    gene_symbols <- extract_gene_symbol(iso_names)
  }

  cells_by_segment <- split(seq_along(atlas_segments), atlas_segments)
  cells_by_segment <- cells_by_segment[names(cells_by_segment) %in% names(segment_labels)]

  n_isoforms_in_gene <- table(gene_symbols)[gene_symbols]

  atlas_phase1 <- tibble::tibble(
    transcript_id = iso_names,
    gene_symbol = gene_symbols,
    is_novel = grepl("^BambuTx", iso_names),
    n_isoforms_in_gene = as.integer(n_isoforms_in_gene)
  )

  n_atlas_cells <- ncol(iso_data)
  n_cells_detecting <- Matrix::rowSums(iso_data > 0)

  atlas_phase1$n_cells_detecting <- as.integer(n_cells_detecting)
  atlas_phase1$pct_detecting <- round(100 * n_cells_detecting / n_atlas_cells, 2)
  atlas_phase1$mean_expression <- as.numeric(round(Matrix::rowMeans(iso_data), 4))

  mean_expr_detecting <- numeric(nrow(iso_data))
  non_zero <- n_cells_detecting > 0
  mean_expr_detecting[non_zero] <- Matrix::rowSums(iso_data)[non_zero] / n_cells_detecting[non_zero]
  mean_expr_detecting[!non_zero] <- NA_real_
  atlas_phase1$mean_expr_detecting <- as.numeric(round(mean_expr_detecting, 4))

  for (seg_id in names(cells_by_segment)) {
    seg_label <- segment_labels[[seg_id]]
    seg_idx <- cells_by_segment[[seg_id]]
    iso_seg <- iso_data[, seg_idx, drop = FALSE]

    n_det_seg <- Matrix::rowSums(iso_seg > 0)
    atlas_phase1[[paste0("n_cells_detecting_", seg_label)]] <- as.integer(n_det_seg)
    atlas_phase1[[paste0("pct_detecting_", seg_label)]] <- as.numeric(round(100 * n_det_seg / length(seg_idx), 2))
    atlas_phase1[[paste0("mean_expr_", seg_label)]] <- as.numeric(round(Matrix::rowMeans(iso_seg), 4))
  }

  mean_cols <- paste0("mean_expr_", unname(segment_labels))
  mean_matrix <- as.matrix(atlas_phase1[, mean_cols])
  colnames(mean_matrix) <- unname(segment_labels)

  max_idx <- max.col(mean_matrix, ties.method = "first")
  max_val <- mean_matrix[cbind(seq_len(nrow(mean_matrix)), max_idx)]
  atlas_phase1$dominant_segment <- colnames(mean_matrix)[max_idx]
  atlas_phase1$dominant_segment[max_val == 0] <- NA_character_

  dom_pct_cols <- paste0("pct_detecting_", unname(segment_labels))
  dom_n_cols <- paste0("n_cells_detecting_", unname(segment_labels))

  pct_mat <- as.matrix(atlas_phase1[, dom_pct_cols])
  n_mat <- as.matrix(atlas_phase1[, dom_n_cols])
  colnames(pct_mat) <- unname(segment_labels)
  colnames(n_mat) <- unname(segment_labels)
  dom_col_idx <- match(atlas_phase1$dominant_segment, colnames(pct_mat))

  atlas_phase1$pct_in_dominant <- NA_real_
  atlas_phase1$n_cells_detecting_dominant <- NA_integer_
  ok_dom <- !is.na(dom_col_idx)
  atlas_phase1$pct_in_dominant[ok_dom] <- pct_mat[cbind(which(ok_dom), dom_col_idx[ok_dom])]
  atlas_phase1$n_cells_detecting_dominant[ok_dom] <- n_mat[cbind(which(ok_dom), dom_col_idx[ok_dom])]

  list(
    atlas = atlas_phase1,
    atlas_cell_ids = atlas_cell_ids,
    atlas_segments = atlas_segments,
    cells_by_segment = cells_by_segment
  )
}

add_specificity_scores <- function(atlas_phase1) {
  mean_cols <- paste0("mean_expr_", unname(segment_labels))
  expr_matrix <- as.matrix(atlas_phase1[, mean_cols])

  atlas_phase1$lineage_tau <- as.numeric(round(apply(expr_matrix, 1, compute_tau), 4))

  gene_expr_matrix <- rowsum(expr_matrix, group = atlas_phase1$gene_symbol)
  gene_tau <- apply(gene_expr_matrix, 1, compute_tau)

  atlas_phase1$gene_lineage_tau <- as.numeric(round(gene_tau[atlas_phase1$gene_symbol], 4))
  atlas_phase1$specificity_advantage <- as.numeric(round(
    atlas_phase1$lineage_tau - atlas_phase1$gene_lineage_tau,
    4
  ))

  atlas_phase1
}

make_advantage_df <- function(atlas_phase2) {
  atlas_phase2 |>
    dplyr::filter(
      pct_detecting >= PCT_DETECTING_MIN,
      mean_expr_detecting >= MEAN_EXPR_DETECTING_MIN,
      !is.na(specificity_advantage)
    ) |>
    dplyr::mutate(
      specificity_group = classify_tail(specificity_advantage),
      specificity_group = factor(
        specificity_group,
        levels = c("left_constitutive", "middle_tracks_gene", "right_lineage_specific")
      )
    )
}

summarise_groups <- function(df, label) {
  df |>
    dplyr::count(specificity_group, name = "n_isoforms") |>
    dplyr::mutate(
      analysis = label,
      pct_isoforms = round(100 * n_isoforms / sum(n_isoforms), 2)
    ) |>
    dplyr::select(analysis, specificity_group, n_isoforms, pct_isoforms)
}

compare_old_new <- function(old_atlas, new_atlas) {
  old_adv <- make_advantage_df(old_atlas) |>
    dplyr::select(
      transcript_id,
      old_gene_symbol = gene_symbol,
      old_lineage_tau = lineage_tau,
      old_gene_lineage_tau = gene_lineage_tau,
      old_specificity_advantage = specificity_advantage,
      old_group = specificity_group,
      old_dominant_segment = dominant_segment
    )

  new_adv <- make_advantage_df(new_atlas) |>
    dplyr::select(
      transcript_id,
      new_gene_symbol = gene_symbol,
      new_lineage_tau = lineage_tau,
      new_gene_lineage_tau = gene_lineage_tau,
      new_specificity_advantage = specificity_advantage,
      new_group = specificity_group,
      new_dominant_segment = dominant_segment
    )

  joined <- dplyr::full_join(old_adv, new_adv, by = "transcript_id") |>
    dplyr::mutate(
      in_old = !is.na(old_specificity_advantage),
      in_new = !is.na(new_specificity_advantage),
      group_stable = old_group == new_group,
      dominant_segment_stable = old_dominant_segment == new_dominant_segment,
      delta_specificity_advantage = new_specificity_advantage - old_specificity_advantage,
      delta_lineage_tau = new_lineage_tau - old_lineage_tau,
      delta_gene_lineage_tau = new_gene_lineage_tau - old_gene_lineage_tau
    )

  shared <- joined |>
    dplyr::filter(in_old, in_new)

  group_transition <- shared |>
    dplyr::count(old_group, new_group, name = "n_isoforms") |>
    dplyr::group_by(old_group) |>
    dplyr::mutate(pct_of_old_group = round(100 * n_isoforms / sum(n_isoforms), 2)) |>
    dplyr::ungroup()

  groups <- c("left_constitutive", "middle_tracks_gene", "right_lineage_specific")
  jaccard <- lapply(groups, function(g) {
    old_set <- old_adv$transcript_id[old_adv$old_group == g]
    new_set <- new_adv$transcript_id[new_adv$new_group == g]
    tibble::tibble(
      specificity_group = g,
      n_old = length(old_set),
      n_new = length(new_set),
      n_intersection = length(intersect(old_set, new_set)),
      n_union = length(union(old_set, new_set)),
      jaccard = n_intersection / n_union
    )
  }) |>
    dplyr::bind_rows()

  summary <- tibble::tibble(
    metric = c(
      "old_retained_isoforms",
      "new_retained_isoforms",
      "shared_retained_isoforms",
      "specificity_advantage_correlation",
      "lineage_tau_correlation",
      "gene_lineage_tau_correlation",
      "median_abs_delta_specificity_advantage",
      "mean_abs_delta_specificity_advantage",
      "pct_shared_same_group",
      "pct_shared_same_dominant_segment"
    ),
    value = c(
      nrow(old_adv),
      nrow(new_adv),
      nrow(shared),
      safe_cor(shared$old_specificity_advantage, shared$new_specificity_advantage),
      safe_cor(shared$old_lineage_tau, shared$new_lineage_tau),
      safe_cor(shared$old_gene_lineage_tau, shared$new_gene_lineage_tau),
      median(abs(shared$delta_specificity_advantage), na.rm = TRUE),
      mean(abs(shared$delta_specificity_advantage), na.rm = TRUE),
      100 * mean(shared$group_stable, na.rm = TRUE),
      100 * mean(shared$dominant_segment_stable, na.rm = TRUE)
    )
  )

  list(
    old_advantage_df = old_adv,
    new_advantage_df = new_adv,
    joined = joined,
    shared = shared,
    group_transition = group_transition,
    jaccard = jaccard,
    summary = summary
  )
}

# ── Main ─────────────────────────────────────────────────────────────────────
message("Loading projected query object: ", QUERY_FINAL_RDS)
query_seurat <- readRDS(QUERY_FINAL_RDS)

message("Loading current no-MT merged object: ", NO_MT_MERGED_QS)
no_mt_merged <- qs::qread(NO_MT_MERGED_QS)

message("Building atlas Phase 1 from no-MT iso assay...")
phase1_result <- build_atlas_phase1(query_seurat, no_mt_merged)
atlas_phase1_no_mt <- phase1_result$atlas

message("Adding Tau and specificity-advantage scores...")
atlas_phase2_no_mt <- add_specificity_scores(atlas_phase1_no_mt)
advantage_df_no_mt <- make_advantage_df(atlas_phase2_no_mt)

message("Loading old atlas for sensitivity comparison: ", OLD_ATLAS_RDS)
old_atlas <- readRDS(OLD_ATLAS_RDS)
old_atlas <- old_atlas[!grepl("^MT-", old_atlas[["gene_symbol"]]), ]

comparison <- compare_old_new(old_atlas, atlas_phase2_no_mt)

group_summary <- dplyr::bind_rows(
  summarise_groups(make_advantage_df(old_atlas), "old_atlas_after_mt_row_removal"),
  summarise_groups(advantage_df_no_mt, "new_no_mt_renormalized_iso")
)

run_summary <- tibble::tibble(
  parameter = c(
    "seg_conf_thresh",
    "pct_detecting_min",
    "mean_expr_detecting_min",
    "specificity_advantage_threshold",
    "n_query_cells",
    "n_atlas_cells",
    "n_isoforms_no_mt_assay",
    "n_atlas_phase2_isoforms",
    "n_advantage_df_isoforms",
    "n_residual_mt_isoforms_in_no_mt_assay"
  ),
  value = c(
    SEG_CONF_THRESH,
    PCT_DETECTING_MIN,
    MEAN_EXPR_DETECTING_MIN,
    SPEC_ADV_THRESHOLD,
    ncol(query_seurat),
    length(phase1_result$atlas_cell_ids),
    nrow(GetAssayData(no_mt_merged, assay = "iso", layer = "data")),
    nrow(atlas_phase2_no_mt),
    nrow(advantage_df_no_mt),
    sum(flag_mt_features(rownames(GetAssayData(no_mt_merged, assay = "iso", layer = "data"))))
  )
)

message("Writing outputs to: ", OUT_DIR)
saveRDS(atlas_phase1_no_mt, file.path(OUT_DIR, "atlas_phase1_no_mt_iso_renormalized.rds"))
saveRDS(atlas_phase2_no_mt, file.path(OUT_DIR, "atlas_phase2_no_mt_iso_renormalized.rds"))
saveRDS(advantage_df_no_mt, file.path(OUT_DIR, "advantage_df_no_mt_iso_renormalized.rds"))
saveRDS(comparison, file.path(OUT_DIR, "old_vs_no_mt_iso_specificity_comparison.rds"))

readr::write_csv(atlas_phase1_no_mt, file.path(OUT_DIR, "atlas_phase1_no_mt_iso_renormalized.csv"))
readr::write_csv(atlas_phase2_no_mt, file.path(OUT_DIR, "atlas_phase2_no_mt_iso_renormalized.csv"))
readr::write_csv(advantage_df_no_mt, file.path(OUT_DIR, "advantage_df_no_mt_iso_renormalized.csv"))
readr::write_csv(comparison$joined, file.path(OUT_DIR, "old_vs_no_mt_iso_feature_level_comparison.csv"))
readr::write_csv(comparison$summary, file.path(OUT_DIR, "old_vs_no_mt_iso_summary.csv"))
readr::write_csv(comparison$group_transition, file.path(OUT_DIR, "old_vs_no_mt_iso_group_transitions.csv"))
readr::write_csv(comparison$jaccard, file.path(OUT_DIR, "old_vs_no_mt_iso_tail_jaccard.csv"))
readr::write_csv(group_summary, file.path(OUT_DIR, "old_vs_no_mt_iso_group_sizes.csv"))
readr::write_csv(run_summary, file.path(OUT_DIR, "run_summary.csv"))

readr::write_csv(
  advantage_df_no_mt |>
    dplyr::filter(specificity_group == "left_constitutive"),
  file.path(OUT_DIR, "left_tail_constitutive_no_mt_iso.csv")
)
readr::write_csv(
  advantage_df_no_mt |>
    dplyr::filter(specificity_group == "middle_tracks_gene"),
  file.path(OUT_DIR, "middle_tracks_gene_no_mt_iso.csv")
)
readr::write_csv(
  advantage_df_no_mt |>
    dplyr::filter(specificity_group == "right_lineage_specific"),
  file.path(OUT_DIR, "right_tail_lineage_specific_no_mt_iso.csv")
)

message("\n=== No-MT specificity rebuild complete ===")
print(run_summary)
message("\n=== Old vs no-MT summary ===")
print(comparison$summary)
message("\n=== Tail Jaccard ===")
print(comparison$jaccard)
