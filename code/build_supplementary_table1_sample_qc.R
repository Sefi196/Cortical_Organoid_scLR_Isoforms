#!/usr/bin/env Rscript

base_dir <- "."
out_dir <- file.path(base_dir, "output/supllimetary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(qs)
  library(dplyr)
  library(tibble)
})

samples <- c("org_1A", "org_1B", "org_3A", "org_3B", "org_3C", "org_6A", "org_6B", "org_6C")

parse_num <- function(x) as.numeric(gsub(",", "", x))
first_match <- function(lines, pattern) {
  hit <- grep(pattern, lines, value = TRUE)
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}
extract_first_number <- function(x) {
  if (is.na(x)) return(NA_real_)
  m <- regmatches(x, regexpr("[0-9][0-9,]*", x))
  if (length(m) == 0) return(NA_real_)
  parse_num(m)
}
extract_percent <- function(x) {
  if (is.na(x)) return(NA_real_)
  m <- regmatches(x, regexpr("[0-9]+\\.?[0-9]*(?=%)", x, perl = TRUE))
  if (length(m) == 0) return(NA_real_)
  as.numeric(m)
}
metric_value <- function(df, metric) {
  out <- df$Value[df$Metric == metric]
  if (length(out) == 0) return(NA_real_)
  suppressWarnings(as.numeric(out[1]))
}

parse_blaze_summary <- function(sample_id) {
  path <- file.path(base_dir, "data/blaze_outs", sample_id, "summary.txt")
  if (!file.exists(path)) stop("Missing BLAZE summary: ", path, call. = FALSE)
  lines <- readLines(path, warn = FALSE)

  total_line <- first_match(lines, "^Total reads:")
  reads_in_cells_line <- first_match(lines, "^Total reads in cells:")
  unambig_line <- first_match(lines, "Reads with unambiguous polyT")
  unambig_value_line <- lines[grep("Reads with unambiguous polyT", lines)[1] + 1]
  q15_line <- first_match(lines, "Q>=15")
  no_poly_line <- first_match(lines, "no polyT and adapter positions found:")
  both_end_line <- first_match(lines, "polyT and adapter positions found in both end")
  multi_poly_line <- first_match(lines, "multiple polyT and adapter found")
  cells_line <- first_match(lines, "Identified # of cells")

  total_reads <- extract_first_number(total_line)
  reads_in_cells <- extract_first_number(reads_in_cells_line)
  tibble(
    total_pass_reads_input = total_reads,
    blaze_unambiguous_polyT_adapter_reads = extract_first_number(unambig_value_line),
    blaze_unambiguous_polyT_adapter_percent = extract_percent(unambig_value_line),
    blaze_putative_bc_q15_reads = extract_first_number(q15_line),
    blaze_no_polyT_adapter_reads = extract_first_number(lines[grep("no polyT and adapter positions found:", lines)[1] + 1]),
    blaze_both_end_polyT_adapter_reads = extract_first_number(lines[grep("polyT and adapter positions found in both end", lines)[1] + 1]),
    blaze_multiple_polyT_adapter_reads = extract_first_number(lines[grep("multiple polyT and adapter found", lines)[1] + 1]),
    blaze_identified_cells = extract_first_number(cells_line),
    blaze_reads_in_cells = reads_in_cells,
    blaze_reads_in_cells_percent = extract_percent(reads_in_cells_line),
    blaze_saturation_curve_file = file.path("data/blaze_outs", sample_id, paste0(sample_id, "_saturation_curve.png")),
    blaze_knee_plot_file = file.path("data/blaze_outs", sample_id, "knee_plot.png")
  )
}

qc_row <- function(sample_id) {
  qs_path <- file.path(base_dir, "output/qc", sample_id, paste0(sample_id, "_qc_results.qs"))
  if (!file.exists(qs_path)) stop("Missing QC result object: ", qs_path, call. = FALSE)
  qc <- qread(qs_path)
  metrics <- qc$summary_metrics_df
  if (is.null(metrics)) stop("Missing summary_metrics_df in: ", qs_path, call. = FALSE)

  blaze <- parse_blaze_summary(sample_id)

  cells_before <- metric_value(metrics, "Cells_before_QC")
  cells_post_qc <- metric_value(metrics, "Cells_after_QC")
  cells_after_doublet <- metric_value(metrics, "Cells_after_doublet_removal")
  doublets <- cells_post_qc - cells_after_doublet
  final_meta <- qc$singlet_seurat_object@meta.data
  mean_ncount_final <- if ("nCount_RNA" %in% colnames(final_meta)) mean(final_meta$nCount_RNA, na.rm = TRUE) else NA_real_
  mean_nfeature_final <- if ("nFeature_RNA" %in% colnames(final_meta)) mean(final_meta$nFeature_RNA, na.rm = TRUE) else NA_real_
  mean_percent_mt_final <- if ("percent.mt" %in% colnames(final_meta)) mean(final_meta$percent.mt, na.rm = TRUE) else NA_real_

  tibble(
    sample_id = sample_id,
    timepoint = sub("org_([0-9]+).*", "\\1_month", sample_id),
    replicate = sub("org_[0-9]+", "", sample_id),
    cells_before_QC = cells_before,
    cells_after_QC_before_doublet_removal = cells_post_qc,
    cells_after_QC = cells_after_doublet,
    cells_removed_by_QC = cells_before - cells_post_qc,
    doublets_removed = doublets,
    pct_cells_retained_after_QC_and_doublet = round(100 * cells_after_doublet / cells_before, 2),
    median_reads_per_cell_before_QC = metric_value(metrics, "Median_nCount_before_QC"),
    median_reads_per_cell_post_QC = metric_value(metrics, "Median_nCount_post_QC"),
    median_reads_per_cell_after_QC = metric_value(metrics, "Median_nCount_after_doublet_removal"),
    mean_reads_per_cell_after_QC = round(mean_ncount_final, 2),
    median_features_per_cell_before_QC = metric_value(metrics, "Median_nFeature_before_QC"),
    median_features_per_cell_post_QC = metric_value(metrics, "Median_nFeature_post_QC"),
    median_features_per_cell_after_QC = metric_value(metrics, "Median_nFeature_after_doublet_removal"),
    mean_features_per_cell_after_QC = round(mean_nfeature_final, 2),
    median_percent_MT_before_QC = metric_value(metrics, "Median_percent_mt_before_QC"),
    median_percent_MT_post_QC = metric_value(metrics, "Median_percent_mt_post_QC"),
    median_percent_MT_after_QC = metric_value(metrics, "Median_percent_mt_after_doublet_removal"),
    mean_percent_MT_after_QC = round(mean_percent_mt_final, 4),
    qc_results_file = file.path("output/qc", sample_id, paste0(sample_id, "_qc_results.qs"))
  ) %>% bind_cols(blaze) %>%
    mutate(
      blaze_used_reads_percent_of_total = blaze_unambiguous_polyT_adapter_percent,
      reads_in_cells_per_final_cell = round(blaze_reads_in_cells / cells_after_QC, 1),
      pass_reads_per_final_cell = round(total_pass_reads_input / cells_after_QC, 1)
    )
}

sample_table <- bind_rows(lapply(samples, qc_row))

numeric_cols <- names(sample_table)[vapply(sample_table, is.numeric, logical(1))]
total_row <- sample_table %>%
  summarise(across(all_of(numeric_cols), ~ if (all(is.na(.x))) NA_real_ else sum(.x, na.rm = TRUE))) %>%
  mutate(
    sample_id = "TOTAL",
    timepoint = "all",
    replicate = NA_character_,
    qc_results_file = NA_character_,
    blaze_saturation_curve_file = NA_character_,
    blaze_knee_plot_file = NA_character_
  ) %>%
  select(names(sample_table))

# For percentage and per-cell columns, a summed total is not meaningful.
total_row <- total_row %>%
  mutate(
    pct_cells_retained_after_QC_and_doublet = round(100 * cells_after_QC / cells_before_QC, 2),
    blaze_unambiguous_polyT_adapter_percent = round(100 * blaze_unambiguous_polyT_adapter_reads / total_pass_reads_input, 2),
    blaze_reads_in_cells_percent = round(100 * blaze_reads_in_cells / total_pass_reads_input, 2),
    blaze_used_reads_percent_of_total = blaze_unambiguous_polyT_adapter_percent,
    reads_in_cells_per_final_cell = round(blaze_reads_in_cells / cells_after_QC, 1),
    pass_reads_per_final_cell = round(total_pass_reads_input / cells_after_QC, 1),
    across(matches("^(mean|median)_"), ~ NA_real_)
  )

output_table <- bind_rows(sample_table, total_row)

csv_path <- file.path(out_dir, "Supplementary_Table_1_sample_QC_sequencing_summary.csv")
tsv_path <- file.path(out_dir, "Supplementary_Table_1_sample_QC_sequencing_summary.tsv")
readme_path <- file.path(out_dir, "Supplementary_Table_1_sample_QC_sequencing_summary_README.txt")

write.csv(output_table, csv_path, row.names = FALSE)
write.table(output_table, tsv_path, sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(c(
  "Supplementary Table 1: per-sample sequencing, BLAZE, and QC summary.",
  "Rows are organoid samples plus a TOTAL row.",
  "BLAZE metrics are parsed from data/blaze_outs/<sample>/summary.txt.",
  "QC metrics are parsed from output/qc/<sample>/<sample>_qc_results.qs, specifically qc_res$summary_metrics_df.",
  "cells_after_QC is after doublet removal; cells_after_QC_before_doublet_removal is retained for transparency.",
  "total_pass_reads_input corresponds to Total reads reported by BLAZE summary.txt.",
  "blaze_unambiguous_polyT_adapter_reads is the BLAZE used/read-pass category: reads with unambiguous polyT and adapter positions found.",
  "blaze_reads_in_cells is Total reads in cells from BLAZE.",
  "Saturation and knee plot columns point to the per-sample image files rather than embedding image-derived numeric values."
), readme_path)

message("Wrote: ", csv_path)
message("Wrote: ", tsv_path)
message("Wrote: ", readme_path)
print(output_table %>% select(sample_id, cells_before_QC, cells_after_QC, median_reads_per_cell_after_QC, median_features_per_cell_after_QC, median_percent_MT_after_QC, total_pass_reads_input, blaze_unambiguous_polyT_adapter_reads, blaze_reads_in_cells))
