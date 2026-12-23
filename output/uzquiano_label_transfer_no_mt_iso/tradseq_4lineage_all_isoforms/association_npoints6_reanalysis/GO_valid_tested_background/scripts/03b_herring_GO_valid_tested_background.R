# =============================================================================
# GO-BACKGROUND RERUN (GO_valid_tested_background, 2026-09-24).
# Copy of ../../scripts/03_herring_style_lineage_specific_isoform_trends.R with exactly these edits:
#   1. OUT -> association_npoints6_reanalysis/GO_valid_tested_background/herring_style_lineage_specific_isoform_trends
#      Its checkpoints/ holds SYMLINKS to the reanalysis Ward trees and cell-type count cache, so the
#      Ward trees are loaded, not recomputed; modules are cut at the same k and are identical.
#   2. GO universe per lineage = all genes represented by isoforms with a valid (non-NA) nPoints = 6
#      lineage-specific association test (was: genes of the significant temporal isoforms).
#   3. enrichGO maxGSSize 500 -> 1000 (requested, so broad RNA-processing terms are testable).
# Background gene lists are written to tables/07b_GO_background_genes_<lineage>.csv.
# =============================================================================
# =============================================================================
# REANALYSIS COPY (association_npoints6_reanalysis, 2026-09-24).
# Verbatim copy of ../../herring_style_lineage_specific_isoform_trends/
# herring_style_lineage_specific_isoform_trends.R with exactly three edits:
#   1. CURVE_CHECKPOINT -> association_npoints6_reanalysis/checkpoints/joint_scaled_curves_100points.rds
#      (curves for the associationTest nPoints = 6 hits; built by 02_extract_curves.R, same recipe).
#   2. OUT -> association_npoints6_reanalysis/herring_style_lineage_specific_isoform_trends
#      (so no original output, tree or cache is read or overwritten).
#   3. K_OVERRIDE fixes Astroglia = 7 and GlialPrec = 3, the k the original run selected, so module
#      counts are identical across the old and new analyses (CFuPN/CPN were already fixed at 8).
#      The silhouette diagnostics and automatic_k are still written for comparison.
# Clustering method, seed, ordering, GO background rule and all plotting are unchanged.
# =============================================================================
# =============================================================================
# Herring-style temporal isoform trends, clustered separately by lineage
#
# This is a downstream analysis. It does not refit tradeSeq.
#
# For each lineage independently it:
#   1. uses default associationTest FDR-significant transcript-lineage curves;
#   2. clusters the fitted curve shapes with Ward.D2 / Euclidean distance;
#   3. chooses k independently by sampled silhouette (editable override below);
#   4. identifies representative isoforms nearest each trend mean;
#   5. runs GO BP, GO MF and GO CC enrichment against all temporal-hit genes
#      from the same lineage;
#   6. summarises isoform lineage tau and whether genes contribute significant
#      isoforms to one or multiple temporal modules;
#   7. shows the lineage-compatible original Seurat cell types that dominate
#      each module's normalized expression signal.
#
# Cell-type expression domains are defined explicitly. Cell types must have
# substantial effective weight in the lineage. Each isoform's lineage-weighted
# pseudobulk CPM is normalized across compatible cell types before module
# averaging, so the bar reports expression-domain share without allowing a few
# abundant transcripts or discordant cell-type labels to dominate.
#
# Required upstream output:
#   herring_style_joint_isoform_trends/checkpoints/
#     joint_scaled_curves_100points.rds
# =============================================================================


# =============================================================================
# 1. PACKAGES, PATHS, AND EDITABLE PARAMETERS
# =============================================================================

required_packages <- c(
  "Seurat", "qs", "Matrix", "SummarizedExperiment", "ggplot2",
  "patchwork", "cluster", "scales"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing required packages: ", paste(missing_packages, collapse = ", "),
    ". Install them in the HPC project library and rerun."
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

ROOT <- paste0(
  ".",   # run from the project folder
  ""
)
SOURCE_OUT <- file.path(
  ROOT,
  "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms"
)
JOINT_OUT <- file.path(SOURCE_OUT, "herring_style_joint_isoform_trends")

REANALYSIS_OUT <- file.path(SOURCE_OUT, "association_npoints6_reanalysis")
CURVE_CHECKPOINT <- file.path(
  REANALYSIS_OUT,
  "checkpoints/joint_scaled_curves_100points.rds"
)
INPUT_FILE <- file.path(SOURCE_OUT, "full_4lineage_inputs.rds")
SCE_FILE <- file.path(SOURCE_OUT, "full_sce_4lineage_all_isoforms.rds")
ANNOTATION_FILE <- file.path(SOURCE_OUT, "full_isoform_input_manifest.csv")
QUERY_FILE <- file.path(
  ROOT,
  "output/uzquiano_label_transfer_new/query_seurat_FINAL.rds"
)
MERGED_FILE <- file.path(
  ROOT,
  "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"
)
DEFAULT_SQANTI_FILE <- file.path(
  ROOT,
  "output/sqanti/remove_unknownstrand_classification_no_mt.txt"
)
SQANTI_FILE <- Sys.getenv("SQANTI_ANNOTATION_FILE", unset = DEFAULT_SQANTI_FILE)

OUT <- file.path(REANALYSIS_OUT, "GO_valid_tested_background", "herring_style_lineage_specific_isoform_trends")
TABLE_OUT <- file.path(OUT, "tables")
FIGURE_OUT <- file.path(OUT, "figures")
CHECKPOINT_OUT <- file.path(OUT, "checkpoints")
dir.create(TABLE_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(CHECKPOINT_OUT, recursive = TRUE, showWarnings = FALSE)
CELL_TYPE_COUNT_CACHE <- file.path(
  CHECKPOINT_OUT,
  "lineage_cell_type_selected_isoform_counts.qs"
)

LINEAGE_NAMES <- c("CFuPN", "CPN", "Astroglia", "GlialPrec")
LINEAGE_COLOURS <- c(
  CFuPN = "#377EB8",
  CPN = "#4DAF4A",
  Astroglia = "#E41A1C",
  GlialPrec = "#984EA3"
)

# Leave NULL to auto-detect the original Seurat cell-type metadata column.
# If the printed choice is wrong, replace NULL with the exact column name and
# rerun, for example CELL_TYPE_COLUMN <- "cell_type".
CELL_TYPE_COLUMN <- NULL

N_POINTS <- 100L
K_RANGE <- 2:12
MIN_MODULE_SIZE <- 50L
SILHOUETTE_SAMPLE_SIZE <- 2500L
MAX_CURVES_DRAWN_PER_MODULE <- 250L
TOP_REPRESENTATIVES <- 3L
TOP_TERMS_PER_SOURCE <- 2L
N_EXAMPLE_GENES_PER_LINEAGE <- 5L
MAX_EXAMPLE_ISOFORMS_PER_GENE <- 8L
GO_FDR_CUTOFF <- 0.05
MIN_GO_INPUT_GENES <- 10L
HIGH_TAU_CUTOFF <- 0.80
UTR_PLOT_MAX_BP <- 100000

# The distribution panels follow the Figure 3 segment-marker layout: binned
# bars over the plotted range, a smoothed density outline on top, a dashed
# line at the lineage-wide median that every module is read against, and the
# module median printed on its own row.
DISTRIBUTION_BINS <- 34L
DISTRIBUTION_HALF_HEIGHT <- 0.26

# A pointwise 95% confidence interval on a module mean is built from hundreds
# to thousands of member curves, so its true half-width here is 0.006-0.05 on
# the 0-1 scaled-expression axis and renders thinner than one line width. It is
# drawn at this floor so that it stays visible. The true per-module maximum
# half-width is written to the module summary table and stated in the caption,
# so the floor never has to be inferred from the picture.
CENTRE_CI_MIN_HALF_WIDTH <- 0.010
# The pale ribbon behind it is the member-curve spread, which is what actually
# shows whether a module is a tight programme or a loose one.
CENTRE_SPREAD_PROBS <- c(0.25, 0.75)
MIN_CELLS_PER_CELL_TYPE <- 10L
# A cell type is allowed in a lineage when at least this fraction of its total
# effective tradeSeq lineage weight belongs to that lineage. Root/progenitor
# types shared across four lineages have an expected share near 0.25 and remain
# eligible, while an astrocyte-specific type should not appear in CPN merely
# because a few discordantly labelled cells fall on that path.
MIN_LINEAGE_WEIGHT_SHARE_FOR_CELL_TYPE <- 0.20
MIN_RELATIVE_TO_MAX_LINEAGE_SHARE <- 0.50
# The two rules above ask "does this lineage OWN this cell type", which a
# lineage that never owns a progenitor identity can never satisfy. GlialPrec is
# exactly that case: aRG is owned by CFuPN and oRG by Astroglia, so GlialPrec
# was left with Oligo progenitors alone, one column that row-normalization
# forced to 100% in every module. The rule below is the complementary one -
# "does this lineage demonstrably pass THROUGH this cell type" - measured as the
# cell type's share of that lineage's own total effective weight. A cell type is
# retained when either rule holds, so shared progenitors re-enter every lineage
# that traverses them (this also restores IPs to CFuPN) without letting a
# lineage-restricted identity leak in on a handful of discordant cells.
# Raised from 0.02 to 0.03 on 2026-09-22. At 0.02 three cell types cleared the
# bar by a hair and none of them belonged: Oligo progenitors in Astroglia
# (2.76% of the lineage's weight, 43 cells, only 0.30 of its strongest lineage
# share), Progenitors neurons in CPN (2.63%) and Newborn CFuPNs in CPN (2.03%).
# Because the cell-state bar renormalizes across whatever is retained, Oligo
# progenitors was drawn as 14-22% of every Astroglia module. At 0.03 those three
# drop out and everything the rule exists for is untouched - GlialPrec keeps aRG
# (25.7%), aRG cycling (18.8%) and oRG (11.6%), CFuPN keeps IPs (6.7%). The
# choice is not on a knife edge: 0.03, 0.04 and 0.05 all retain the same sets.
MIN_SHARE_OF_LINEAGE_WEIGHT <- 0.03
# Hard floor, so a lineage can never again be drawn against a single column.
MIN_CELL_TYPES_PER_LINEAGE <- 3L
SEED <- 176201L

# Leave NA for automatic silhouette selection. Each lineage is selected
# independently. Set an integer only after inspecting its diagnostic PDF.
K_OVERRIDE <- c(
  # The four-module solutions visibly retain multiple timing patterns within
  # their largest modules. Eight is used as the selected descriptive
  # resolution for both neuronal lineages.
  CFuPN = 8L,
  CPN = 8L,
  # Reanalysis: fixed at the k the original run selected automatically.
  Astroglia = 7L,
  GlialPrec = 3L
)

K_SHAPE_PREVIEW <- c(4L, 6L, 8L, 10L)

# A global silhouette optimum commonly returns k = 2 here because the largest
# source of variation is the broad increasing-versus-decreasing split.  That is
# useful as a summary, but it hides delayed, early and transient subpatterns.
# For the descriptive Herring-style panels, select the best-supported k at or
# above this modest lineage-specific floor. The full k = 2:12 diagnostics are
# still written, and K_OVERRIDE remains available for a final manual choice.
MIN_DESCRIPTIVE_K <- c(
  CFuPN = 4L,
  CPN = 4L,
  Astroglia = 4L,
  GlialPrec = 3L
)

CLASS_COLOURS <- c(
  "transient up" = "#B2182B",
  "early up" = "#F4A261",
  "mid up" = "#E76F51",
  "late up" = "#D95F02",
  "transient down" = "#B39B00",
  "early down" = "#67A9CF",
  "mid down" = "#2C7FB8",
  "late down" = "#2166AC",
  "complex/weak" = "#777777"
)

say <- function(...) {
  cat(sprintf(...), "\n", sep = "")
  flush.console()
}


# =============================================================================
# 2. HELPERS
# =============================================================================

bind_nonempty <- function(x) {
  x <- x[vapply(x, nrow, integer(1)) > 0L]
  if (length(x) == 0L) return(data.frame())
  result <- do.call(rbind, x)
  rownames(result) <- NULL
  result
}

first_present <- function(candidates, available) {
  found <- candidates[candidates %in% available]
  if (length(found) == 0L) NA_character_ else found[[1]]
}

canonical_transcript_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\|.*$", "", x)
  x <- sub("[[:space:]].*$", "", x)
  enst <- grepl("^ENST[0-9]+", x)
  x[enst] <- sub(
    "^(ENST[0-9]+(?:\\.[0-9]+)?).*$",
    "\\1",
    x[enst],
    perl = TRUE
  )
  bambu <- grepl("^BambuTx[0-9]+", x)
  x[bambu] <- sub(
    "^(BambuTx[0-9]+).*$",
    "\\1",
    x[bambu],
    perl = TRUE
  )
  x
}

match_transcript_ids <- function(query_ids, reference_ids) {
  query_ids <- as.character(query_ids)
  reference_ids <- as.character(reference_ids)
  index <- match(query_ids, reference_ids)
  method <- ifelse(!is.na(index), "exact", "unmatched")
  
  match_unique_keys <- function(query_key, reference_key, rows) {
    unique_reference <- !duplicated(reference_key) &
      !duplicated(reference_key, fromLast = TRUE)
    lookup_keys <- reference_key[unique_reference]
    lookup_rows <- which(unique_reference)
    candidate <- match(query_key[rows], lookup_keys)
    mapped <- !is.na(candidate)
    answer <- rep(NA_integer_, length(rows))
    answer[mapped] <- lookup_rows[candidate[mapped]]
    answer
  }
  
  rows <- which(is.na(index))
  if (length(rows) > 0L) {
    query_key <- canonical_transcript_id(query_ids)
    reference_key <- canonical_transcript_id(reference_ids)
    mapped <- match_unique_keys(query_key, reference_key, rows)
    accepted <- !is.na(mapped)
    index[rows[accepted]] <- mapped[accepted]
    method[rows[accepted]] <- "canonical"
  }
  
  rows <- which(is.na(index))
  if (length(rows) > 0L) {
    query_key <- sub(
      "\\.[0-9]+$", "", canonical_transcript_id(query_ids)
    )
    reference_key <- sub(
      "\\.[0-9]+$", "", canonical_transcript_id(reference_ids)
    )
    mapped <- match_unique_keys(query_key, reference_key, rows)
    accepted <- !is.na(mapped)
    index[rows[accepted]] <- mapped[accepted]
    method[rows[accepted]] <- "canonical_without_version"
  }
  
  list(index = index, method = method)
}

read_table_auto <- function(path) {
  first_line <- readLines(path, n = 1L, warn = FALSE)
  separator <- if (grepl("\t", first_line, fixed = TRUE)) "\t" else ","
  read.table(
    path,
    header = TRUE,
    sep = separator,
    quote = "\"",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

# Fig 3 segment-marker style distribution row. Returns the pieces of one
# panel rather than a single polygon, because the Figure 3 panels read the way
# they do by layering three things that a violin collapses into one outline:
#   bars       proportion of the module's isoforms in each equal-width bin of
#              the plotted (already transformed) axis, scaled so the tallest
#              bin fills the row
#   line       smoothed density over the same range, on the same scale
#   background the median over every isoform in the lineage, drawn once per
#              panel as a dashed vertical rule so each module is read as a
#              shift away from the lineage rather than in isolation
# `label_value` is printed per row in the ORIGINAL units, so callers pass the
# untransformed module median (the transform is for the axis only).
make_distribution_panel_data <- function(
    metadata,
    value_column,
    modules,
    display_y,
    transform = identity,
    from,
    to,
    label_value = NULL,
    label_format = function(x) format(round(x), big.mark = ","),
    n_bins = DISTRIBUTION_BINS,
    half_height = DISTRIBUTION_HALF_HEIGHT) {
  breaks <- seq(from, to, length.out = n_bins + 1L)
  bar_rows <- list()
  line_rows <- list()
  label_rows <- list()
  all_values <- numeric(0)
  
  for (module_name in modules) {
    values <- suppressWarnings(as.numeric(
      metadata[metadata$module == module_name, value_column]
    ))
    values <- transform(values[is.finite(values)])
    values <- values[is.finite(values)]
    if (length(values) == 0L) next
    # Clamp rather than drop, so the printed n and the drawn area agree and a
    # long tail beyond the axis limit stays visible in the last bin.
    values <- pmin(pmax(values, from), to)
    all_values <- c(all_values, values)
    centre_y <- display_y[[module_name]]
    baseline <- centre_y - half_height
    
    binned <- cut(values, breaks = breaks, include.lowest = TRUE)
    counts <- as.integer(table(binned))
    proportion <- counts / sum(counts)
    scale_to <- max(proportion)
    if (!is.finite(scale_to) || scale_to <= 0) next
    keep <- counts > 0L
    bar_rows[[module_name]] <- data.frame(
      module = module_name,
      xmin = head(breaks, -1L)[keep],
      xmax = tail(breaks, -1L)[keep],
      ymin = baseline,
      ymax = baseline + 2 * half_height * proportion[keep] / scale_to,
      proportion = proportion[keep],
      stringsAsFactors = FALSE
    )
    
    if (length(unique(values)) >= 2L) {
      estimate <- stats::density(values, from = from, to = to, n = 256)
      density_max <- max(estimate$y)
      if (is.finite(density_max) && density_max > 0) {
        line_rows[[module_name]] <- data.frame(
          module = module_name,
          x = estimate$x,
          y = baseline + 2 * half_height * estimate$y / density_max,
          stringsAsFactors = FALSE
        )
      }
    }
    
    if (!is.null(label_value)) {
      value <- label_value[[module_name]]
      if (is.finite(value)) {
        label_rows[[module_name]] <- data.frame(
          module = module_name,
          x = from + 0.5 * (to - from),
          y = centre_y + half_height + 0.10,
          label = paste0("median ", label_format(value)),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  
  list(
    bars = bind_nonempty(bar_rows),
    line = bind_nonempty(line_rows),
    labels = bind_nonempty(label_rows),
    background_median = if (length(all_values) > 0L) {
      stats::median(all_values)
    } else {
      NA_real_
    }
  )
}

# Assembles one distribution panel from the pieces above. Kept as a function so
# tau, 5' UTR, 3' UTR and CDS are guaranteed to be drawn identically.
build_distribution_panel <- function(
    pieces,
    n_modules,
    colour_by_module,
    fill_colours,
    x_breaks,
    x_labels,
    x_limits,
    x_title,
    panel_title,
    panel_subtitle = NULL,
    empty_label = "No values") {
  plot <- ggplot()
  if (nrow(pieces$bars) > 0L) {
    bars <- pieces$bars
    bars$trend_class <- unname(colour_by_module[bars$module])
    plot <- plot + geom_rect(
      data = bars,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
          fill = trend_class),
      colour = NA,
      alpha = 0.45
    )
  }
  if (nrow(pieces$line) > 0L) {
    line <- pieces$line
    line$trend_class <- unname(colour_by_module[line$module])
    plot <- plot + geom_line(
      data = line,
      aes(x = x, y = y, group = module, colour = trend_class),
      linewidth = 0.42
    )
  }
  if (is.finite(pieces$background_median)) {
    plot <- plot + geom_vline(
      xintercept = pieces$background_median,
      linetype = "22",
      linewidth = 0.32,
      colour = "grey25"
    )
  }
  if (nrow(pieces$labels) > 0L) {
    plot <- plot + geom_text(
      data = pieces$labels,
      aes(x = x, y = y, label = label),
      size = 1.85,
      colour = "grey25",
      vjust = 0
    )
  }
  if (nrow(pieces$bars) == 0L) {
    plot <- plot + annotate(
      "text",
      x = mean(x_limits),
      y = (n_modules + 1) / 2,
      label = empty_label,
      size = 2.5
    )
  }
  plot +
    scale_fill_manual(values = fill_colours, drop = FALSE, guide = "none") +
    scale_colour_manual(values = fill_colours, drop = FALSE, guide = "none") +
    scale_x_continuous(
      breaks = x_breaks, labels = x_labels,
      limits = x_limits, expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = unname(display_y[summary$module]),
      labels = summary$module,
      limits = c(0.4, n_modules + 0.6),
      expand = c(0, 0)
    ) +
    labs(x = x_title, y = NULL, title = panel_title, subtitle = panel_subtitle) +
    theme_classic(base_size = 8) +
    theme(
      axis.text.y = element_blank(), axis.ticks.y = element_blank(),
      plot.title = element_text(size = 10, face = "bold"),
      plot.subtitle = element_text(size = 6.5, colour = "grey30")
    )
}

validate_ggplot <- function(plot, label) {
  tryCatch(
    {
      ggplot2::ggplot_build(plot)
      invisible(plot)
    },
    error = function(error) {
      stop(
        "Plot validation failed for ", label, ": ",
        conditionMessage(error),
        call. = FALSE
      )
    }
  )
}

find_lineage_pvalue_column <- function(test_table, lineage_index) {
  candidates <- c(
    paste0("pvalue_", lineage_index),
    paste0("pvalue_lineage", lineage_index)
  )
  found <- intersect(candidates, colnames(test_table))
  if (length(found) != 1L) {
    stop(
      "Could not identify the association p-value column for lineage ",
      lineage_index, ". Available columns: ",
      paste(colnames(test_table), collapse = ", ")
    )
  }
  found
}

choose_metadata_column <- function(metadata, requested = NULL) {
  if (!is.null(requested)) {
    if (!requested %in% colnames(metadata)) {
      stop("CELL_TYPE_COLUMN is absent from query metadata: ", requested)
    }
    return(requested)
  }
  candidates <- c(
    "cell_type", "celltype", "cell.type", "cell_type_original",
    "original_cell_type", "broad_cell_type", "celltype_major",
    "predicted_cell_type", "predicted.celltype", "predicted.id",
    "cell_identity", "cell_identity_original", "annotation",
    "seurat_clusters"
  )
  lower <- tolower(colnames(metadata))
  hit <- match(tolower(candidates), lower, nomatch = 0L)
  hit <- hit[hit > 0L]
  if (length(hit) == 0L) {
    stop(
      "Could not auto-detect an original Seurat cell-type column. Available ",
      "columns were written to available_query_metadata_columns.csv. Set ",
      "CELL_TYPE_COLUMN near the top of this script and rerun."
    )
  }
  colnames(metadata)[hit[[1]]]
}

mean_curve_by_cluster <- function(curves, clusters, ids = NULL) {
  if (is.null(ids)) ids <- sort(unique(clusters))
  result <- t(vapply(ids, function(id) {
    colMeans(curves[clusters == id, , drop = FALSE])
  }, numeric(ncol(curves))))
  rownames(result) <- as.character(ids)
  result
}

maximum_centre_correlation <- function(centres) {
  if (nrow(centres) < 2L) return(NA_real_)
  centre_correlation <- suppressWarnings(cor(t(centres)))
  values <- centre_correlation[upper.tri(centre_correlation)]
  values <- values[is.finite(values)]
  if (length(values) == 0L) return(NA_real_)
  max(values)
}

classify_curve <- function(curve, threshold = 0.20) {
  n <- length(curve)
  edge_n <- max(2L, floor(n * 0.10))
  start <- mean(curve[seq_len(edge_n)])
  end <- mean(curve[(n - edge_n + 1L):n])
  peak_position <- which.max(curve)
  dip_position <- which.min(curve)
  interior_peak <- peak_position > edge_n && peak_position <= n - edge_n
  interior_dip <- dip_position > edge_n && dip_position <= n - edge_n
  peak_prominence <- max(curve) - max(start, end)
  dip_prominence <- min(start, end) - min(curve)
  net_change <- end - start
  if (interior_peak && peak_prominence >= threshold) {
    "transient up"
  } else if (interior_dip && dip_prominence >= threshold) {
    "transient down"
  } else if (net_change >= threshold) {
    change_position <- which.max(diff(curve)) / (n - 1)
    if (change_position <= 1 / 3) {
      "early up"
    } else if (change_position >= 2 / 3) {
      "late up"
    } else {
      "mid up"
    }
  } else if (net_change <= -threshold) {
    change_position <- which.min(diff(curve)) / (n - 1)
    if (change_position <= 1 / 3) {
      "early down"
    } else if (change_position >= 2 / 3) {
      "late down"
    } else {
      "mid down"
    }
  } else {
    "complex/weak"
  }
}

ratio_to_numeric <- function(x) {
  vapply(strsplit(as.character(x), "/", fixed = TRUE), function(parts) {
    if (length(parts) != 2L) return(NA_real_)
    as.numeric(parts[[1]]) / as.numeric(parts[[2]])
  }, numeric(1))
}

shorten_transcript <- function(x, width = 22L) {
  ifelse(nchar(x) <= width, x, paste0(substr(x, 1, width - 3L), "..."))
}

make_cell_type_palette <- function(categories) {
  categories <- unique(as.character(categories))
  categories <- categories[!is.na(categories) & nzchar(categories)]
  regular <- setdiff(categories, "Other")
  colours <- if (length(regular) > 0L) {
    grDevices::hcl.colors(length(regular), palette = "Dark 3")
  } else {
    character()
  }
  result <- setNames(colours, regular)
  if ("Other" %in% categories) result <- c(result, Other = "#BDBDBD")
  result
}


# =============================================================================
# 3. LOAD COMPLETED CURVES, TESTS, AND METADATA
# =============================================================================

# `PLOT_ONLY` re-enters at the figure code using the plot-input checkpoint that
# the preparation stages wrote, so a layout or styling change costs seconds
# instead of the several hours that sections 3-7 take. Set the environment
# variable HERRING_PLOT_ONLY=1, or edit the default below.
PLOT_ONLY <- !identical(Sys.getenv("HERRING_PLOT_ONLY", unset = "0"), "0")
PLOT_INPUT_CHECKPOINT <- file.path(
  CHECKPOINT_OUT, "lineage_specific_plot_inputs.rds"
)

if (PLOT_ONLY) {
  if (!file.exists(PLOT_INPUT_CHECKPOINT)) {
    stop(
      "PLOT_ONLY is set but the plot-input checkpoint is missing: ",
      PLOT_INPUT_CHECKPOINT,
      ". Run once with HERRING_PLOT_ONLY=0 to build it.",
      call. = FALSE
    )
  }
  say("PLOT_ONLY: reusing %s", PLOT_INPUT_CHECKPOINT)
  plot_inputs <- readRDS(PLOT_INPUT_CHECKPOINT)
  for (object_name in names(plot_inputs)) {
    assign(object_name, plot_inputs[[object_name]], envir = environment())
  }
  # Written into the checkpoint from this version on; older checkpoints predate
  # it and only ever used it for the provenance record in section 9.
  if (!exists("cell_type_column", inherits = FALSE)) {
    cell_type_column <- NA_character_
  }
  if (!exists("functional_background_summary", inherits = FALSE)) {
    stop(
      "The plot-only checkpoint predates the temporal-hit GO background. ",
      "Run once with HERRING_PLOT_ONLY=0 to recalculate enrichment and ",
      "refresh the checkpoint.",
      call. = FALSE
    )
  }
  if (!exists("cell_type_compatibility_all", inherits = FALSE)) {
    stop(
      "The plot-only checkpoint predates the lineage-compatible cell-type ",
      "expression summary. Run once with HERRING_PLOT_ONLY=0 to recalculate ",
      "module expression domains and refresh the checkpoint.",
      call. = FALSE
    )
  }
  if (
    !"cell_type_mean_relative_pseudotime" %in%
    colnames(composition_all)
  ) {
    stop(
      "The plot-only checkpoint predates pseudotime-ordered cell-type ",
      "heatmaps. Run once with HERRING_PLOT_ONLY=0 to add the cell-state ",
      "positions; subsequent layout changes can again use plot-only mode.",
      call. = FALSE
    )
  }
  rm(plot_inputs)
} else {
  
  say("=== Lineage-specific Herring-style isoform trends ===")
  
  required_files <- c(
    CURVE_CHECKPOINT, INPUT_FILE,
    ANNOTATION_FILE, QUERY_FILE, SQANTI_FILE
  )
  missing_files <- required_files[!file.exists(required_files)]
  if (length(missing_files) > 0L) {
    stop("Missing required files:\n", paste(missing_files, collapse = "\n"))
  }
  if (!file.exists(SCE_FILE) && !file.exists(MERGED_FILE)) {
    stop(
      "Neither count source exists. Expected the fitted SCE at:\n",
      SCE_FILE,
      "\nor the merged Seurat fallback at:\n",
      MERGED_FILE
    )
  }
  
  curve_checkpoint <- readRDS(CURVE_CHECKPOINT)
  scaled_curves_all <- as.matrix(curve_checkpoint$scaled_curves)
  pair_metadata_all <- curve_checkpoint$pair_metadata
  if (!identical(rownames(scaled_curves_all), pair_metadata_all$pair_id)) {
    pair_metadata_all <- pair_metadata_all[
      match(rownames(scaled_curves_all), pair_metadata_all$pair_id),
      ,
      drop = FALSE
    ]
  }
  if (anyNA(pair_metadata_all$pair_id)) stop("Curve metadata failed to align.")
  if (ncol(scaled_curves_all) != N_POINTS) {
    stop("Curve checkpoint has ", ncol(scaled_curves_all),
         " points; expected ", N_POINTS, ".")
  }
  
  annotation <- read.csv(ANNOTATION_FILE, stringsAsFactors = FALSE,
                         check.names = FALSE)
  annotation <- annotation[!duplicated(annotation$transcript_id), , drop = FALSE]
  if (!all(c("transcript_id", "gene_symbol") %in% colnames(annotation))) {
    stop("Annotation manifest must contain transcript_id and gene_symbol.")
  }
  
  sqanti <- read_table_auto(SQANTI_FILE)
  sqanti_id_column <- first_present(
    c("transcript_id", "isoform", "isoform_id", "transcript", "pbid"),
    colnames(sqanti)
  )
  sqanti_length_column <- first_present(c("length", "transcript_length"), colnames(sqanti))
  sqanti_cds_start_column <- first_present(c("CDS_start", "cds_start"), colnames(sqanti))
  sqanti_cds_end_column <- first_present(c("CDS_end", "cds_end"), colnames(sqanti))
  if (anyNA(c(
    sqanti_id_column,
    sqanti_length_column,
    sqanti_cds_start_column,
    sqanti_cds_end_column
  ))) {
    stop(
      "SQANTI annotation must contain a transcript identifier, length, ",
      "CDS_start and CDS_end. Available columns: ",
      paste(colnames(sqanti), collapse = ", ")
    )
  }
  sqanti <- sqanti[!duplicated(sqanti[[sqanti_id_column]]), , drop = FALSE]
  sqanti_matching <- match_transcript_ids(
    annotation$transcript_id,
    sqanti[[sqanti_id_column]]
  )
  sqanti_match <- sqanti_matching$index
  transcript_length <- suppressWarnings(as.numeric(
    sqanti[[sqanti_length_column]][sqanti_match]
  ))
  cds_start <- suppressWarnings(as.numeric(
    sqanti[[sqanti_cds_start_column]][sqanti_match]
  ))
  cds_end <- suppressWarnings(as.numeric(
    sqanti[[sqanti_cds_end_column]][sqanti_match]
  ))
  valid_cds <- is.finite(transcript_length) & is.finite(cds_start) &
    is.finite(cds_end) & cds_start >= 1 & cds_end >= cds_start &
    transcript_length >= cds_end
  annotation$utr5_length <- ifelse(valid_cds, cds_start - 1, NA_real_)
  annotation$utr3_length <- ifelse(valid_cds, transcript_length - cds_end, NA_real_)
  annotation$cds_length <- ifelse(valid_cds, cds_end - cds_start + 1, NA_real_)
  annotation$sqanti_match_method <- sqanti_matching$method
  write.csv(
    data.frame(
      sqanti_file = SQANTI_FILE,
      n_manifest_transcripts = nrow(annotation),
      n_sqanti_matches = sum(!is.na(sqanti_match)),
      n_valid_coding_coordinates = sum(valid_cds),
      stringsAsFactors = FALSE
    ),
    file.path(TABLE_OUT, "00_UTR_annotation_summary.csv"),
    row.names = FALSE
  )
  write.csv(
    data.frame(
      match_method = names(table(annotation$sqanti_match_method)),
      n_transcripts = as.integer(table(annotation$sqanti_match_method)),
      stringsAsFactors = FALSE
    ),
    file.path(TABLE_OUT, "00a_SQANTI_transcript_ID_matching.csv"),
    row.names = FALSE
  )
  write.csv(
    annotation[
      annotation$sqanti_match_method == "unmatched",
      c("transcript_id", "gene_symbol"),
      drop = FALSE
    ],
    file.path(TABLE_OUT, "00b_unmatched_SQANTI_transcript_IDs.csv"),
    row.names = FALSE
  )
  rm(
    sqanti, sqanti_matching, transcript_length, cds_start, cds_end,
    valid_cds
  )
  
  annotation_matching <- match_transcript_ids(
    pair_metadata_all$transcript_id,
    annotation$transcript_id
  )
  annotation_match <- annotation_matching$index
  for (field in intersect(
    c("gene_symbol", "is_novel", "lineage_tau", "gene_lineage_tau",
      "specificity_advantage", "utr5_length", "utr3_length", "cds_length"),
    colnames(annotation)
  )) {
    pair_metadata_all[[field]] <- annotation[[field]][annotation_match]
  }
  for (field in c(
    "gene_symbol", "is_novel", "lineage_tau", "gene_lineage_tau",
    "specificity_advantage", "utr5_length", "utr3_length", "cds_length"
  )) {
    if (!field %in% colnames(pair_metadata_all)) pair_metadata_all[[field]] <- NA
  }
  pair_metadata_all$annotation_match_method <- annotation_matching$method
  rm(annotation_matching, annotation_match)
  
  inputs <- readRDS(INPUT_FILE)
  if (!identical(names(inputs$lineages), LINEAGE_NAMES)) {
    stop("Saved input lineage order does not match the expected order.")
  }
  
  query <- readRDS(QUERY_FILE)
  query_metadata <- query@meta.data
  write.csv(
    data.frame(metadata_column = colnames(query_metadata)),
    file.path(TABLE_OUT, "available_query_metadata_columns.csv"),
    row.names = FALSE
  )
  cell_type_column <- choose_metadata_column(query_metadata, CELL_TYPE_COLUMN)
  say("Original Seurat cell-type column: %s", cell_type_column)
  
  cell_index <- match(inputs$cell_ids, rownames(query_metadata))
  if (anyNA(cell_index)) {
    stop(sum(is.na(cell_index)), " tradeSeq cells are absent from query metadata.")
  }
  original_cell_type <- as.character(query_metadata[[cell_type_column]][cell_index])
  original_cell_type[is.na(original_cell_type) | !nzchar(original_cell_type)] <- "Unknown"
  names(original_cell_type) <- inputs$cell_ids
  
  # Prefer the exact Seurat isoform library size when it is available. This
  # avoids summing the full count matrix again during cell-type aggregation.
  iso_library_size_column <- first_present(
    c("nCount_iso", "nCount_ISO", "nCount_Iso", "nCount_transcript"),
    colnames(query_metadata)
  )
  iso_library_size_from_metadata <- NULL
  if (!is.na(iso_library_size_column)) {
    iso_library_size_from_metadata <- suppressWarnings(as.numeric(
      query_metadata[[iso_library_size_column]][cell_index]
    ))
    names(iso_library_size_from_metadata) <- inputs$cell_ids
    if (
      any(!is.finite(iso_library_size_from_metadata)) ||
      any(iso_library_size_from_metadata <= 0)
    ) {
      warning(
        "Ignoring invalid ", iso_library_size_column,
        "; library sizes will be calculated from the fitted-SCE counts."
      )
      iso_library_size_from_metadata <- NULL
    } else {
      say("Isoform library-size column: %s", iso_library_size_column)
    }
  } else {
    say("No nCount_iso metadata column found; using fitted-SCE count totals.")
  }
  
  rm(query)
  invisible(gc())
  
  
  # =============================================================================
  # 4. CLUSTER EACH LINEAGE INDEPENDENTLY
  # =============================================================================
  
  lineage_results <- setNames(vector("list", length(LINEAGE_NAMES)), LINEAGE_NAMES)
  all_diagnostics <- list()
  all_membership <- list()
  all_summaries <- list()
  all_representatives <- list()
  
  for (lineage_index in seq_along(LINEAGE_NAMES)) {
    lineage <- LINEAGE_NAMES[[lineage_index]]
    say("\n[%d/4] Clustering %s...", lineage_index, lineage)
    
    metadata <- pair_metadata_all[
      pair_metadata_all$lineage == lineage,
      ,
      drop = FALSE
    ]
    curves <- scaled_curves_all[
      match(metadata$pair_id, rownames(scaled_curves_all)),
      ,
      drop = FALSE
    ]
    stopifnot(identical(rownames(curves), metadata$pair_id))
    n_curves <- nrow(curves)
    if (n_curves < 2L * MIN_MODULE_SIZE) {
      stop(lineage, " has too few curves for the requested minimum module size.")
    }
    
    tree_file <- file.path(CHECKPOINT_OUT, paste0(lineage, "_ward_tree.rds"))
    if (file.exists(tree_file)) {
      tree <- readRDS(tree_file)
      if (!identical(tree$labels, rownames(curves))) {
        stop("Saved ", lineage, " tree does not match the current curves.")
      }
    } else {
      say("    computing distance matrix for %d curves", n_curves)
      distance <- stats::dist(curves, method = "euclidean")
      tree <- if (requireNamespace("fastcluster", quietly = TRUE)) {
        fastcluster::hclust(distance, method = "ward.D2")
      } else {
        stats::hclust(distance, method = "ward.D2")
      }
      saveRDS(tree, tree_file)
      rm(distance)
      invisible(gc())
    }
    
    valid_k <- K_RANGE[K_RANGE < n_curves]
    set.seed(SEED + lineage_index)
    diagnostic_rows <- sample(
      seq_len(n_curves),
      min(SILHOUETTE_SAMPLE_SIZE, n_curves)
    )
    diagnostic_distance <- stats::dist(curves[diagnostic_rows, , drop = FALSE])
    total_ss <- sum(sweep(curves, 2, colMeans(curves), FUN = "-")^2)
    
    diagnostics <- bind_nonempty(lapply(valid_k, function(k) {
      cluster <- stats::cutree(tree, k = k)
      centres <- mean_curve_by_cluster(curves, cluster, seq_len(k))
      sizes <- tabulate(cluster, nbins = k)
      within_ss <- sum(vapply(seq_len(k), function(id) {
        member <- curves[cluster == id, , drop = FALSE]
        sum(sweep(member, 2, centres[id, ], FUN = "-")^2)
      }, numeric(1)))
      sampled_cluster <- cluster[diagnostic_rows]
      silhouette <- if (length(unique(sampled_cluster)) > 1L) {
        mean(cluster::silhouette(sampled_cluster, diagnostic_distance)[, "sil_width"])
      } else {
        NA_real_
      }
      data.frame(
        lineage = lineage,
        k = k,
        mean_sampled_silhouette = silhouette,
        explained_curve_variance = 1 - within_ss / total_ss,
        smallest_module = min(sizes),
        largest_module = max(sizes),
        maximum_centre_correlation = maximum_centre_correlation(centres),
        stringsAsFactors = FALSE
      )
    }))
    
    eligible <- diagnostics$smallest_module >= MIN_MODULE_SIZE &
      diagnostics$k >= MIN_DESCRIPTIVE_K[[lineage]] &
      is.finite(diagnostics$mean_sampled_silhouette)
    if (!any(eligible)) {
      warning(
        lineage, ": no k at or above the descriptive floor satisfies the ",
        "minimum module size; using the best supported k that satisfies the ",
        "module-size rule."
      )
      eligible <- diagnostics$smallest_module >= MIN_MODULE_SIZE &
        is.finite(diagnostics$mean_sampled_silhouette)
    }
    if (!any(eligible)) {
      warning(lineage, ": no k satisfies the minimum module size; using the best silhouette.")
      eligible <- is.finite(diagnostics$mean_sampled_silhouette)
    }
    auto_k <- diagnostics$k[which.max(ifelse(
      eligible,
      diagnostics$mean_sampled_silhouette,
      -Inf
    ))]
    selected_k <- if (is.na(K_OVERRIDE[[lineage]])) {
      auto_k
    } else {
      as.integer(K_OVERRIDE[[lineage]])
    }
    if (!selected_k %in% diagnostics$k) {
      stop("Selected k for ", lineage, " is outside K_RANGE.")
    }
    diagnostics$automatic_k <- diagnostics$k == auto_k
    diagnostics$selected_k <- diagnostics$k == selected_k
    diagnostics$descriptive_k_floor <- MIN_DESCRIPTIVE_K[[lineage]]
    all_diagnostics[[lineage]] <- diagnostics
    say("    automatic k = %d; selected k = %d", auto_k, selected_k)
    
    preview_k <- intersect(K_SHAPE_PREVIEW, diagnostics$k)
    preview_centres <- bind_nonempty(lapply(preview_k, function(k) {
      preview_cluster <- stats::cutree(tree, k = k)
      preview_centre_matrix <- mean_curve_by_cluster(
        curves,
        preview_cluster,
        seq_len(k)
      )
      preview_sizes <- tabulate(preview_cluster, nbins = k)
      data.frame(
        k = factor(k, levels = preview_k),
        cluster = factor(rep(seq_len(k), each = N_POINTS)),
        relative_pseudotime = rep(
          seq(0, 1, length.out = N_POINTS),
          times = k
        ),
        scaled_expression = as.vector(t(preview_centre_matrix)),
        module_size = rep(preview_sizes, each = N_POINTS),
        stringsAsFactors = FALSE
      )
    }))
    preview_plot <- ggplot(
      preview_centres,
      aes(
        relative_pseudotime,
        scaled_expression,
        group = cluster,
        colour = cluster
      )
    ) +
      geom_line(linewidth = 0.9) +
      facet_wrap(~k, ncol = 2, labeller = label_both) +
      scale_x_continuous(breaks = c(0, 0.5, 1)) +
      scale_y_continuous(limits = c(0, 1)) +
      guides(colour = "none") +
      labs(
        x = "Relative lineage pseudotime",
        y = "Mean scaled fitted expression",
        title = paste0(lineage, ": centre shapes across candidate k"),
        subtitle = paste0(
          "Use the smallest k that separates visibly distinct timing patterns; ",
          "selected k = ", selected_k
        )
      ) +
      theme_classic(base_size = 9)
    ggsave(
      file.path(FIGURE_OUT, paste0("01a_", lineage, "_k_shape_preview.pdf")),
      preview_plot,
      width = 9,
      height = 7
    )
    
    raw_cluster <- stats::cutree(tree, k = selected_k)
    raw_centres <- mean_curve_by_cluster(curves, raw_cluster, seq_len(selected_k))
    raw_class <- vapply(seq_len(selected_k), function(id) {
      classify_curve(raw_centres[id, ])
    }, character(1))
    raw_peak <- (max.col(raw_centres, ties.method = "first") - 1) / (N_POINTS - 1)
    relative_time <- seq(0, 1, length.out = N_POINTS)
    raw_expression_timing <- rowSums(
      sweep(raw_centres, 2, relative_time, FUN = "*")
    ) / pmax(rowSums(raw_centres), .Machine$double.eps)
    raw_expression_timing[rowSums(raw_centres) <= .Machine$double.eps] <- 0.5
    edge_n <- max(2L, floor(N_POINTS * 0.10))
    raw_change <- rowMeans(raw_centres[, (N_POINTS - edge_n + 1L):N_POINTS,
                                       drop = FALSE]) -
      rowMeans(raw_centres[, seq_len(edge_n), drop = FALSE])
    # Rename modules by when their centre carries most of its expression.
    # This places early-high/decreasing programmes first and late-high/increasing
    # programmes last, while retaining the descriptive shape label separately.
    ordered_raw <- order(raw_expression_timing, raw_peak, -abs(raw_change))
    ordered_id <- setNames(seq_along(ordered_raw), ordered_raw)
    module_number <- unname(ordered_id[as.character(raw_cluster)])
    module <- paste0(lineage, "-G", sprintf("%02d", module_number))
    
    centres <- raw_centres[ordered_raw, , drop = FALSE]
    classes <- raw_class[ordered_raw]
    peaks <- raw_peak[ordered_raw]
    changes <- raw_change[ordered_raw]
    expression_timing <- raw_expression_timing[ordered_raw]
    rownames(centres) <- paste0(lineage, "-G", sprintf("%02d", seq_len(selected_k)))
    
    centre_ci_lower <- matrix(
      NA_real_, nrow = selected_k, ncol = N_POINTS,
      dimnames = dimnames(centres)
    )
    centre_ci_upper <- centre_ci_lower
    # The mean CI answers "where is this module's mean curve", which at n in the
    # hundreds is a very narrow question. The member-curve quantile band answers
    # "how tight is this module", which is what the picture needs to show, so
    # both are carried forward and both are drawn.
    centre_spread_lower <- centre_ci_lower
    centre_spread_upper <- centre_ci_lower
    for (id in seq_len(selected_k)) {
      member_curves <- curves[module_number == id, , drop = FALSE]
      standard_error <- apply(member_curves, 2, stats::sd) /
        sqrt(nrow(member_curves))
      centre_ci_lower[id, ] <- pmax(0, centres[id, ] - 1.96 * standard_error)
      centre_ci_upper[id, ] <- pmin(1, centres[id, ] + 1.96 * standard_error)
      spread <- apply(
        member_curves, 2, stats::quantile,
        probs = CENTRE_SPREAD_PROBS, na.rm = TRUE
      )
      centre_spread_lower[id, ] <- spread[1L, ]
      centre_spread_upper[id, ] <- spread[2L, ]
    }
    centre_ci_max_half_width <- apply(
      (centre_ci_upper - centre_ci_lower) / 2, 1, max
    )
    centre_spread_max_half_width <- apply(
      (centre_spread_upper - centre_spread_lower) / 2, 1, max
    )
    
    metadata$module_number <- module_number
    metadata$module <- module
    metadata$trend_class <- classes[module_number]
    distance_to_centre <- numeric(n_curves)
    for (id in seq_len(selected_k)) {
      rows <- which(module_number == id)
      difference <- sweep(curves[rows, , drop = FALSE], 2, centres[id, ], FUN = "-")
      distance_to_centre[rows] <- sqrt(rowSums(difference^2))
    }
    metadata$distance_to_module_mean <- distance_to_centre
    
    summary <- bind_nonempty(lapply(seq_len(selected_k), function(id) {
      rows <- metadata$module_number == id
      data.frame(
        lineage = lineage,
        module_number = id,
        module = paste0(lineage, "-G", sprintf("%02d", id)),
        trend_class = classes[[id]],
        n_isoforms = sum(rows),
        fraction_of_lineage_hits = mean(rows),
        centre_peak_relative_pseudotime = peaks[[id]],
        centre_expression_timing = expression_timing[[id]],
        centre_net_change = changes[[id]],
        centre_ci_max_half_width = centre_ci_max_half_width[[id]],
        centre_spread_max_half_width = centre_spread_max_half_width[[id]],
        stringsAsFactors = FALSE
      )
    }))
    
    representatives <- bind_nonempty(lapply(seq_len(selected_k), function(id) {
      x <- metadata[metadata$module_number == id, , drop = FALSE]
      x <- x[order(x$distance_to_module_mean, x$association_FDR,
                   x$transcript_id), , drop = FALSE]
      x <- head(x, TOP_REPRESENTATIVES)
      x$representative_rank <- seq_len(nrow(x))
      x
    }))
    
    lineage_results[[lineage]] <- list(
      curves = curves,
      metadata = metadata,
      centres = centres,
      centre_ci_lower = centre_ci_lower,
      centre_ci_upper = centre_ci_upper,
      centre_spread_lower = centre_spread_lower,
      centre_spread_upper = centre_spread_upper,
      summary = summary,
      representatives = representatives,
      diagnostics = diagnostics,
      selected_k = selected_k
    )
    all_membership[[lineage]] <- metadata
    all_summaries[[lineage]] <- summary
    all_representatives[[lineage]] <- representatives
  }
  
  diagnostics_all <- bind_nonempty(all_diagnostics)
  membership_all <- bind_nonempty(all_membership)
  summary_all <- bind_nonempty(all_summaries)
  representatives_all <- bind_nonempty(all_representatives)
  
  write.csv(diagnostics_all, file.path(TABLE_OUT, "01_k_diagnostics.csv"), row.names = FALSE)
  write.csv(membership_all, file.path(TABLE_OUT, "02_lineage_module_membership.csv"), row.names = FALSE)
  write.csv(summary_all, file.path(TABLE_OUT, "03_lineage_module_summary.csv"), row.names = FALSE)
  write.csv(representatives_all, file.path(TABLE_OUT, "04_representative_isoforms.csv"), row.names = FALSE)
  
  
  # =============================================================================
  # 5. GENE SHARING, ISOFORM TAU, AND MODULE SUMMARY STATISTICS
  # =============================================================================
  
  # "Module-specific gene" means that all of that gene's association-significant
  # isoforms for this lineage occur in one temporal module. "Multi-module gene"
  # means that its significant isoforms occur in two or more temporal modules.
  # These definitions are lineage-specific and refer only to the tested temporal
  # isoform set, not to every annotated transcript of the gene.
  
  median_or_na <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) NA_real_ else stats::median(x)
  }
  
  quantile_or_na <- function(x, probability) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) NA_real_ else as.numeric(stats::quantile(
      x, probability, names = FALSE, type = 7
    ))
  }
  
  gene_module_tables <- list()
  lineage_gene_summaries <- list()
  module_stat_tables <- list()
  
  for (lineage in LINEAGE_NAMES) {
    membership <- lineage_results[[lineage]]$metadata
    valid_gene <- !is.na(membership$gene_symbol) &
      nzchar(membership$gene_symbol)
    annotated <- membership[valid_gene, , drop = FALSE]
    
    gene_module <- bind_nonempty(lapply(
      split(annotated, annotated$gene_symbol),
      function(gene_rows) {
        module_counts <- table(gene_rows$module)
        data.frame(
          lineage = lineage,
          gene_symbol = gene_rows$gene_symbol[[1]],
          module = names(module_counts),
          n_isoforms_in_module = as.integer(module_counts),
          n_significant_isoforms_for_gene = nrow(gene_rows),
          n_modules_for_gene = length(module_counts),
          gene_module_scope = if (
            length(module_counts) == 1L
          ) "module-specific" else "multi-module",
          stringsAsFactors = FALSE
        )
      }
    ))
    gene_module_tables[[lineage]] <- gene_module
    
    one_per_gene <- gene_module[!duplicated(gene_module$gene_symbol), , drop = FALSE]
    lineage_gene_summaries[[lineage]] <- data.frame(
      lineage = lineage,
      n_isoforms = nrow(membership),
      n_annotated_genes = nrow(one_per_gene),
      n_module_specific_genes = sum(one_per_gene$n_modules_for_gene == 1L),
      n_genes_spanning_multiple_modules = sum(one_per_gene$n_modules_for_gene > 1L),
      fraction_genes_spanning_multiple_modules = mean(
        one_per_gene$n_modules_for_gene > 1L
      ),
      n_genes_with_multiple_significant_isoforms = sum(
        one_per_gene$n_significant_isoforms_for_gene > 1L
      ),
      fraction_genes_with_multiple_significant_isoforms = mean(
        one_per_gene$n_significant_isoforms_for_gene > 1L
      ),
      stringsAsFactors = FALSE
    )
    
    module_stats <- bind_nonempty(lapply(
      lineage_results[[lineage]]$summary$module,
      function(module_name) {
        module_members <- membership[membership$module == module_name, , drop = FALSE]
        module_genes <- gene_module[gene_module$module == module_name, , drop = FALSE]
        tau <- suppressWarnings(as.numeric(module_members$lineage_tau))
        utr5 <- suppressWarnings(as.numeric(module_members$utr5_length))
        utr3 <- suppressWarnings(as.numeric(module_members$utr3_length))
        cds <- suppressWarnings(as.numeric(module_members$cds_length))
        specificity_advantage <- suppressWarnings(as.numeric(
          module_members$specificity_advantage
        ))
        novel <- as.logical(module_members$is_novel)
        data.frame(
          lineage = lineage,
          module = module_name,
          n_isoforms = nrow(module_members),
          n_annotated_genes = nrow(module_genes),
          n_module_specific_genes = sum(
            module_genes$gene_module_scope == "module-specific"
          ),
          n_genes_spanning_multiple_modules = sum(
            module_genes$gene_module_scope == "multi-module"
          ),
          fraction_module_genes_spanning_multiple_modules = if (
            nrow(module_genes) > 0L
          ) mean(module_genes$gene_module_scope == "multi-module") else NA_real_,
          n_genes_with_multiple_isoforms_in_this_module = sum(
            module_genes$n_isoforms_in_module > 1L
          ),
          median_isoforms_per_gene_in_module = if (
            nrow(module_genes) > 0L
          ) stats::median(module_genes$n_isoforms_in_module) else NA_real_,
          n_isoforms_with_lineage_tau = sum(is.finite(tau)),
          median_lineage_tau = median_or_na(tau),
          lineage_tau_q25 = quantile_or_na(tau, 0.25),
          lineage_tau_q75 = quantile_or_na(tau, 0.75),
          fraction_isoforms_high_lineage_tau = if (
            any(is.finite(tau))
          ) mean(tau[is.finite(tau)] >= HIGH_TAU_CUTOFF) else NA_real_,
          n_isoforms_with_utr5_length = sum(is.finite(utr5)),
          median_utr5_length = median_or_na(utr5),
          utr5_length_q25 = quantile_or_na(utr5, 0.25),
          utr5_length_q75 = quantile_or_na(utr5, 0.75),
          n_isoforms_with_utr3_length = sum(is.finite(utr3)),
          median_utr3_length = median_or_na(utr3),
          utr3_length_q25 = quantile_or_na(utr3, 0.25),
          utr3_length_q75 = quantile_or_na(utr3, 0.75),
          n_isoforms_with_cds_length = sum(is.finite(cds)),
          median_cds_length = median_or_na(cds),
          cds_length_q25 = quantile_or_na(cds, 0.25),
          cds_length_q75 = quantile_or_na(cds, 0.75),
          median_specificity_advantage = median_or_na(specificity_advantage),
          n_isoforms_with_novel_status = sum(!is.na(novel)),
          fraction_novel_isoforms = if (
            any(!is.na(novel))
          ) mean(novel[!is.na(novel)]) else NA_real_,
          stringsAsFactors = FALSE
        )
      }
    ))
    module_stat_tables[[lineage]] <- module_stats
    
    existing_summary <- lineage_results[[lineage]]$summary
    extra_columns <- setdiff(colnames(module_stats), c("lineage", "module", "n_isoforms"))
    existing_summary <- merge(
      existing_summary,
      module_stats[, c("module", extra_columns), drop = FALSE],
      by = "module",
      all.x = TRUE,
      sort = FALSE
    )
    existing_summary <- existing_summary[
      match(lineage_results[[lineage]]$summary$module, existing_summary$module),
      ,
      drop = FALSE
    ]
    lineage_results[[lineage]]$summary <- existing_summary
    lineage_results[[lineage]]$gene_module_membership <- gene_module
  }
  
  gene_module_all <- bind_nonempty(gene_module_tables)
  lineage_gene_summary_all <- bind_nonempty(lineage_gene_summaries)
  module_stats_all <- bind_nonempty(module_stat_tables)
  summary_all <- bind_nonempty(lapply(lineage_results, `[[`, "summary"))
  
  write.csv(
    gene_module_all,
    file.path(TABLE_OUT, "04a_gene_module_membership.csv"),
    row.names = FALSE
  )
  write.csv(
    lineage_gene_summary_all,
    file.path(TABLE_OUT, "04b_lineage_gene_sharing_summary.csv"),
    row.names = FALSE
  )
  write.csv(
    module_stats_all,
    file.path(TABLE_OUT, "04c_module_gene_tau_UTR_summary.csv"),
    row.names = FALSE
  )
  write.csv(
    summary_all,
    file.path(TABLE_OUT, "03_lineage_module_summary.csv"),
    row.names = FALSE
  )
  
  
  # =============================================================================
  # 6. LINEAGE-COMPATIBLE CELL-TYPE EXPRESSION DOMAIN OF EACH MODULE
  # =============================================================================
  
  needed_transcripts <- unique(membership_all$transcript_id)
  say(
    "\nLoading counts for %s selected temporal isoforms...",
    format(length(needed_transcripts), big.mark = ",")
  )
  
  count_cache <- NULL
  cache_valid <- FALSE
  if (file.exists(CELL_TYPE_COUNT_CACHE)) {
    count_cache <- tryCatch(
      qs::qread(CELL_TYPE_COUNT_CACHE),
      error = function(error) {
        warning("Could not read cell-type count cache: ", conditionMessage(error))
        NULL
      }
    )
    cache_valid <- !is.null(count_cache) &&
      identical(sort(count_cache$requested_transcripts), sort(needed_transcripts)) &&
      identical(sort(count_cache$requested_cells), sort(inputs$cell_ids)) &&
      !is.null(count_cache$counts_needed) &&
      !is.null(count_cache$library_size)
  }
  
  if (cache_valid) {
    say("    using cached selected-isoform count matrix")
    counts_needed <- count_cache$counts_needed
    library_size <- count_cache$library_size
    cell_ids <- intersect(inputs$cell_ids, colnames(counts_needed))
    counts_needed <- counts_needed[, cell_ids, drop = FALSE]
    library_size <- library_size[cell_ids]
    count_source <- count_cache$count_source
    rm(count_cache)
  } else {
    if (!is.null(count_cache)) {
      say("    count cache does not match the current modules; rebuilding it")
      rm(count_cache)
    }
    
    iso_counts <- NULL
    count_source <- NA_character_
    
    # The fitted tradeSeq SCE contains the already-filtered 32,115-isoform
    # count matrix for exactly these cells. It is much smaller and faster to
    # read than the full merged Seurat object.
    if (file.exists(SCE_FILE)) {
      say("    reading fitted tradeSeq SCE (fast count source)")
      sce_count_object <- tryCatch(
        readRDS(SCE_FILE),
        error = function(error) {
          warning("Could not read fitted SCE: ", conditionMessage(error))
          NULL
        }
      )
      if (!is.null(sce_count_object)) {
        available_assays <- SummarizedExperiment::assayNames(sce_count_object)
        if ("counts" %in% available_assays) {
          iso_counts <- SummarizedExperiment::assay(sce_count_object, "counts")
          count_source <- SCE_FILE
        } else {
          warning(
            "Fitted SCE has no counts assay (available: ",
            paste(available_assays, collapse = ", "), ")."
          )
        }
        rm(sce_count_object)
        invisible(gc())
      }
    }
    
    # Retain the original object only as a fallback for an older tradeSeq SCE
    # that did not save its counts assay.
    if (is.null(iso_counts)) {
      if (!file.exists(MERGED_FILE)) {
        stop("No usable counts assay in fitted SCE and merged fallback is missing.")
      }
      say("    falling back to the full merged Seurat count object")
      merged <- qs::qread(MERGED_FILE)
      iso_counts <- SeuratObject::GetAssayData(
        merged,
        assay = "iso",
        layer = "counts"
      )
      count_source <- MERGED_FILE
    }
    
    cell_ids <- intersect(inputs$cell_ids, colnames(iso_counts))
    if (length(cell_ids) == 0L) {
      stop("No tradeSeq cells occur in the selected count source.")
    }
    missing_transcripts <- setdiff(needed_transcripts, rownames(iso_counts))
    if (length(missing_transcripts) > 0L) {
      warning(
        length(missing_transcripts),
        " module transcripts are absent from the selected count source."
      )
    }
    available_transcripts <- intersect(needed_transcripts, rownames(iso_counts))
    counts_needed <- iso_counts[
      available_transcripts,
      cell_ids,
      drop = FALSE
    ]
    
    if (!is.null(iso_library_size_from_metadata)) {
      library_size <- iso_library_size_from_metadata[cell_ids]
      library_size_source <- iso_library_size_column
    } else {
      say("    calculating library sizes across the fitted-SCE isoform universe")
      library_size <- Matrix::colSums(iso_counts[, cell_ids, drop = FALSE])
      library_size_source <- paste0("column sums: ", count_source)
    }
    names(library_size) <- cell_ids
    
    qs::qsave(
      list(
        requested_transcripts = needed_transcripts,
        requested_cells = inputs$cell_ids,
        counts_needed = counts_needed,
        library_size = library_size,
        count_source = count_source,
        library_size_source = library_size_source
      ),
      CELL_TYPE_COUNT_CACHE,
      preset = "fast"
    )
    say("    cached selected counts for future reruns")
    if (exists("merged", inherits = FALSE)) rm(merged)
    rm(iso_counts)
    invisible(gc())
  }
  
  input_cell_index <- match(cell_ids, inputs$cell_ids)
  cell_types_use <- original_cell_type[cell_ids]
  pseudotime_use <- as.numeric(inputs$pseudotime[input_cell_index])
  names(pseudotime_use) <- cell_ids
  weight_matrix <- inputs$cell_weights[input_cell_index, LINEAGE_NAMES, drop = FALSE]
  
  # Determine cell-type/lineage compatibility from the data rather than from a
  # hard-coded name list. The denominator is the total effective lineage weight
  # for a cell type across all four paths. Shared progenitor identities can be
  # retained in several lineages; lineage-restricted identities are retained
  # only where most of their weight lies.
  cell_type_compatibility_all <- bind_nonempty(lapply(
    sort(unique(cell_types_use)),
    function(cell_type_name) {
      rows <- cell_types_use == cell_type_name
      effective_weight <- colSums(weight_matrix[rows, , drop = FALSE])
      total_weight <- sum(effective_weight)
      data.frame(
        original_cell_type = cell_type_name,
        lineage = LINEAGE_NAMES,
        n_cells_total = sum(rows),
        n_cells_with_lineage_weight = vapply(
          LINEAGE_NAMES,
          function(lineage_name) sum(weight_matrix[rows, lineage_name] > 0),
          integer(1)
        ),
        effective_lineage_weight = as.numeric(effective_weight),
        fraction_of_cell_type_lineage_weight = if (
          total_weight > 0
        ) as.numeric(effective_weight) / total_weight else 0,
        stringsAsFactors = FALSE
      )
    }
  ))
  cell_type_compatibility_all$relative_to_maximum_lineage_share <- with(
    cell_type_compatibility_all,
    ave(
      fraction_of_cell_type_lineage_weight,
      original_cell_type,
      FUN = function(x) x / pmax(max(x), .Machine$double.eps)
    )
  )
  # Share of the LINEAGE's total effective weight carried by this cell type.
  # This is the column-wise normalization; fraction_of_cell_type_lineage_weight
  # above is the row-wise one. The two answer different questions and the
  # retention rule needs both.
  cell_type_compatibility_all$share_of_lineage_weight <- with(
    cell_type_compatibility_all,
    ave(
      effective_lineage_weight,
      lineage,
      FUN = function(x) x / pmax(sum(x), .Machine$double.eps)
    )
  )
  usable <- with(
    cell_type_compatibility_all,
    n_cells_with_lineage_weight >= MIN_CELLS_PER_CELL_TYPE &
      !original_cell_type %in% c("Unknown", "NA", "")
  )
  cell_type_compatibility_all$owned_by_lineage <- usable & with(
    cell_type_compatibility_all,
    fraction_of_cell_type_lineage_weight >=
      MIN_LINEAGE_WEIGHT_SHARE_FOR_CELL_TYPE &
      relative_to_maximum_lineage_share >=
      MIN_RELATIVE_TO_MAX_LINEAGE_SHARE
  )
  cell_type_compatibility_all$traversed_by_lineage <- usable & with(
    cell_type_compatibility_all,
    share_of_lineage_weight >= MIN_SHARE_OF_LINEAGE_WEIGHT
  )
  cell_type_compatibility_all$retained_for_lineage <- with(
    cell_type_compatibility_all,
    owned_by_lineage | traversed_by_lineage
  )
  # Floor: if a lineage still ends up with fewer than MIN_CELL_TYPES_PER_LINEAGE
  # columns, promote its next-heaviest usable cell types rather than drawing a
  # heatmap that cannot say anything.
  for (lineage_name in LINEAGE_NAMES) {
    rows <- cell_type_compatibility_all$lineage == lineage_name
    if (sum(cell_type_compatibility_all$retained_for_lineage[rows]) >=
        MIN_CELL_TYPES_PER_LINEAGE) {
      next
    }
    candidate <- which(rows & usable)
    candidate <- candidate[order(
      -cell_type_compatibility_all$share_of_lineage_weight[candidate]
    )]
    keep <- head(candidate, MIN_CELL_TYPES_PER_LINEAGE)
    cell_type_compatibility_all$retained_for_lineage[keep] <- TRUE
    say(
      "  %s: retention floor applied, kept the %d heaviest usable cell types.",
      lineage_name, length(keep)
    )
  }
  say(
    "  Lineage-compatible cell types retained: %s",
    paste(
      vapply(
        LINEAGE_NAMES,
        function(lineage_name) sprintf(
          "%s=%d",
          lineage_name,
          sum(
            cell_type_compatibility_all$lineage == lineage_name &
              cell_type_compatibility_all$retained_for_lineage
          )
        ),
        character(1)
      ),
      collapse = ", "
    )
  )
  
  dominant_tables <- list()
  composition_tables <- list()
  
  for (lineage in LINEAGE_NAMES) {
    weights <- weight_matrix[, lineage]
    eligible_cells <- weights > 0
    reliable_types <- cell_type_compatibility_all$original_cell_type[
      cell_type_compatibility_all$lineage == lineage &
        cell_type_compatibility_all$retained_for_lineage
    ]
    use <- eligible_cells & cell_types_use %in% reliable_types
    types <- sort(unique(cell_types_use[use]))
    if (length(types) == 0L) {
      stop(
        "No lineage-compatible original cell types remain for ", lineage,
        ". Inspect 06a_lineage_cell_type_compatibility.csv or lower ",
        "MIN_LINEAGE_WEIGHT_SHARE_FOR_CELL_TYPE."
      )
    }
    
    lineage_pseudotime <- pseudotime_use[eligible_cells]
    lineage_pseudotime_min <- min(lineage_pseudotime, na.rm = TRUE)
    lineage_pseudotime_range <- diff(range(lineage_pseudotime, na.rm = TRUE))
    if (!is.finite(lineage_pseudotime_range) || lineage_pseudotime_range <= 0) {
      lineage_pseudotime_range <- 1
    }
    cell_type_mean_pseudotime <- vapply(types, function(cell_type_name) {
      rows <- use & cell_types_use == cell_type_name
      stats::weighted.mean(
        pseudotime_use[rows],
        w = weights[rows],
        na.rm = TRUE
      )
    }, numeric(1))
    cell_type_mean_relative_pseudotime <- (
      cell_type_mean_pseudotime - lineage_pseudotime_min
    ) / lineage_pseudotime_range
    cell_type_n_cells <- vapply(types, function(cell_type_name) {
      sum(use & cell_types_use == cell_type_name)
    }, integer(1))
    
    design <- Matrix::sparseMatrix(
      i = seq_len(sum(use)),
      j = match(cell_types_use[use], types),
      x = weights[use],
      dims = c(sum(use), length(types)),
      dimnames = list(cell_ids[use], types)
    )
    membership <- lineage_results[[lineage]]$metadata
    lineage_transcripts <- intersect(membership$transcript_id, rownames(counts_needed))
    pseudobulk_counts <- counts_needed[
      lineage_transcripts,
      cell_ids[use],
      drop = FALSE
    ] %*% design
    pseudobulk_library <- as.numeric(library_size[cell_ids[use]] %*% design)
    pseudobulk_cpm <- sweep(
      as.matrix(pseudobulk_counts),
      2,
      pmax(pseudobulk_library, 1),
      FUN = "/"
    ) * 1e6
    dominant_index <- max.col(pseudobulk_cpm, ties.method = "first")
    all_zero <- rowSums(pseudobulk_cpm) <= 0
    dominant <- types[dominant_index]
    dominant[all_zero] <- "No detected expression"
    
    dominant_table <- data.frame(
      lineage = lineage,
      transcript_id = rownames(pseudobulk_cpm),
      dominant_lineage_compatible_cell_type = dominant,
      maximum_weighted_pseudobulk_CPM = pseudobulk_cpm[
        cbind(seq_len(nrow(pseudobulk_cpm)), dominant_index)
      ],
      stringsAsFactors = FALSE
    )
    dominant_table$module <- membership$module[
      match(dominant_table$transcript_id, membership$transcript_id)
    ]
    dominant_table$module_number <- membership$module_number[
      match(dominant_table$transcript_id, membership$transcript_id)
    ]
    
    dominant_table$display_cell_type <-
      dominant_table$dominant_lineage_compatible_cell_type
    dominant_tables[[lineage]] <- dominant_table
    
    # Give every isoform equal weight: first express each transcript's CPM as a
    # fraction across compatible cell types, then average those fractions within
    # its temporal module. This is a module expression-domain composition rather
    # than a winner-takes-all count of maximum-expression labels.
    isoform_total <- rowSums(pseudobulk_cpm)
    isoform_cell_type_share <- sweep(
      pseudobulk_cpm,
      1,
      pmax(isoform_total, .Machine$double.eps),
      FUN = "/"
    )
    isoform_cell_type_share[isoform_total <= 0, ] <- 0
    
    composition <- bind_nonempty(lapply(
      lineage_results[[lineage]]$summary$module,
      function(module_name) {
        module_transcripts <- membership$transcript_id[
          membership$module == module_name
        ]
        module_rows <- match(module_transcripts, rownames(isoform_cell_type_share))
        module_rows <- module_rows[!is.na(module_rows)]
        if (length(module_rows) == 0L) return(data.frame())
        module_signal <- colMeans(
          isoform_cell_type_share[module_rows, , drop = FALSE]
        )
        module_signal <- module_signal / pmax(
          sum(module_signal), .Machine$double.eps
        )
        data.frame(
          lineage = lineage,
          module = module_name,
          cell_type = names(module_signal),
          module_expression_fraction = as.numeric(module_signal),
          cell_type_mean_pseudotime = unname(
            cell_type_mean_pseudotime[names(module_signal)]
          ),
          cell_type_mean_relative_pseudotime = unname(
            cell_type_mean_relative_pseudotime[names(module_signal)]
          ),
          n_cells_in_cell_type = unname(
            cell_type_n_cells[names(module_signal)]
          ),
          n_isoforms_contributing = length(module_rows),
          stringsAsFactors = FALSE
        )
      }
    ))
    composition <- composition[
      composition$module_expression_fraction > 0,
      , drop = FALSE
    ]
    composition_tables[[lineage]] <- composition
    
    lineage_results[[lineage]]$dominant_cell_type <- dominant_table
    lineage_results[[lineage]]$cell_type_composition <- composition
    lineage_results[[lineage]]$weighted_pseudobulk_CPM <- pseudobulk_cpm
    lineage_results[[lineage]]$isoform_cell_type_expression_share <-
      isoform_cell_type_share
  }
  
  dominant_all <- bind_nonempty(dominant_tables)
  composition_all <- bind_nonempty(composition_tables)
  write.csv(
    dominant_all,
    file.path(TABLE_OUT, "05_isoform_dominant_lineage_compatible_cell_type.csv"),
    row.names = FALSE
  )
  write.csv(
    composition_all,
    file.path(TABLE_OUT, "06_module_lineage_compatible_cell_type_expression.csv"),
    row.names = FALSE
  )
  write.csv(
    cell_type_compatibility_all,
    file.path(TABLE_OUT, "06a_lineage_cell_type_compatibility.csv"),
    row.names = FALSE
  )
  writeLines(
    c(
      "Cell-type bar definition",
      "",
      paste0(
        "A cell type must first have at least ", MIN_CELLS_PER_CELL_TYPE,
        " weighted cells in the lineage. It is then retained if EITHER of two ",
        "conditions holds. (1) The lineage owns it: at least ",
        100 * MIN_LINEAGE_WEIGHT_SHARE_FOR_CELL_TYPE,
        "% of that cell type's total effective lineage weight lies in this ",
        "lineage and that is at least ",
        100 * MIN_RELATIVE_TO_MAX_LINEAGE_SHARE,
        "% of its strongest lineage share. (2) The lineage passes through it: ",
        "the cell type carries at least ",
        100 * MIN_SHARE_OF_LINEAGE_WEIGHT,
        "% of this lineage's own total effective weight."
      ),
      paste0(
        "Condition (2) is required because a lineage need not own any ",
        "progenitor identity. aRG is owned by CFuPN and oRG by Astroglia, so ",
        "under condition (1) alone GlialPrec retained only Oligo progenitors ",
        "and its heatmap was a single column at 100%. Condition (2) restores ",
        "the progenitor states each lineage actually traverses. A floor of ",
        MIN_CELL_TYPES_PER_LINEAGE,
        " cell types is applied if both conditions still leave too few."
      ),
      paste0(
        "Within each retained lineage/cell-type set, every isoform's weighted ",
        "pseudobulk CPM is converted to a fraction across cell types. Fractions ",
        "are averaged across isoforms in a temporal module and renormalized to ",
        "sum to one. The plotted heatmap therefore reports normalized module ",
        "signal using all significant isoforms in the module, not cell counts ",
        "and not a winner-takes-all isoform count. Cell-type columns are ordered ",
        "by their lineage-weighted mean pseudotime from early to late."
      ),
      "",
      paste0(
        "The earlier terminal-segment composition files are superseded by ",
        "05_isoform_dominant_lineage_compatible_cell_type.csv, ",
        "06_module_lineage_compatible_cell_type_expression.csv and ",
        "06a_lineage_cell_type_compatibility.csv."
      )
    ),
    file.path(TABLE_OUT, "06b_cell_type_expression_domain_definition.txt")
  )
  
  rm(counts_needed)
  invisible(gc())
  
  
  # =============================================================================
  # 7. LINEAGE-SPECIFIC GO BP, GO MF, AND GO CC ENRICHMENT
  # =============================================================================
  
  # Each module is compared with all genes represented among the lineage's
  # association-significant temporal isoforms. This identifies functions that
  # distinguish one temporal programme from the other programmes in that
  # lineage, rather than comparing with the whole genome or all testable genes.
  
  functional_all <- data.frame()
  functional_selected <- data.frame()
  functional_background_summary <- data.frame()
  
  functional_packages <- c("clusterProfiler", "org.Hs.eg.db", "AnnotationDbi")
  functional_available <- all(vapply(
    functional_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  ))
  
  if (!functional_available) {
    warning("Functional-enrichment packages unavailable; enrichment columns will be blank.")
  } else {
    valid_symbol <- function(x) {
      !is.na(x) & nzchar(x) & !grepl("^ENSG[0-9]+$", x)
    }
    
    standardise_enrichment <- function(enrichment, source, lineage, module) {
      result <- as.data.frame(enrichment)
      if (nrow(result) == 0L) return(data.frame())
      wanted <- c(
        "ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust",
        "qvalue", "geneID", "Count"
      )
      for (column in setdiff(wanted, colnames(result))) result[[column]] <- NA
      result <- result[, wanted, drop = FALSE]
      result$source <- source
      result$lineage <- lineage
      result$module <- module
      result$GeneRatio_numeric <- ratio_to_numeric(result$GeneRatio)
      result
    }
    
    assoc_valid_table <- readRDS(file.path(
      REANALYSIS_OUT, "checkpoints", "full_tests_4lineage_all_isoforms_assoc_npoints6.rds"
    ))$unthresholded$assoc
    symbols <- sort(unique(annotation$gene_symbol[valid_symbol(annotation$gene_symbol)]))
    symbol_map <- suppressMessages(AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = symbols,
      keytype = "SYMBOL",
      columns = c("SYMBOL", "ENTREZID")
    ))
    symbol_map <- unique(symbol_map[
      !is.na(symbol_map$SYMBOL) & !is.na(symbol_map$ENTREZID),
      c("SYMBOL", "ENTREZID"),
      drop = FALSE
    ])
    
    functional_results <- list()
    background_rows <- list()
    for (lineage in LINEAGE_NAMES) {
      membership <- lineage_results[[lineage]]$metadata
      temporal_hit_transcripts <- unique(membership$transcript_id)
      temporal_hit_symbols <- unique(membership$gene_symbol)
      temporal_hit_symbols <- temporal_hit_symbols[valid_symbol(temporal_hit_symbols)]
      # GO-background rerun: universe = every gene with an isoform that has a valid (non-NA)
      # nPoints = 6 association test in this lineage.
      valid_padj <- assoc_valid_table[[paste0("padj._", match(lineage, LINEAGE_NAMES))]]
      valid_tested_transcripts <- rownames(assoc_valid_table)[!is.na(valid_padj)]
      valid_tested_symbols <- unique(annotation$gene_symbol[
        match(valid_tested_transcripts, annotation$transcript_id)
      ])
      valid_tested_symbols <- valid_tested_symbols[valid_symbol(valid_tested_symbols)]
      universe <- unique(
        symbol_map$ENTREZID[symbol_map$SYMBOL %in% valid_tested_symbols]
      )
      bg_genes <- unique(symbol_map[symbol_map$SYMBOL %in% valid_tested_symbols, , drop = FALSE])
      write.csv(
        data.frame(lineage = lineage, gene_symbol = bg_genes$SYMBOL, entrez_id = bg_genes$ENTREZID,
                   is_temporal_hit_gene = bg_genes$SYMBOL %in% temporal_hit_symbols),
        file.path(TABLE_OUT, paste0("07b_GO_background_genes_", lineage, ".csv")),
        row.names = FALSE
      )
      background_rows[[lineage]] <- data.frame(
        lineage = lineage,
        background_definition = paste0(
          "All genes represented by isoforms with a valid (non-NA) nPoints = 6 ",
          "lineage-specific associationTest in this lineage"
        ),
        n_valid_tested_transcripts = length(valid_tested_transcripts),
        n_valid_tested_gene_symbols = length(valid_tested_symbols),
        n_temporal_hit_transcripts = length(temporal_hit_transcripts),
        n_temporal_hit_gene_symbols = length(temporal_hit_symbols),
        n_mapped_background_genes = length(universe),
        stringsAsFactors = FALSE
      )
      
      for (module_name in lineage_results[[lineage]]$summary$module) {
        genes <- unique(membership$gene_symbol[membership$module == module_name])
        genes <- genes[valid_symbol(genes)]
        mapped <- unique(symbol_map$ENTREZID[symbol_map$SYMBOL %in% genes])
        mapped <- intersect(mapped, universe)
        if (length(mapped) < MIN_GO_INPUT_GENES) next
        
        for (ontology in c("BP", "MF", "CC")) {
          enrichment <- suppressMessages(clusterProfiler::enrichGO(
            gene = mapped,
            universe = universe,
            OrgDb = org.Hs.eg.db::org.Hs.eg.db,
            keyType = "ENTREZID",
            ont = ontology,
            pvalueCutoff = 1,
            pAdjustMethod = "BH",
            qvalueCutoff = 1,
            minGSSize = 10,
            maxGSSize = 1000,
            readable = TRUE
          ))
          key <- paste(lineage, module_name, ontology, sep = "___")
          functional_results[[key]] <- standardise_enrichment(
            enrichment, ontology, lineage, module_name
          )
        }
        
      }
    }
    functional_all <- bind_nonempty(functional_results)
    functional_background_summary <- bind_nonempty(background_rows)
    if (nrow(functional_all) > 0L) {
      significant <- functional_all[
        !is.na(functional_all$p.adjust) &
          functional_all$p.adjust < GO_FDR_CUTOFF,
        ,
        drop = FALSE
      ]
      selection_group <- interaction(
        significant$module,
        significant$source,
        drop = TRUE
      )
      functional_selected <- bind_nonempty(lapply(split(significant, selection_group), function(x) {
        x <- x[order(x$p.adjust, -x$GeneRatio_numeric, x$Description), , drop = FALSE]
        x <- x[!duplicated(x$Description), , drop = FALSE]
        head(x, TOP_TERMS_PER_SOURCE)
      }))
    }
  }
  
  write.csv(
    functional_background_summary,
    file.path(TABLE_OUT, "07_functional_background_by_lineage.csv"),
    row.names = FALSE
  )
  write.csv(
    functional_all,
    file.path(TABLE_OUT, "08_functional_enrichment_all_terms.csv"),
    row.names = FALSE
  )
  write.csv(
    functional_selected,
    file.path(TABLE_OUT, "09_functional_enrichment_selected_terms.csv"),
    row.names = FALSE
  )
  
  # Save all expensive upstream results before any figures are built. In an
  # interactive RStudio session, a plotting error can now be fixed and Section 8
  # rerun without repeating clustering, count aggregation or enrichment.
  plot_input_checkpoint <- PLOT_INPUT_CHECKPOINT
  saveRDS(
    list(
      lineage_results = lineage_results,
      membership_all = membership_all,
      summary_all = summary_all,
      representatives_all = representatives_all,
      composition_all = composition_all,
      dominant_all = dominant_all,
      cell_type_compatibility_all = cell_type_compatibility_all,
      diagnostics_all = diagnostics_all,
      functional_all = functional_all,
      functional_selected = functional_selected,
      functional_background_summary = functional_background_summary,
      module_stats_all = module_stats_all,
      gene_module_all = gene_module_all,
      lineage_gene_summary_all = lineage_gene_summary_all,
      cell_type_column = cell_type_column
    ),
    plot_input_checkpoint
  )
  say("Plot-input checkpoint: %s", plot_input_checkpoint)
}


# =============================================================================
# 8. HERRING-STYLE FIGURES FOR EACH LINEAGE
# =============================================================================

for (width_column in c("centre_ci_max_half_width",
                       "centre_spread_max_half_width")) {
  if (is.null(summary_all[[width_column]])) {
    summary_all[[width_column]] <- NA_real_
  }
}
lineage_composite_plots <- list()
trajectory_plots <- list()
summary_only_plots <- list()
functional_dot_plots <- list()

for (lineage_index in seq_along(LINEAGE_NAMES)) {
  lineage <- LINEAGE_NAMES[[lineage_index]]
  result <- lineage_results[[lineage]]
  curves <- result$curves
  metadata <- result$metadata
  summary <- result$summary
  centres <- result$centres
  n_modules <- result$selected_k
  display_y <- setNames(rev(seq_len(n_modules)), summary$module)
  
  set.seed(SEED + 100L * lineage_index)
  drawn_rows <- unlist(lapply(seq_len(n_modules), function(id) {
    rows <- which(metadata$module_number == id)
    if (length(rows) > MAX_CURVES_DRAWN_PER_MODULE) {
      sample(rows, MAX_CURVES_DRAWN_PER_MODULE)
    } else {
      rows
    }
  }))
  draw_matrix <- curves[drawn_rows, , drop = FALSE]
  draw_metadata <- metadata[drawn_rows, , drop = FALSE]
  curve_long <- data.frame(
    pair_id = rep(draw_metadata$pair_id, each = N_POINTS),
    module = rep(draw_metadata$module, each = N_POINTS),
    trend_class = rep(draw_metadata$trend_class, each = N_POINTS),
    relative_pseudotime = rep(seq(0, 1, length.out = N_POINTS),
                              times = nrow(draw_matrix)),
    scaled_expression = as.vector(t(draw_matrix)),
    stringsAsFactors = FALSE
  )
  curve_long$y <- unname(display_y[curve_long$module]) - 0.42 +
    0.84 * curve_long$scaled_expression
  
  centre_long <- data.frame(
    module = rep(summary$module, each = N_POINTS),
    trend_class = rep(summary$trend_class, each = N_POINTS),
    relative_pseudotime = rep(seq(0, 1, length.out = N_POINTS), n_modules),
    scaled_expression = as.vector(t(centres)),
    stringsAsFactors = FALSE
  )
  centre_long$y <- unname(display_y[centre_long$module]) - 0.42 +
    0.84 * centre_long$scaled_expression
  
  # Re-derive the spread band when the plot-input checkpoint predates it, so a
  # PLOT_ONLY rerun off an old checkpoint still draws the full figure.
  if (is.null(result$centre_spread_lower)) {
    spread_lower <- result$centres
    spread_upper <- result$centres
    for (id in seq_len(n_modules)) {
      member_curves <- curves[metadata$module_number == id, , drop = FALSE]
      spread <- apply(
        member_curves, 2, stats::quantile,
        probs = CENTRE_SPREAD_PROBS, na.rm = TRUE
      )
      spread_lower[id, ] <- spread[1L, ]
      spread_upper[id, ] <- spread[2L, ]
    }
    result$centre_spread_lower <- spread_lower
    result$centre_spread_upper <- spread_upper
  }
  # Same reason: the reported true CI width is a section-7 column, so recover it
  # from the stored matrices when the checkpoint predates it.
  if (is.null(summary$centre_ci_max_half_width)) {
    summary$centre_ci_max_half_width <- apply(
      (result$centre_ci_upper - result$centre_ci_lower) / 2, 1, max
    )
  }
  if (is.null(summary$centre_spread_max_half_width)) {
    summary$centre_spread_max_half_width <- apply(
      (result$centre_spread_upper - result$centre_spread_lower) / 2, 1, max
    )
  }
  summary_rows <- match(summary$module, summary_all$module)
  summary_all$centre_ci_max_half_width[summary_rows] <-
    summary$centre_ci_max_half_width
  summary_all$centre_spread_max_half_width[summary_rows] <-
    summary$centre_spread_max_half_width
  lineage_results[[lineage]]$summary <- summary
  
  band_y <- function(module, value) {
    unname(display_y[module]) - 0.42 + 0.84 * value
  }
  
  # The CI is widened to CENTRE_CI_MIN_HALF_WIDTH only for drawing. Its true
  # width is in the module summary table and in the caption; nothing downstream
  # reads these two columns.
  ci_centre <- as.vector(t(result$centres))
  ci_lower <- as.vector(t(result$centre_ci_lower))
  ci_upper <- as.vector(t(result$centre_ci_upper))
  ci_half <- pmax((ci_upper - ci_lower) / 2, CENTRE_CI_MIN_HALF_WIDTH)
  centre_ci_long <- data.frame(
    module = rep(summary$module, each = N_POINTS),
    trend_class = rep(summary$trend_class, each = N_POINTS),
    relative_pseudotime = rep(seq(0, 1, length.out = N_POINTS), n_modules),
    lower = pmax(0, ci_centre - ci_half),
    upper = pmin(1, ci_centre + ci_half),
    stringsAsFactors = FALSE
  )
  centre_ci_long$ymin <- band_y(centre_ci_long$module, centre_ci_long$lower)
  centre_ci_long$ymax <- band_y(centre_ci_long$module, centre_ci_long$upper)
  
  centre_spread_long <- data.frame(
    module = rep(summary$module, each = N_POINTS),
    trend_class = rep(summary$trend_class, each = N_POINTS),
    relative_pseudotime = rep(seq(0, 1, length.out = N_POINTS), n_modules),
    lower = as.vector(t(result$centre_spread_lower)),
    upper = as.vector(t(result$centre_spread_upper)),
    stringsAsFactors = FALSE
  )
  centre_spread_long$ymin <- band_y(
    centre_spread_long$module, centre_spread_long$lower
  )
  centre_spread_long$ymax <- band_y(
    centre_spread_long$module, centre_spread_long$upper
  )
  
  spread_ribbon <- function(alpha) {
    geom_ribbon(
      data = centre_spread_long,
      aes(
        x = relative_pseudotime, ymin = ymin, ymax = ymax,
        group = module, fill = trend_class
      ),
      inherit.aes = FALSE,
      alpha = alpha,
      colour = NA
    )
  }
  ci_ribbon <- function(alpha) {
    geom_ribbon(
      data = centre_ci_long,
      aes(
        x = relative_pseudotime, ymin = ymin, ymax = ymax,
        group = module, fill = trend_class
      ),
      inherit.aes = FALSE,
      alpha = alpha,
      colour = NA
    )
  }
  
  axis_labels <- setNames(
    paste0(
      summary$module,
      "  ", summary$trend_class,
      "  (n=", format(summary$n_isoforms, big.mark = ","), ")"
    ),
    summary$module
  )
  
  p_trajectory <- ggplot(curve_long, aes(relative_pseudotime, y)) +
    geom_line(
      aes(group = pair_id, colour = trend_class),
      alpha = 0.075,
      linewidth = 0.25
    ) +
    spread_ribbon(0.18) +
    ci_ribbon(0.75) +
    geom_line(
      data = centre_long,
      aes(group = module, colour = trend_class),
      linewidth = 1.15
    ) +
    scale_colour_manual(values = CLASS_COLOURS, drop = FALSE) +
    scale_fill_manual(values = CLASS_COLOURS, drop = FALSE, guide = "none") +
    scale_y_continuous(
      breaks = unname(display_y[summary$module]),
      labels = unname(axis_labels[summary$module]),
      limits = c(0.4, n_modules + 0.6),
      expand = c(0, 0)
    ) +
    scale_x_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1)) +
    labs(
      x = "Relative lineage pseudotime",
      y = NULL,
      title = paste0(lineage, " temporal isoform trends"),
      colour = "Trend class"
    ) +
    theme_classic(base_size = 9) +
    theme(
      axis.text.y = element_text(size = 7),
      legend.position = "bottom",
      plot.title = element_text(size = 10, face = "bold")
    )
  trajectory_plots[[lineage]] <- p_trajectory
  
  p_centre_only <- ggplot(centre_long, aes(relative_pseudotime, y)) +
    spread_ribbon(0.22) +
    ci_ribbon(0.80) +
    geom_line(
      aes(group = module, colour = trend_class),
      linewidth = 1.25
    ) +
    scale_colour_manual(values = CLASS_COLOURS, drop = FALSE) +
    scale_fill_manual(values = CLASS_COLOURS, drop = FALSE, guide = "none") +
    scale_y_continuous(
      breaks = unname(display_y[summary$module]),
      labels = unname(axis_labels[summary$module]),
      limits = c(0.4, n_modules + 0.6),
      expand = c(0, 0)
    ) +
    scale_x_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1)) +
    labs(
      x = "Relative lineage pseudotime",
      y = NULL,
      title = "Mean temporal trend",
      colour = "Trend class"
    ) +
    theme_classic(base_size = 9) +
    theme(
      axis.text.y = element_text(size = 7),
      legend.position = "bottom",
      plot.title = element_text(size = 10, face = "bold")
    )
  
  composition <- result$cell_type_composition
  composition$module <- as.character(composition$module)
  composition$display_y <- unname(display_y[composition$module])
  cell_type_order <- unique(
    composition$cell_type[
      order(
        composition$cell_type_mean_relative_pseudotime,
        composition$cell_type
      )
    ]
  )
  composition$cell_type <- factor(
    composition$cell_type,
    levels = cell_type_order
  )
  composition$fraction <- ave(
    composition$module_expression_fraction,
    composition$module,
    FUN = function(x) x / sum(x)
  )
  composition$tile_label <- ifelse(
    composition$fraction >= 0.045,
    paste0(round(100 * composition$fraction), "%"),
    ""
  )
  composition$tile_label_colour <- ifelse(
    composition$fraction >= 0.55 * max(composition$fraction, na.rm = TRUE),
    "#111111",
    "white"
  )
  
  p_cell_type <- ggplot(
    composition,
    aes(x = cell_type, y = display_y, fill = fraction)
  ) +
    geom_tile(width = 0.94, height = 0.64, colour = "white", linewidth = 0.22) +
    geom_text(
      aes(label = tile_label, colour = tile_label_colour),
      size = 1.65,
      show.legend = FALSE
    ) +
    scale_colour_identity() +
    scale_fill_viridis_c(
      option = "C",
      begin = 0.05,
      end = 0.95,
      labels = scales::label_percent(accuracy = 1),
      name = "Module\nsignal"
    ) +
    scale_x_discrete(drop = FALSE, expand = expansion(add = 0.04)) +
    scale_y_continuous(
      breaks = unname(display_y[summary$module]),
      labels = summary$module,
      limits = c(0.4, n_modules + 0.6),
      expand = c(0, 0)
    ) +
    labs(
      x = "Cell state ordered by mean pseudotime  early  ->  late",
      y = NULL,
      title = "Module expression across trajectory cell states",
      subtitle = "all significant isoforms in each module"
    ) +
    theme_classic(base_size = 8) +
    theme(
      axis.text.y = element_blank(), axis.ticks.y = element_blank(),
      axis.text.x = element_text(angle = 55, hjust = 1, size = 6.3),
      axis.title.x = element_text(size = 7),
      legend.position = "bottom",
      plot.title = element_text(size = 9, face = "bold"),
      plot.subtitle = element_text(size = 6.5)
    )
  
  ggsave(
    file.path(
      FIGURE_OUT,
      paste0("06c_", lineage, "_module_cell_state_heatmap.pdf")
    ),
    p_cell_type +
      theme(
        axis.text.y = element_text(size = 7),
        axis.ticks.y = element_blank()
      ),
    width = max(7, 1.0 * length(cell_type_order) + 3.2),
    height = max(5.5, 0.62 * n_modules + 2.2),
    limitsize = FALSE
  )
  
  # Distribution panels, Figure 3 segment-marker style. Rows are coloured by
  # trend class so the panels key back to the trajectory column, and each panel
  # carries a dashed lineage-wide median so a module is read as a shift.
  module_class <- setNames(summary$trend_class, summary$module)
  
  tau_box_data <- metadata[
    is.finite(suppressWarnings(as.numeric(metadata$lineage_tau))),
    , drop = FALSE
  ]
  tau_box_data$lineage_tau <- suppressWarnings(as.numeric(
    tau_box_data$lineage_tau
  ))
  tau_box_data$display_y <- unname(display_y[tau_box_data$module])
  lineage_tau_median <- stats::median(tau_box_data$lineage_tau, na.rm = TRUE)
  p_tau <- ggplot(tau_box_data) +
    geom_vline(
      xintercept = lineage_tau_median,
      linetype = "dashed",
      colour = "#555555",
      linewidth = 0.35
    ) +
    geom_boxplot(
      aes(
        x = lineage_tau,
        y = display_y,
        group = module,
        fill = trend_class
      ),
      orientation = "y",
      width = 0.50,
      alpha = 0.72,
      outlier.size = 0.25,
      outlier.alpha = 0.30,
      linewidth = 0.28
    ) +
    scale_fill_manual(values = CLASS_COLOURS, drop = FALSE, guide = "none") +
    scale_x_continuous(
      breaks = c(0, 0.5, 1),
      limits = c(0, 1),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      limits = c(0.4, n_modules + 0.6),
      expand = c(0, 0)
    ) +
    labs(
      x = expression(tau),
      y = NULL,
      title = "Isoform lineage tau",
      subtitle = "box = module; dashed = lineage median"
    ) +
    theme_classic(base_size = 8) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.title = element_text(size = 9, face = "bold"),
      plot.subtitle = element_text(size = 6.5)
    )
  if (nrow(tau_box_data) == 0L) {
    p_tau <- p_tau + annotate(
      "text", x = 0.5, y = (n_modules + 1) / 2,
      label = "No lineage-tau values", size = 2.5
    )
  }
  
  utr_transform <- function(x) log10(pmax(x, 0) + 1)
  utr_limit <- log10(UTR_PLOT_MAX_BP + 1)
  utr_break_bp <- c(0, 10, 100, 1000, 10000, 100000)
  utr_breaks <- log10(utr_break_bp + 1)
  utr_labels <- c("0", "10", "100", "1k", "10k", "100k")
  
  length_panel <- function(value_column, median_column, panel_title,
                           empty_label, subtitle = NULL) {
    pieces <- make_distribution_panel_data(
      metadata = metadata,
      value_column = value_column,
      modules = summary$module,
      display_y = display_y,
      transform = utr_transform,
      from = 0,
      to = utr_limit,
      label_value = setNames(summary[[median_column]], summary$module)
    )
    build_distribution_panel(
      pieces = pieces,
      n_modules = n_modules,
      colour_by_module = module_class,
      fill_colours = CLASS_COLOURS,
      x_breaks = utr_breaks,
      x_labels = utr_labels,
      x_limits = c(0, utr_limit),
      x_title = "bp (log scale)",
      panel_title = panel_title,
      panel_subtitle = subtitle,
      empty_label = empty_label
    )
  }
  
  p_utr5 <- length_panel(
    "utr5_length", "median_utr5_length", "5' UTR length",
    "No matched 5' UTR values",
    subtitle = "dashed = lineage median"
  )
  p_utr3 <- length_panel(
    "utr3_length", "median_utr3_length", "3' UTR length",
    "No matched 3' UTR values",
    subtitle = "dashed = lineage median"
  )
  p_cds <- length_panel(
    "cds_length", "median_cds_length", "CDS length",
    "No matched CDS values",
    subtitle = "dashed = lineage median"
  )
  
  validate_ggplot(p_tau, paste0(lineage, " lineage-tau distribution"))
  validate_ggplot(p_utr5, paste0(lineage, " 5' UTR distribution"))
  validate_ggplot(p_utr3, paste0(lineage, " 3' UTR distribution"))
  validate_ggplot(p_cds, paste0(lineage, " CDS distribution"))
  
  gene_summary_text <- data.frame(
    module = summary$module,
    y = unname(display_y[summary$module]),
    label = paste0(
      format(summary$n_annotated_genes, big.mark = ","), " genes\n",
      round(100 * (1 - summary$fraction_module_genes_spanning_multiple_modules)),
      "% module-only\n",
      format(summary$n_genes_spanning_multiple_modules, big.mark = ","),
      " span modules"
    ),
    stringsAsFactors = FALSE
  )
  p_gene_summary <- ggplot(gene_summary_text, aes(x = 0, y = y, label = label)) +
    geom_text(hjust = 0, size = 2.15, lineheight = 0.9) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, n_modules + 0.6), expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Gene/module summary") +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0))
  
  representatives <- result$representatives
  representative_text <- bind_nonempty(lapply(summary$module, function(module_name) {
    x <- representatives[representatives$module == module_name, , drop = FALSE]
    label <- ifelse(
      !is.na(x$gene_symbol) & nzchar(x$gene_symbol),
      paste0(x$gene_symbol, " (", shorten_transcript(x$transcript_id), ")"),
      shorten_transcript(x$transcript_id)
    )
    data.frame(
      module = module_name,
      y = display_y[[module_name]],
      label = paste(label, collapse = "\n"),
      stringsAsFactors = FALSE
    )
  }))
  p_representatives <- ggplot(
    representative_text,
    aes(x = 0, y = y, label = label)
  ) +
    geom_text(hjust = 0, size = 2.15, lineheight = 0.88) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, n_modules + 0.6), expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Representative isoforms") +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0))
  
  lineage_functional <- if (nrow(functional_selected) > 0L) {
    functional_selected[
      functional_selected$lineage == lineage,
      ,
      drop = FALSE
    ]
  } else {
    data.frame()
  }
  source_order <- c("BP", "MF", "CC")
  if (nrow(lineage_functional) > 0L) {
    functional_dot_data <- lineage_functional
    functional_dot_data$source <- factor(
      functional_dot_data$source,
      levels = source_order
    )
    functional_dot_data$module_index <- match(
      functional_dot_data$module,
      summary$module
    )
    functional_dot_data$Description <- sub(
      " - Homo sapiens.*$",
      "",
      functional_dot_data$Description
    )
    functional_dot_data$module_short <- sub(
      paste0("^", lineage, "-"),
      "",
      functional_dot_data$module
    )
    functional_dot_data$term_label <- paste0(
      functional_dot_data$module_short,
      " | ",
      vapply(
        functional_dot_data$Description,
        function(term) paste(strwrap(term, width = 25), collapse = "\n"),
        character(1)
      )
    )
    functional_dot_data$minus_log10_FDR <- -log10(pmax(
      functional_dot_data$p.adjust,
      1e-300
    ))
    functional_dot_data <- functional_dot_data[
      order(
        functional_dot_data$source,
        functional_dot_data$module_index,
        functional_dot_data$p.adjust,
        -functional_dot_data$GeneRatio_numeric
      ),
      , drop = FALSE
    ]
    functional_dot_data$term_label <- factor(
      functional_dot_data$term_label,
      levels = rev(unique(functional_dot_data$term_label))
    )
    
    p_functional <- ggplot(
      functional_dot_data,
      aes(
        x = GeneRatio_numeric,
        y = term_label,
        size = Count,
        colour = minus_log10_FDR
      )
    ) +
      geom_point(alpha = 0.88) +
      facet_wrap(
        ~source,
        nrow = 1,
        scales = "free_y",
        drop = FALSE,
        labeller = as_labeller(c(
          BP = "Biological process",
          MF = "Molecular function",
          CC = "Cellular component"
        ))
      ) +
      scale_x_continuous(
        labels = scales::label_percent(accuracy = 1),
        expand = expansion(mult = c(0.04, 0.10))
      ) +
      scale_size_continuous(range = c(1.2, 4.0), name = "Genes") +
      scale_colour_viridis_c(
        option = "C",
        direction = 1,
        name = expression(-log[10](FDR))
      ) +
      labs(
        x = "Gene ratio",
        y = NULL,
        title = "GO enrichment by ontology"
      ) +
      theme_classic(base_size = 7) +
      theme(
        axis.text.y = element_text(size = 5.0, lineheight = 0.88),
        axis.text.x = element_text(size = 6.0),
        axis.title.x = element_text(size = 7.0),
        strip.background = element_rect(fill = "grey94", colour = "grey75"),
        strip.text = element_text(size = 6.5, face = "bold"),
        panel.spacing.x = grid::unit(0.8, "lines"),
        legend.position = "bottom",
        plot.title = element_text(size = 9, face = "bold")
      )
  } else {
    p_functional <- ggplot() +
      annotate("text", x = 0, y = 0, label = "No GO terms at BH FDR < 0.05") +
      labs(title = "GO enrichment by ontology") +
      theme_void(base_size = 9) +
      theme(plot.title = element_text(size = 9, face = "bold"))
  }
  functional_dot_plots[[lineage]] <- p_functional
  ggsave(
    file.path(
      FIGURE_OUT,
      paste0("07_", lineage, "_GO_BP_MF_CC_dotplot.pdf")
    ),
    p_functional,
    width = 15,
    height = if (nrow(lineage_functional) > 0L) {
      min(13, max(6.5, 3.2 + 0.15 * nrow(lineage_functional)))
    } else {
      6.5
    },
    limitsize = FALSE
  )
  
  composite <- p_trajectory + p_cell_type + p_tau + p_utr5 + p_utr3 + p_cds +
    p_gene_summary + p_representatives + p_functional +
    plot_layout(
      widths = c(4.2, 5.5, 2.1, 2.5, 2.5, 2.5, 2.4, 3.0, 9.0),
      guides = "collect"
    ) +
    plot_annotation(
      title = paste0(lineage, ": lineage-specific temporal isoform programs"),
      subtitle = paste0(
        "Default associationTest FDR < 0.05; independently clustered fitted ",
        "curves; selected k = ", n_modules
      ),
      caption = paste0(
        "Modules are ordered by the expression centre of mass from early to late. ",
        "The pale ribbon is the 25th-75th percentile of the member fitted curves ",
        "at each pseudotime point; the darker ribbon inside it is the pointwise ",
        "95% confidence interval on the module mean. That interval is drawn at a ",
        "floor of ", format(CENTRE_CI_MIN_HALF_WIDTH), " scaled units so it stays ",
        "visible - at these module sizes its true maximum half-width is ",
        sprintf("%.3f-%.3f", min(summary$centre_ci_max_half_width),
                max(summary$centre_ci_max_half_width)),
        ", given per module in 03_lineage_module_summary.csv. ",
        "Tau is shown as a compact module-wise box plot. UTR and CDS panels are ",
        "binned distributions over the module's isoforms with a smoothed density ",
        "outline; dashed rules mark the lineage median. The cell-state heatmap ",
        "shows each lineage-compatible cell type's share of the normalized ",
        "module signal and orders cell types by their weighted mean pseudotime. ",
        "Each isoform is normalized across cell types before averaging, so highly ",
        "expressed transcripts cannot dominate the bar. A cell type is ",
        "compatible with a lineage when the lineage owns it (at least ",
        format(100 * MIN_LINEAGE_WEIGHT_SHARE_FOR_CELL_TYPE),
        "% of that cell type's effective lineage weight and at least ",
        format(100 * MIN_RELATIVE_TO_MAX_LINEAGE_SHARE),
        "% of its strongest lineage share) or the lineage passes through it ",
        "(at least ", format(100 * MIN_SHARE_OF_LINEAGE_WEIGHT),
        "% of that lineage's own total effective weight); see ",
        "06b_cell_type_expression_domain_definition.txt. ",
        "Module-only and multi-module gene counts refer to association-significant ",
        "isoforms within that lineage. Functional terms compare each module with ",
        "all genes with a valid lineage-specific association test in the same lineage (BH FDR < 0.05). ",
        "UTR and CDS lengths are calculated from SQANTI transcript and CDS coordinates ",
        "for transcripts with valid coding coordinates. ",
        "The descriptive k floor prevents the dominant up/down split from hiding ",
        "supported early, late and transient subpatterns."
      )
    ) &
    theme(plot.caption = element_text(size = 7, hjust = 0))
  
  lineage_composite_plots[[lineage]] <- composite
  ggsave(
    file.path(FIGURE_OUT, paste0("02_", lineage, "_herring_style_programs.pdf")),
    composite,
    width = 38,
    height = max(6.5, 0.70 * n_modules + 2.2),
    limitsize = FALSE
  )
  
  summary_only <- p_centre_only + p_cell_type + p_tau + p_utr5 + p_utr3 + p_cds +
    p_gene_summary + p_functional +
    plot_layout(
      widths = c(3.8, 5.5, 2.0, 2.4, 2.4, 2.4, 2.4, 9.0),
      guides = "collect"
    ) +
    plot_annotation(
      title = paste0(lineage, ": temporal isoform program summary"),
      subtitle = paste0(
        "Cluster centres and module annotations only; selected k = ", n_modules
      ),
      caption = paste0(
        "GO BP, MF and CC compare each module with all genes with a valid lineage-specific ",
        "association test in the same lineage (BH FDR < 0.05). UTR and CDS distributions include transcripts with ",
        "valid SQANTI coding coordinates; the dashed rule is the lineage-wide ",
        "median and the printed median is the module's own. The pale ribbon is ",
        "the 25th-75th percentile of member fitted curves, the darker ribbon the ",
        "pointwise 95% confidence interval on the module mean, drawn at a floor ",
        "of ", format(CENTRE_CI_MIN_HALF_WIDTH), " scaled units for visibility ",
        "(true half-widths in 03_lineage_module_summary.csv)."
      )
    ) &
    theme(plot.caption = element_text(size = 7, hjust = 0))
  summary_only_plots[[lineage]] <- summary_only
  ggsave(
    file.path(FIGURE_OUT, paste0("02b_", lineage, "_summary_only.pdf")),
    summary_only,
    width = 34,
    height = max(6.5, 0.70 * n_modules + 2.2),
    limitsize = FALSE
  )
  
  diagnostics <- result$diagnostics
  diagnostic_plot <- (
    ggplot(diagnostics, aes(k, mean_sampled_silhouette)) +
      geom_line() +
      geom_point(aes(colour = selected_k), size = 2) +
      scale_colour_manual(values = c(`FALSE` = "#777777", `TRUE` = LINEAGE_COLOURS[[lineage]]),
                          guide = "none") +
      scale_x_continuous(breaks = diagnostics$k) +
      labs(x = "k", y = "Mean sampled silhouette") +
      theme_classic(base_size = 9)
  ) | (
    ggplot(diagnostics, aes(k, explained_curve_variance)) +
      geom_line() +
      geom_point(aes(colour = selected_k), size = 2) +
      scale_colour_manual(values = c(`FALSE` = "#777777", `TRUE` = LINEAGE_COLOURS[[lineage]]),
                          guide = "none") +
      scale_x_continuous(breaks = diagnostics$k) +
      labs(x = "k", y = "Explained curve variance") +
      theme_classic(base_size = 9)
  )
  diagnostic_plot <- diagnostic_plot + plot_annotation(
    title = paste0(lineage, " independent cluster-number diagnostic"),
    subtitle = paste0(
      "Selected k = ", n_modules,
      "; descriptive k floor = ", MIN_DESCRIPTIVE_K[[lineage]],
      "; minimum allowed module size = ", MIN_MODULE_SIZE
    )
  )
  ggsave(
    file.path(FIGURE_OUT, paste0("01_", lineage, "_k_diagnostic.pdf")),
    diagnostic_plot,
    width = 10,
    height = 4.8
  )
}

# Rewritten here as well as in section 7, so that the band widths the captions
# quote are always present even when the figures were redrawn on their own.
write.csv(
  summary_all,
  file.path(TABLE_OUT, "03_lineage_module_summary.csv"),
  row.names = FALSE
)


# =============================================================================
# 8B. STRONG MULTI-MODULE GENE EXAMPLES AND TEMPORAL HEATMAPS
# =============================================================================

# A strong example is a gene with significant isoforms in at least two modules.
# Genes are ranked by the largest root-mean-square difference between any two
# of their 0-1 scaled fitted curves. This selects visibly divergent temporal
# shapes; association FDR breaks ties. One well-supported isoform per occupied
# module is retained for the heatmap, with the maximally divergent pair forced
# to remain among the displayed examples.

example_gene_rankings <- list()
selected_example_genes <- list()
selected_example_isoforms <- list()
example_heatmap_plots <- list()

for (lineage in LINEAGE_NAMES) {
  result <- lineage_results[[lineage]]
  metadata <- result$metadata
  curves <- result$curves
  curve_index <- match(metadata$pair_id, rownames(curves))
  if (anyNA(curve_index)) stop("Example curves failed to align for ", lineage, ".")
  
  valid_gene_rows <- which(
    !is.na(metadata$gene_symbol) & nzchar(metadata$gene_symbol)
  )
  gene_rows <- split(valid_gene_rows, metadata$gene_symbol[valid_gene_rows])
  
  ranking <- bind_nonempty(lapply(gene_rows, function(rows) {
    occupied_modules <- unique(metadata$module[rows])
    if (length(rows) < 2L || length(occupied_modules) < 2L) {
      return(data.frame())
    }
    
    gene_curves <- curves[curve_index[rows], , drop = FALSE]
    curve_rmse <- as.matrix(stats::dist(gene_curves)) / sqrt(ncol(gene_curves))
    diag(curve_rmse) <- -Inf
    maximum_location <- which(curve_rmse == max(curve_rmse), arr.ind = TRUE)[1L, ]
    
    curve_correlation <- suppressWarnings(stats::cor(t(gene_curves)))
    diag(curve_correlation) <- NA_real_
    finite_correlation <- curve_correlation[is.finite(curve_correlation)]
    association_fdr <- suppressWarnings(as.numeric(metadata$association_FDR[rows]))
    
    data.frame(
      lineage = lineage,
      gene_symbol = metadata$gene_symbol[rows[[1]]],
      n_significant_isoforms = length(rows),
      n_modules = length(occupied_modules),
      modules = paste(sort(occupied_modules), collapse = ";"),
      n_trend_classes = length(unique(metadata$trend_class[rows])),
      trend_classes = paste(sort(unique(metadata$trend_class[rows])), collapse = ";"),
      n_novel_isoforms = sum(metadata$is_novel[rows] %in% TRUE),
      maximum_pairwise_curve_RMSE = max(curve_rmse),
      minimum_pairwise_curve_correlation = if (
        length(finite_correlation) > 0L
      ) min(finite_correlation) else NA_real_,
      best_association_FDR = if (
        any(is.finite(association_fdr))
      ) min(association_fdr, na.rm = TRUE) else NA_real_,
      median_association_FDR = if (
        any(is.finite(association_fdr))
      ) stats::median(association_fdr, na.rm = TRUE) else NA_real_,
      maximally_divergent_isoform_1 = metadata$transcript_id[
        rows[maximum_location[[1]]]
      ],
      maximally_divergent_isoform_2 = metadata$transcript_id[
        rows[maximum_location[[2]]]
      ],
      stringsAsFactors = FALSE
    )
  }))
  
  if (nrow(ranking) == 0L) next
  ranking <- ranking[order(
    -ranking$maximum_pairwise_curve_RMSE,
    ranking$median_association_FDR,
    -ranking$n_modules,
    ranking$gene_symbol
  ), , drop = FALSE]
  ranking$effect_rank <- seq_len(nrow(ranking))
  example_gene_rankings[[lineage]] <- ranking
  
  selected_genes <- head(ranking, N_EXAMPLE_GENES_PER_LINEAGE)
  selected_example_genes[[lineage]] <- selected_genes
  
  lineage_isoforms <- bind_nonempty(lapply(seq_len(nrow(selected_genes)), function(i) {
    gene_name <- selected_genes$gene_symbol[[i]]
    rows <- which(metadata$gene_symbol == gene_name)
    association_fdr <- suppressWarnings(as.numeric(metadata$association_FDR[rows]))
    distance_to_centre <- suppressWarnings(as.numeric(
      metadata$distance_to_module_mean[rows]
    ))
    
    module_representatives <- unlist(lapply(
      split(rows, metadata$module[rows]),
      function(module_rows) {
        local_fdr <- suppressWarnings(as.numeric(
          metadata$association_FDR[module_rows]
        ))
        local_distance <- suppressWarnings(as.numeric(
          metadata$distance_to_module_mean[module_rows]
        ))
        module_rows[order(
          local_fdr,
          local_distance,
          metadata$transcript_id[module_rows],
          na.last = TRUE
        )[[1]]]
      }
    ), use.names = FALSE)
    
    divergent_pair <- match(
      c(
        selected_genes$maximally_divergent_isoform_1[[i]],
        selected_genes$maximally_divergent_isoform_2[[i]]
      ),
      metadata$transcript_id
    )
    divergent_pair <- divergent_pair[!is.na(divergent_pair)]
    chosen <- unique(c(divergent_pair, module_representatives))
    if (length(chosen) > MAX_EXAMPLE_ISOFORMS_PER_GENE) {
      remainder <- setdiff(chosen, divergent_pair)
      remainder <- remainder[order(
        suppressWarnings(as.numeric(metadata$association_FDR[remainder])),
        suppressWarnings(as.numeric(metadata$distance_to_module_mean[remainder])),
        metadata$transcript_id[remainder],
        na.last = TRUE
      )]
      chosen <- unique(c(
        divergent_pair,
        head(remainder, MAX_EXAMPLE_ISOFORMS_PER_GENE - length(divergent_pair))
      ))
    }
    
    answer <- metadata[chosen, , drop = FALSE]
    answer$example_gene_rank <- i
    answer$gene_maximum_pairwise_curve_RMSE <-
      selected_genes$maximum_pairwise_curve_RMSE[[i]]
    answer$gene_minimum_pairwise_curve_correlation <-
      selected_genes$minimum_pairwise_curve_correlation[[i]]
    answer$selection_reason <- ifelse(
      answer$transcript_id %in% c(
        selected_genes$maximally_divergent_isoform_1[[i]],
        selected_genes$maximally_divergent_isoform_2[[i]]
      ),
      "maximally divergent pair",
      "best-supported representative of occupied module"
    )
    answer
  }))
  selected_example_isoforms[[lineage]] <- lineage_isoforms
  
  lineage_isoforms <- lineage_isoforms[order(
    lineage_isoforms$example_gene_rank,
    lineage_isoforms$module_number,
    lineage_isoforms$association_FDR,
    lineage_isoforms$transcript_id
  ), , drop = FALSE]
  selected_curve_index <- match(lineage_isoforms$pair_id, rownames(curves))
  selected_curves <- curves[selected_curve_index, , drop = FALSE]
  lineage_isoforms$row_label <- paste0(
    lineage_isoforms$gene_symbol, " | ",
    shorten_transcript(lineage_isoforms$transcript_id, width = 25L), " | ",
    sub(paste0("^", lineage, "-"), "", lineage_isoforms$module)
  )
  lineage_isoforms$gene_panel <- paste0(
    lineage_isoforms$example_gene_rank, ". ", lineage_isoforms$gene_symbol
  )
  gene_panel_levels <- unique(lineage_isoforms$gene_panel)
  row_levels <- rev(unique(lineage_isoforms$row_label))
  
  heatmap_data <- data.frame(
    transcript_id = rep(lineage_isoforms$transcript_id, each = N_POINTS),
    row_label = factor(
      rep(lineage_isoforms$row_label, each = N_POINTS),
      levels = row_levels
    ),
    gene_panel = factor(
      rep(lineage_isoforms$gene_panel, each = N_POINTS),
      levels = gene_panel_levels
    ),
    relative_pseudotime = rep(
      seq(0, 1, length.out = N_POINTS),
      times = nrow(lineage_isoforms)
    ),
    scaled_fitted_expression = as.vector(t(selected_curves)),
    stringsAsFactors = FALSE
  )
  
  heatmap_plot <- ggplot(
    heatmap_data,
    aes(relative_pseudotime, row_label, fill = scaled_fitted_expression)
  ) +
    geom_tile() +
    facet_grid(
      gene_panel ~ ., scales = "free_y", space = "free_y", switch = "y"
    ) +
    scale_fill_gradientn(
      colours = c("#251255", "#2767A7", "#2FB5A0", "#F4E85A"),
      limits = c(0, 1),
      name = "Scaled fitted\nexpression"
    ) +
    scale_x_continuous(
      breaks = c(0, 0.5, 1),
      expand = c(0, 0)
    ) +
    labs(
      x = "Relative lineage pseudotime",
      y = NULL,
      title = paste0(lineage, ": strong multi-module gene examples"),
      subtitle = paste0(
        "Top ", nrow(selected_genes),
        " genes ranked by maximum pairwise RMSE between isoform fitted curves"
      ),
      caption = paste0(
        "Rows show one well-supported isoform per occupied module, retaining ",
        "the maximally divergent pair. Expression is scaled within each ",
        "isoform, so colour compares temporal shape rather than abundance."
      )
    ) +
    theme_minimal(base_size = 8) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_text(size = 6.3),
      strip.placement = "outside",
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 7),
      plot.title = element_text(face = "bold"),
      legend.position = "right"
    )
  example_heatmap_plots[[lineage]] <- heatmap_plot
  ggsave(
    file.path(
      FIGURE_OUT,
      paste0("05_", lineage, "_multi_module_gene_example_heatmap.pdf")
    ),
    heatmap_plot,
    width = 10.5,
    height = min(12, max(5.5, 2.5 + 0.22 * nrow(lineage_isoforms))),
    limitsize = FALSE
  )
}

example_gene_ranking_all <- bind_nonempty(example_gene_rankings)
selected_example_genes_all <- bind_nonempty(selected_example_genes)
selected_example_isoforms_all <- bind_nonempty(selected_example_isoforms)
write.csv(
  example_gene_ranking_all,
  file.path(TABLE_OUT, "10_multi_module_gene_effect_ranking.csv"),
  row.names = FALSE
)
write.csv(
  selected_example_genes_all,
  file.path(TABLE_OUT, "10a_selected_multi_module_gene_examples.csv"),
  row.names = FALSE
)
write.csv(
  selected_example_isoforms_all,
  file.path(TABLE_OUT, "11_selected_example_isoforms_by_module.csv"),
  row.names = FALSE
)

if (length(example_heatmap_plots) > 0L) {
  example_pdf <- file.path(
    FIGURE_OUT,
    "06_four_lineage_multi_module_gene_example_heatmaps.pdf"
  )
  grDevices::pdf(example_pdf, width = 10.5, height = 9, onefile = TRUE)
  for (lineage in names(example_heatmap_plots)) {
    print(example_heatmap_plots[[lineage]])
  }
  grDevices::dev.off()
}

if (length(functional_dot_plots) > 0L) {
  functional_pdf <- file.path(
    FIGURE_OUT,
    "07_four_lineage_GO_BP_MF_CC_dotplots.pdf"
  )
  grDevices::pdf(functional_pdf, width = 15, height = 9, onefile = TRUE)
  for (lineage in LINEAGE_NAMES) print(functional_dot_plots[[lineage]])
  grDevices::dev.off()
}

trajectory_overview <- wrap_plots(trajectory_plots, ncol = 2, guides = "collect") +
  plot_annotation(
    title = "Lineage-specific temporal isoform trends",
    subtitle = paste0(
      "Each lineage was clustered independently; module numbers are not ",
      "assumed to correspond across lineages."
    )
  )
ggsave(
  file.path(FIGURE_OUT, "03_four_lineage_trajectory_overview.pdf"),
  trajectory_overview,
  width = 16,
  height = 10.5,
  limitsize = FALSE
)

summary_pdf <- file.path(FIGURE_OUT, "04_four_lineage_module_summary_only.pdf")
grDevices::pdf(summary_pdf, width = 34, height = 8.5, onefile = TRUE)
for (lineage in LINEAGE_NAMES) print(summary_only_plots[[lineage]])
grDevices::dev.off()


# =============================================================================
# 8C. SINGLE-PAGE PUBLICATION PANEL FOR ALL FOUR LINEAGES
# =============================================================================

# Figure 04 is a four-page, 34-inch sheet carrying eight panels per lineage. That
# is a working document: it is where the UTR, CDS and GO detail lives and it
# should stay. This is the figure-for-the-paper version of the same result - one
# page, every lineage in one object, three encodings and nothing else:
#
#   a  module x relative pseudotime, all modules of all four lineages in ONE
#      heatmap, so the shapes are read against each other rather than page by
#      page. Row order is lineage, then the module ordering already used
#      everywhere else (expression centre of mass, early to late).
#   b  row-aligned annotations for the same rows: trend class, module size and
#      median lineage tau with its interquartile range.
#   c  module x cell-state heatmap, one small panel per lineage. The cell-type
#      sets differ between lineages, so these cannot share an x axis and are
#      drawn as four aligned panels rather than forced into one grid.

publication_rows <- bind_nonempty(lapply(LINEAGE_NAMES, function(lineage_name) {
  lineage_summary <- lineage_results[[lineage_name]]$summary
  data.frame(
    lineage = lineage_name,
    module = lineage_summary$module,
    module_short = sub("^.*-", "", lineage_summary$module),
    trend_class = lineage_summary$trend_class,
    n_isoforms = lineage_summary$n_isoforms,
    median_lineage_tau = lineage_summary$median_lineage_tau,
    lineage_tau_q25 = lineage_summary$lineage_tau_q25,
    lineage_tau_q75 = lineage_summary$lineage_tau_q75,
    stringsAsFactors = FALSE
  )
}))
publication_rows$lineage <- factor(publication_rows$lineage, levels = LINEAGE_NAMES)
publication_rows <- publication_rows[order(publication_rows$lineage), , drop = FALSE]
# Row 1 of the data frame is drawn at the top, so y counts down.
publication_rows$y <- rev(seq_len(nrow(publication_rows)))
row_y <- setNames(publication_rows$y, publication_rows$module)
n_publication_rows <- nrow(publication_rows)
publication_y_limits <- c(0.5, n_publication_rows + 0.5)

# Boundaries between lineage blocks, drawn as rules rather than left as a gap so
# the heatmap stays one continuous object.
lineage_block_breaks <- n_publication_rows - head(
  cumsum(as.integer(table(publication_rows$lineage)[LINEAGE_NAMES])), -1L
) + 0.5
lineage_block_centre <- vapply(
  LINEAGE_NAMES,
  function(lineage_name) {
    mean(publication_rows$y[publication_rows$lineage == lineage_name])
  },
  numeric(1)
)

publication_cascade <- bind_nonempty(lapply(LINEAGE_NAMES, function(lineage_name) {
  centres_matrix <- lineage_results[[lineage_name]]$centres
  lineage_summary <- lineage_results[[lineage_name]]$summary
  data.frame(
    module = rep(lineage_summary$module, each = N_POINTS),
    relative_pseudotime = rep(
      seq(0, 1, length.out = N_POINTS), nrow(centres_matrix)
    ),
    scaled_expression = as.vector(t(centres_matrix)),
    stringsAsFactors = FALSE
  )
}))
publication_cascade$y <- unname(row_y[publication_cascade$module])

publication_theme <- theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(size = 9, face = "bold"),
    plot.subtitle = element_text(size = 7, colour = "#444444"),
    axis.title.x = element_text(size = 7.5),
    axis.text.x = element_text(size = 7),
    legend.position = "bottom",
    legend.title = element_text(size = 7.5),
    legend.text = element_text(size = 6.8),
    legend.key.height = unit(0.22, "cm"),
    legend.key.width = unit(0.75, "cm")
  )
blank_y_axis <- theme(
  axis.line.y = element_blank(),
  axis.text.y = element_blank(),
  axis.ticks.y = element_blank()
)

# --- lineage strip -----------------------------------------------------------
p_pub_strip <- ggplot(publication_rows, aes(x = 1, y = y, fill = lineage)) +
  geom_tile(width = 1, height = 1) +
  geom_text(
    data = data.frame(
      lineage = factor(LINEAGE_NAMES, levels = LINEAGE_NAMES),
      y = unname(lineage_block_centre)
    ),
    aes(x = 1, y = y, label = lineage),
    inherit.aes = FALSE, angle = 90, size = 2.5, colour = "white",
    fontface = "bold"
  ) +
  scale_fill_manual(values = LINEAGE_COLOURS, guide = "none") +
  scale_y_continuous(limits = publication_y_limits, expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = NULL) +
  theme_void(base_size = 9) +
  theme(plot.margin = margin(0, 0, 0, 0))

# --- a: the cascade heatmap --------------------------------------------------
p_pub_cascade <- ggplot(
  publication_cascade,
  aes(relative_pseudotime, y, fill = scaled_expression)
) +
  geom_raster() +
  geom_hline(
    yintercept = as.numeric(lineage_block_breaks),
    colour = "white", linewidth = 0.9
  ) +
  scale_fill_viridis_c(
    option = "D", limits = c(0, 1), breaks = c(0, 0.5, 1),
    name = "Module mean, scaled within module"
  ) +
  scale_y_continuous(
    breaks = publication_rows$y, labels = publication_rows$module_short,
    limits = publication_y_limits, expand = c(0, 0)
  ) +
  scale_x_continuous(breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(
    x = "Relative lineage pseudotime",
    y = NULL,
    title = "a   Temporal isoform programs of four lineages",
    subtitle = paste0(
      n_publication_rows, " modules; each lineage clustered independently, ",
      "module numbering is within lineage"
    )
  ) +
  publication_theme +
  theme(axis.text.y = element_text(size = 6.6), axis.line.y = element_blank(),
        axis.ticks.y = element_blank())

# --- b: row-aligned annotations ----------------------------------------------
p_pub_class <- ggplot(publication_rows, aes(x = 1, y = y, fill = trend_class)) +
  geom_tile(width = 1, height = 0.86) +
  scale_fill_manual(values = CLASS_COLOURS, drop = FALSE, name = "Trend class") +
  scale_y_continuous(limits = publication_y_limits, expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "b", subtitle = "Trend") +
  publication_theme + blank_y_axis +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank())

p_pub_size <- ggplot(publication_rows, aes(x = n_isoforms, y = y)) +
  geom_col(aes(fill = lineage), width = 0.72, orientation = "y",
           show.legend = FALSE) +
  geom_text(
    aes(label = format(n_isoforms, big.mark = ",")),
    hjust = -0.12, size = 2.05, colour = "#333333"
  ) +
  scale_fill_manual(values = LINEAGE_COLOURS) +
  scale_y_continuous(limits = publication_y_limits, expand = c(0, 0)) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.3)),
    breaks = scales::breaks_pretty(3)
  ) +
  labs(x = "Isoforms", y = NULL, title = NULL, subtitle = "Module size") +
  publication_theme + blank_y_axis

p_pub_tau <- ggplot(publication_rows, aes(y = y)) +
  geom_vline(
    xintercept = stats::median(membership_all$lineage_tau, na.rm = TRUE),
    linetype = "dashed", colour = "#999999", linewidth = 0.35
  ) +
  geom_segment(
    aes(x = lineage_tau_q25, xend = lineage_tau_q75, yend = y),
    colour = "#BBBBBB", linewidth = 1.1
  ) +
  geom_point(aes(x = median_lineage_tau, colour = lineage), size = 1.5,
             show.legend = FALSE) +
  scale_colour_manual(values = LINEAGE_COLOURS) +
  scale_y_continuous(limits = publication_y_limits, expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0.2, 0.5, 0.8)) +
  labs(
    x = expression(paste("Lineage ", tau)), y = NULL, title = NULL,
    subtitle = "Specificity"
  ) +
  publication_theme + blank_y_axis

# --- c: cell-state heatmaps, one per lineage ---------------------------------
publication_composition <- composition_all
publication_composition$fraction <- ave(
  publication_composition$module_expression_fraction,
  publication_composition$module,
  FUN = function(x) x / sum(x)
)
publication_fill_max <- max(publication_composition$fraction, na.rm = TRUE)

cell_state_panels <- list()
cell_state_widths <- numeric(0)
max_modules_any_lineage <- max(vapply(
  LINEAGE_NAMES, function(x) lineage_results[[x]]$selected_k, integer(1)
))
for (lineage_name in LINEAGE_NAMES) {
  block <- publication_composition[
    publication_composition$lineage == lineage_name, , drop = FALSE
  ]
  lineage_summary <- lineage_results[[lineage_name]]$summary
  block_y <- setNames(
    max_modules_any_lineage - seq_len(nrow(lineage_summary)) + 1L,
    lineage_summary$module
  )
  block$y <- unname(block_y[block$module])
  cell_type_levels <- unique(block$cell_type[order(
    block$cell_type_mean_relative_pseudotime, block$cell_type
  )])
  block$cell_type <- factor(block$cell_type, levels = cell_type_levels)
  block$tile_label <- ifelse(
    block$fraction >= 0.06, paste0(round(100 * block$fraction)), ""
  )
  block$label_colour <- ifelse(
    block$fraction >= 0.60 * publication_fill_max, "#111111", "white"
  )
  panel <- ggplot(block, aes(cell_type, y, fill = fraction)) +
    geom_tile(width = 0.95, height = 0.85, colour = "white", linewidth = 0.3) +
    geom_text(aes(label = tile_label, colour = label_colour), size = 1.9,
              show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_viridis_c(
      option = "C", begin = 0.05, end = 0.95, limits = c(0, publication_fill_max),
      labels = scales::label_percent(accuracy = 1),
      name = "Share of module signal"
    ) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_continuous(
      breaks = unname(block_y), labels = sub("^.*-", "", names(block_y)),
      limits = c(0.5, max_modules_any_lineage + 0.5), expand = c(0, 0)
    ) +
    labs(
      x = NULL, y = NULL,
      title = if (identical(lineage_name, LINEAGE_NAMES[[1L]])) {
        paste0("c   ", lineage_name)
      } else {
        lineage_name
      },
      subtitle = if (identical(lineage_name, LINEAGE_NAMES[[1L]])) {
        "cell states ordered by mean pseudotime, early to late"
      } else {
        NULL
      }
    ) +
    publication_theme +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6.2),
      axis.text.y = element_text(size = 6.4),
      axis.line = element_blank(), axis.ticks = element_blank(),
      plot.title = element_text(
        size = 8.5, face = "bold", colour = LINEAGE_COLOURS[[lineage_name]]
      )
    )
  cell_state_panels[[lineage_name]] <- panel
  cell_state_widths <- c(cell_state_widths, length(cell_type_levels))
}

publication_top <- p_pub_strip + p_pub_cascade + p_pub_class + p_pub_size +
  p_pub_tau +
  plot_layout(widths = c(0.28, 6.4, 0.32, 1.5, 1.3), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")

publication_bottom <- wrap_plots(
  cell_state_panels, nrow = 1, widths = cell_state_widths, guides = "collect"
) &
  theme(legend.position = "bottom")

publication_panel <- publication_top / publication_bottom +
  plot_layout(heights = c(1.25, 1)) +
  plot_annotation(
    title = "Lineage-specific temporal isoform programs in cortical organoids",
    subtitle = paste0(
      "Transcript-level tradeSeq associationTest FDR < 0.05; fitted curves ",
      "clustered independently within each lineage"
    ),
    caption = paste(strwrap(paste0(
      "a, Each row is one temporal module, scaled 0-1 within the module, so ",
      "colour is timing and not abundance. Modules are ordered by expression ",
      "centre of mass within each lineage; lineages were clustered separately, ",
      "so module numbers are not comparable between them. ",
      "b, Module size is the number of association-significant isoforms; the ",
      "specificity point is the module's median isoform lineage tau with its ",
      "interquartile range, against the dashed all-isoform median (",
      sprintf("%.2f", stats::median(membership_all$lineage_tau, na.rm = TRUE)),
      "). c, Share of each module's normalized signal carried by each ",
      "lineage-compatible cell state, ordered by weighted mean pseudotime from ",
      "early to late; every isoform is normalized across cell states before ",
      "averaging, so abundant transcripts cannot dominate. Cell-state ",
      "membership is defined in 06b_cell_type_expression_domain_definition.txt. ",
      "Full per-lineage detail, including UTR, CDS and GO panels, is in ",
      "02_<lineage>_herring_style_programs.pdf."
    ), width = 165), collapse = "\n"),
    theme = theme(
      plot.title = element_text(size = 12, face = "bold"),
      plot.subtitle = element_text(size = 8.5, colour = "#444444"),
      plot.caption = element_text(size = 6.6, hjust = 0, colour = "#333333")
    )
  )

ggsave(
  file.path(FIGURE_OUT, "08_four_lineage_publication_panel.pdf"),
  publication_panel,
  width = 14,
  height = 11,
  limitsize = FALSE
)
say("Publication panel: figures/08_four_lineage_publication_panel.pdf")


# =============================================================================
# 9. SAVE REUSABLE RESULTS
# =============================================================================

saveRDS(
  list(
    results = lineage_results,
    membership = membership_all,
    module_summary = summary_all,
    representatives = representatives_all,
    gene_module_membership = gene_module_all,
    lineage_gene_sharing_summary = lineage_gene_summary_all,
    module_gene_tau_summary = module_stats_all,
    lineage_compatible_cell_type_expression = composition_all,
    dominant_lineage_compatible_cell_type = dominant_all,
    lineage_cell_type_compatibility = cell_type_compatibility_all,
    functional_enrichment_all = functional_all,
    functional_enrichment_selected = functional_selected,
    functional_background_summary = functional_background_summary,
    multi_module_gene_effect_ranking = example_gene_ranking_all,
    selected_multi_module_gene_examples = selected_example_genes_all,
    selected_example_isoforms = selected_example_isoforms_all,
    diagnostics = diagnostics_all,
    settings = list(
      curve_checkpoint = CURVE_CHECKPOINT,
      cell_type_count_cache = CELL_TYPE_COUNT_CACHE,
      preferred_cell_type_count_source = SCE_FILE,
      sqanti_annotation = SQANTI_FILE,
      cell_type_column = cell_type_column,
      cell_type_definition = paste0(
        "Module signal across data-driven lineage-compatible original Seurat ",
        "cell types. Each isoform's lineage-weighted pseudobulk CPM is first ",
        "normalized across compatible cell types and then averaged within module"
      ),
      MIN_LINEAGE_WEIGHT_SHARE_FOR_CELL_TYPE =
        MIN_LINEAGE_WEIGHT_SHARE_FOR_CELL_TYPE,
      MIN_RELATIVE_TO_MAX_LINEAGE_SHARE = MIN_RELATIVE_TO_MAX_LINEAGE_SHARE,
      MIN_SHARE_OF_LINEAGE_WEIGHT = MIN_SHARE_OF_LINEAGE_WEIGHT,
      MIN_CELL_TYPES_PER_LINEAGE = MIN_CELL_TYPES_PER_LINEAGE,
      module_ordering = paste0(
        "Increasing expression centre of mass along relative pseudotime"
      ),
      centre_interval = paste0(
        "Pointwise normal-approximation 95% confidence interval around the ",
        "module mean across member fitted curves; stored unmodified, and ",
        "widened to CENTRE_CI_MIN_HALF_WIDTH only when drawn"
      ),
      centre_spread_interval = paste0(
        "Pointwise ",
        paste(100 * CENTRE_SPREAD_PROBS, collapse = "-"),
        " percentile band of the member fitted curves"
      ),
      functional_background_definition = paste0(
        "All genes with a valid (non-NA) nPoints = 6 lineage-specific association ",
        "test in the same lineage; enrichGO maxGSSize = 1000"
      ),
      example_gene_ranking = paste0(
        "Genes with isoforms in at least two modules, ranked within lineage by ",
        "maximum pairwise RMSE between 0-1 scaled fitted temporal curves"
      ),
      N_EXAMPLE_GENES_PER_LINEAGE = N_EXAMPLE_GENES_PER_LINEAGE,
      MAX_EXAMPLE_ISOFORMS_PER_GENE = MAX_EXAMPLE_ISOFORMS_PER_GENE,
      CENTRE_CI_MIN_HALF_WIDTH = CENTRE_CI_MIN_HALF_WIDTH,
      CENTRE_SPREAD_PROBS = CENTRE_SPREAD_PROBS,
      DISTRIBUTION_BINS = DISTRIBUTION_BINS,
      K_RANGE = K_RANGE,
      K_OVERRIDE = K_OVERRIDE,
      MIN_DESCRIPTIVE_K = MIN_DESCRIPTIVE_K,
      MIN_MODULE_SIZE = MIN_MODULE_SIZE,
      HIGH_TAU_CUTOFF = HIGH_TAU_CUTOFF,
      UTR_PLOT_MAX_BP = UTR_PLOT_MAX_BP,
      lineage_order = LINEAGE_NAMES,
      lineage_colours = LINEAGE_COLOURS,
      seed = SEED
    )
  ),
  file.path(OUT, "lineage_specific_herring_style_results.rds")
)

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

say("\nCompleted.")
say("Output: %s", OUT)
say("Individual figures: figures/02_<lineage>_herring_style_programs.pdf")
say("Summary figures: figures/02b_<lineage>_summary_only.pdf")
say("Overview: figures/03_four_lineage_trajectory_overview.pdf")
say("Multi-page summary: figures/04_four_lineage_module_summary_only.pdf")
say("GO dot plots: figures/07_<lineage>_GO_BP_MF_CC_dotplot.pdf")
say("Four-lineage GO PDF: figures/07_four_lineage_GO_BP_MF_CC_dotplots.pdf")
say("Example heatmaps: figures/05_<lineage>_multi_module_gene_example_heatmap.pdf")
