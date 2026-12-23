# Multi-gene isoform showcase: QKI, RPS24 (+ several additional isoforms), HIKESHI.
#
# Each gene gets two panels side by side:
#   (1) compact URD tree panels (gene / canonical / one headline lineage isoform) — binned
#       along real per-cell pseudotime within each real tree segment, small jittered dots
#       (size = % of cells in that bin expressing the feature, colour = mean expression)
#   (2) a segment x isoform DOT MATRIX (rows = gene + canonical + every curated isoform for
#       that gene, columns = the 7 real tree segments) — the classic Seurat-DotPlot layout
#       used in code/create_figure4_example_hybrid_panels_v2.R, restyled to match. This is
#       what scales to "several additional isoforms" without adding more tree columns.
#
# Builds on the two caches from build_urd_dot_tree.R / build_mockup_style_tree.R:
#   raw_segment_data_cache.rds  — real tree geometry + atlas tau/adv table
#   percell_gene_showcase_cache.rds — new, built by this script (cell coords + long expr table)
#
# Does not modify or delete either earlier script or its outputs.
#
# 2026-12-18: subtitles "τ x | relative ±y" (was "adv"), minus sign U+2212; badge
# "◄ reduced specificity" (was "◄ constitutive"); column header "Reduced-specificity isoform" (the gene_specs / cache label stays
# "Constitutive isoform" so the per-cell cache stays valid); gene panels titled "<gene> · Gene" (was "· RNA"); legend strip wording.
# The one key for all Fig. 4 tree panels is build_fig4_tree_key.R -> fig4_tree_key.pdf.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(qs)
  library(readr)
  library(scales)
})

ROOT_DIR <- "."
MOCKUP_OUT_DIR <- file.path(ROOT_DIR, "analysis/figures/fig4/updated/mockup_style_tree")
dir.create(MOCKUP_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

TREE_CACHE_RDS <- file.path(MOCKUP_OUT_DIR, "raw_segment_data_cache.rds")
CELL_CACHE_RDS <- file.path(MOCKUP_OUT_DIR, "percell_gene_showcase_cache.rds")

SEG_CONF_THRESH <- 0.4
# Adaptive per-segment bin count (replaces a single fixed BIN_N for every segment): segments
# vary hugely in population here (CFuPN ~3,100 cells vs GlialPrec ~130), so a fixed bin count
# gave GlialPrec only ~14 cells/bin — sparse, noisy, and prone to being dropped entirely by
# MIN_CELLS_PER_BIN. Instead, aim for a consistent ~TARGET_CELLS_PER_BIN cells in every bin,
# clamped to [MIN_BINS, MAX_BINS] bins so no segment gets absurdly coarse or absurdly fine.
TARGET_CELLS_PER_BIN <- 35
MIN_BINS <- 3
MAX_BINS <- 9
MIN_CELLS_PER_BIN <- 8
DOT_SIZE_RANGE <- c(0.35, 3.3)     # smaller than the earlier single-gene version, on purpose
TREE_JITTER_X <- 0.055             # small horizontal jitter so bins don't stack in one column
set.seed(42)

segment_labels <- c(
  "1" = "Astroglia", "2" = "CFuPN", "3" = "CPN", "4" = "GlialPrec",
  "5" = "Neuronal trunk", "6" = "Glial trunk", "7" = "Root"
)
seg_col_suffix <- c(
  "1" = "seg1_Astroglia_branch", "2" = "seg2_CFuPN_branch", "3" = "seg3_CPN_branch",
  "4" = "seg4_GlialPrec_branch", "5" = "seg5_neuronal_trunk", "6" = "seg6_glial_trunk",
  "7" = "seg7_root"
)
segment_order <- unname(segment_labels)
leaf_segments <- c("1", "2", "3", "4")

# Every row in matrix_rows now ALSO gets its own tree panel (tree_col_labels was dropped —
# it used to cap tree panels at 3 columns, showing only one headline isoform per gene; the
# matrix carried the rest). Each isoform panel classifies itself (constitutive/lineage-specific
# badge) from its own adv, so there's no separate badge_feature to maintain either.
gene_specs <- list(
  QKI = list(
    # ENST00000392127.6 ("Astroglia-leaning isoform") dropped back out at our request —
    # QKI goes back to just Gene, Canonical, Constitutive.
    matrix_rows = c(Gene = "QKI", `Canonical/top` = "ENST00000361752.8-QKI",
                     `Constitutive isoform` = "ENST00000361758.8-QKI")
  ),
  RPS24 = list(
    matrix_rows = c(Gene = "RPS24", `Canonical/top` = "ENST00000372360.9-RPS24",
                     `Astroglia isoform` = "ENST00000360830.9-RPS24",
                     `CFuPN isoform 1` = "ENST00000464716.6-RPS24",
                     `CFuPN isoform 2` = "ENST00000645440.1-RPS24")
  ),
  HIKESHI = list(
    matrix_rows = c(Gene = "HIKESHI", `Canonical/top` = "ENST00000278483.8-HIKESHI", `Novel isoform` = "BambuTx9799-HIKESHI")
  )
)

stopifnot(file.exists(TREE_CACHE_RDS))
tree_cache <- readRDS(TREE_CACHE_RDS)
tree_edges <- tree_cache$tree_edges
tip_labels_df <- tree_cache$tip_labels_df
x_rng <- tree_cache$x_rng
y_rng <- tree_cache$y_rng
atlas_fig4 <- tree_cache$atlas_fig4

# Every tree panel now needs real per-cell expression (matrix-only rows can lean on atlas_fig4's
# precomputed whole-segment stats, but pseudotime-binned tree panels can't). This is exactly the
# set gene_specs$*$matrix_rows currently declares.
required_features <- bind_rows(lapply(names(gene_specs), function(g) {
  mr <- gene_specs[[g]]$matrix_rows
  tibble(gene = g, label = names(mr), feature = unname(mr), assay = ifelse(mr == g, "RNA", "iso"))
})) |> distinct(gene, label, feature, assay)

# A cache built for an earlier, smaller gene_specs (e.g. before a new isoform was added) will
# load without error but silently be missing that isoform's rows — bin_for_tree's left_join
# then finds zero matches, and the tree panel renders with every dot dropped and no error at
# all. Explicitly checking coverage here turns that into a rebuild instead of a silent blank
# panel (this exact failure mode already happened once with a differently-worded label).
cache_is_valid <- FALSE
if (file.exists(CELL_CACHE_RDS)) {
  cache <- readRDS(CELL_CACHE_RDS)
  have <- distinct(cache$expr_long, gene, label, feature)
  missing_features <- dplyr::anti_join(required_features, have, by = c("gene", "label", "feature"))
  cache_is_valid <- nrow(missing_features) == 0
  if (!cache_is_valid) {
    message("Cached per-cell data is missing ", nrow(missing_features), " required feature(s) — rebuilding cache:")
    print(missing_features)
  }
}

if (cache_is_valid) {

  message("Found cached per-cell/per-feature data (covers all required features) — skipping the large Seurat/URD reload: ", CELL_CACHE_RDS)
  cell_meta <- cache$cell_meta
  expr_long <- cache$expr_long

} else {

  NO_MT_MERGED_QS <- file.path(ROOT_DIR, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs")

  message("Loading atlas session (URD tree, query_seurat)...")
  source(file.path(ROOT_DIR, "code/atlas_session_setup.R"))

  message("Loading merged isoform/gene expression object (this is large, be patient)...")
  merged_cortex <- qs::qread(NO_MT_MERGED_QS)

  cell_meta <- tibble(
    cell = colnames(query_seurat),
    tree_x = query_seurat$tree_x,
    tree_y = query_seurat$tree_y,
    segment = as.character(query_seurat$matched_segment),
    segment_conf = query_seurat$matched_segment_conf,
    pseudotime = query_seurat$matched_pseudotime,
    in_scope = query_seurat$urd_in_scope
  ) |>
    filter(
      in_scope,
      !is.na(tree_x), !is.na(tree_y), !is.na(pseudotime),
      !is.na(segment), segment %in% names(segment_labels),
      segment_conf >= SEG_CONF_THRESH,
      cell %in% colnames(merged_cortex)
    ) |>
    select(-in_scope)

  message("Pulling per-cell expression for ", nrow(required_features), " gene/isoform features...")
  expr_long <- bind_rows(lapply(seq_len(nrow(required_features)), function(i) {
    fl <- required_features[i, ]
    expr <- as.numeric(LayerData(merged_cortex, assay = fl$assay, layer = "data")[fl$feature, cell_meta$cell, drop = TRUE])
    tibble(cell = cell_meta$cell, gene = fl$gene, label = fl$label, feature = fl$feature, expr = expr)
  }))

  saveRDS(list(cell_meta = cell_meta, expr_long = expr_long), CELL_CACHE_RDS)
  message("Cached per-cell/per-feature data to: ", CELL_CACHE_RDS)
}

# ── Everything below only needs the (now cached) lightweight tables ────────────────────────

# Adaptive bin count per segment (see TARGET_CELLS_PER_BIN note above).
# (Native |> doesn't support magrittr's `.` placeholder, so this stays as two steps.)
n_bins_tbl <- cell_meta |>
  count(segment, name = "n_seg_cells") |>
  mutate(n_bins = pmax(MIN_BINS, pmin(MAX_BINS, round(n_seg_cells / TARGET_CELLS_PER_BIN))))
n_bins_for_segment <- setNames(n_bins_tbl$n_bins, n_bins_tbl$segment)
message("Adaptive bins per segment: ", paste(names(n_bins_for_segment), "=", n_bins_for_segment, collapse = ", "))

feature_tau_adv <- function(feature, assay) {
  if (assay == "RNA") {
    tau <- atlas_fig4 |> filter(gene_symbol == feature) |> pull(gene_lineage_tau) |> unique() |> head(1)
    return(list(tau = tau, adv = NA_real_, is_novel = FALSE))
  }
  row <- atlas_fig4 |> filter(transcript_id == feature) |> slice_head(n = 1)
  list(tau = row$lineage_tau, adv = row$specificity_advantage, is_novel = isTRUE(row$is_novel))
}

# Which leaf segment (Astroglia/CFuPN/CPN/GlialPrec) a feature is truly most enriched in,
# using the SAME whole-segment aggregate the matrix panel displays (atlas_fig4's precomputed
# columns) — NOT the pseudotime-binned tree data. Picking the top bin from bin_df instead can
# get outvoted by one noisy small bin in a neighbouring segment (this happened for real: RPS24's
# CFuPN isoform 2 has whole-segment means of 0.449 in CFuPN vs 0.360 in CPN, clearly CFuPN, but
# taking the single highest of ~9 CFuPN bins vs ~9 CPN bins occasionally handed CPN the badge).
top_leaf_for_feature <- function(feature) {
  row <- atlas_fig4 |> filter(transcript_id == feature) |> slice_head(n = 1)
  vals <- vapply(leaf_segments, function(seg_id) row[[paste0("mean_expr_", seg_col_suffix[[seg_id]])]], numeric(1))
  names(vals)[which.max(vals)]
}

short_id <- function(feature) {
  if (!grepl("-", feature)) return(feature)
  gene <- sub("^.*-", "", feature)
  tid <- sub(paste0("-", gene, "$"), "", feature)
  sub("\\.[0-9]+$", "", tid)
}

EXPR_PALETTE <- c("#FFF7EC", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000")
tint <- function(hex, frac) colorRampPalette(c("white", hex))(101)[round(frac * 100) + 1]

tip_labels_abbrev_df <- tip_labels_df |>
  mutate(label = recode(label, "Astroglia" = "Ast", "CFuPN" = "CFu", "CPN" = "CPN", "GlialPrec" = "OPC"))   # 2026-12-16: tip "GIP" -> "OPC"

y_rng_panel <- c(y_rng[1], y_rng[2] + 0.10)
fmt_rel <- function(x) sub("^-", "\u2212", sprintf("%+.2f", x))          # relative specificity with a true minus sign
DISPLAY_LABEL <- c("Constitutive isoform" = "Reduced-specificity isoform")   # display only; cache/gene_specs keep the old key
display_label <- function(x) ifelse(x %in% names(DISPLAY_LABEL), DISPLAY_LABEL[x], x)

classify_highlight <- function(adv) {
  if (is.na(adv)) return(NULL)
  if (adv <= -0.2) return(list(fill = tint("#3B6EA8", 0.09), tag = "◄ reduced specificity", text_colour = "#1F4E86"))
  if (adv >= 0.2)  return("lineage")
  NULL
}

# ── Tree dot panel: pseudotime-binned, jittered, small dots ────────────────────────────────
bin_for_tree <- function(gene, label) {
  df <- cell_meta |>
    left_join(expr_long |> filter(gene == !!gene, label == !!label), by = "cell") |>
    group_by(segment) |>
    mutate(pt_bin = dplyr::ntile(pseudotime, n_bins_for_segment[[dplyr::first(segment)]]),
           bin_id = paste(segment, pt_bin, sep = "_")) |>
    ungroup()

  bin_meta <- df |>
    group_by(bin_id, segment) |>
    summarise(
      n_cells = n(),
      tree_x = median(tree_x), tree_y = median(tree_y),
      pct_detected = 100 * mean(expr > 0), mean_expr = mean(expr),
      .groups = "drop"
    ) |>
    filter(n_cells >= MIN_CELLS_PER_BIN) |>
    mutate(
      scaled_expr = if (max(mean_expr, na.rm = TRUE) > 0) mean_expr / max(mean_expr, na.rm = TRUE) else 0,
      tree_x_j = tree_x + runif(n(), -TREE_JITTER_X, TREE_JITTER_X)
    )
  bin_meta
}

make_tree_panel <- function(bin_df, col_header, feature_label, feature_id, tau, adv = NA_real_,
                             is_novel = FALSE, highlight = NULL) {

  title <- paste0(col_header, "\n", feature_label, " · ", feature_id)
  metric <- if (is.na(adv)) sprintf("gene τ %.2f", tau) else sprintf("τ %.2f | relative %s", tau, fmt_rel(adv))

  p <- ggplot() +
    geom_segment(data = tree_edges, aes(x = x1, y = y1, xend = x2, yend = y2),
                 colour = "#B8B8B8", linewidth = 0.35, lineend = "round", inherit.aes = FALSE) +
    geom_point(data = bin_df |> arrange(scaled_expr),
               aes(x = tree_x_j, y = tree_y, size = pct_detected, fill = scaled_expr),
               shape = 21, colour = "grey30", stroke = 0.12, alpha = 0.95) +
    geom_label(data = tip_labels_abbrev_df, aes(x = tree_x, y = tree_y, label = label),
               inherit.aes = FALSE, size = 2.2, fontface = "bold", colour = "#2C2C2C",
               fill = scales::alpha("white", 0.9), linewidth = 0, label.padding = unit(0.09, "lines"))

  badge_bits <- c(if (is_novel) "★", if (!is.null(highlight)) highlight$tag)
  if (length(badge_bits)) {
    p <- p + annotate("text", x = mean(x_rng), y = y_rng_panel[2] - 0.012,
                       label = paste(badge_bits, collapse = "  "), hjust = 0.5, vjust = 1,
                       size = 2.3, fontface = "bold",
                       colour = if (!is.null(highlight)) highlight$text_colour else "#B5850C")
  }

  p +
    scale_fill_gradientn(colours = EXPR_PALETTE, limits = c(0, 1), guide = "none") +
    scale_size_continuous(range = DOT_SIZE_RANGE, limits = c(0, 100), guide = "none") +
    coord_cartesian(xlim = x_rng + c(-0.14, 0.14), ylim = y_rng_panel, expand = FALSE, clip = "off") +
    labs(title = title, subtitle = metric, x = NULL, y = NULL) +
    theme_void(base_size = 7.6, base_family = "Arial") +
    theme(
      plot.title = element_text(size = 6.9, face = "bold", hjust = 0.5, lineheight = 1.1, margin = margin(b = 2)),
      plot.subtitle = element_text(size = 6.1, colour = "#5A5A5A", hjust = 0.5, margin = margin(b = 2)),
      panel.background = if (!is.null(highlight)) element_rect(fill = highlight$fill, colour = NA) else element_blank(),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(2, 3, 1, 3)
    )
}

# ── Segment x isoform dot matrix ────────────────────────────────────────────────────────────
# Gene (RNA) rows come from the cached per-cell table (RNA has no precomputed per-segment table
# in atlas_fig4). Isoform rows are pulled straight from atlas_fig4's own precomputed per-segment
# columns — this works for ANY transcript_id, including ones never added to the per-cell cache
# (e.g. the new QKI isoform below), with no need to reload the big Seurat object.
summarise_whole_segment <- function(gene, labels_named) {
  bind_rows(lapply(names(labels_named), function(lbl) {
    feature <- unname(labels_named[lbl])

    seg_df <- if (feature == gene) {
      cell_meta |>
        left_join(expr_long |> filter(gene == !!gene, label == !!lbl), by = "cell") |>
        group_by(segment) |>
        summarise(pct_detected = 100 * mean(expr > 0), mean_expr = mean(expr), .groups = "drop")
    } else {
      row <- atlas_fig4 |> filter(transcript_id == feature) |> slice_head(n = 1)
      bind_rows(lapply(names(segment_labels), function(seg_id) {
        suf <- seg_col_suffix[[seg_id]]
        tibble(segment = seg_id,
               pct_detected = row[[paste0("pct_detecting_", suf)]],
               mean_expr = row[[paste0("mean_expr_", suf)]])
      }))
    }

    seg_df |> mutate(label = lbl, feature = feature, segment_name = segment_labels[segment])
  })) |>
    mutate(
      scaled_expr = ave(mean_expr, label, FUN = function(x) if (max(x) > 0) x / max(x) else x),
      segment_name = factor(segment_name, levels = segment_order)
    )
}

make_matrix_panel <- function(gene, labels_named) {
  mat_df <- summarise_whole_segment(gene, labels_named)
  metric_df <- tibble(label = names(labels_named), feature = unname(labels_named)) |>
    rowwise() |>
    mutate(assay = if (feature == gene) "RNA" else "iso",
           ta = list(feature_tau_adv(feature, assay)),
           metric = if (assay == "RNA") sprintf("gene τ %.2f", ta$tau) else sprintf("τ %.2f | relative %s", ta$tau, fmt_rel(ta$adv)),
           is_novel = ta$is_novel) |>
    ungroup() |>
    mutate(label = factor(display_label(label), levels = display_label(rev(names(labels_named)))))

  mat_df <- mat_df |> mutate(label = factor(display_label(label), levels = display_label(rev(names(labels_named)))))

  ggplot(mat_df, aes(x = segment_name, y = label)) +
    geom_point(aes(size = pct_detected, fill = scaled_expr), shape = 21, colour = "grey25", stroke = 0.18) +
    geom_text(data = metric_df, aes(x = length(segment_order) + 0.65, y = label, label = metric),
              inherit.aes = FALSE, hjust = 0, size = 2.15, colour = "grey20", family = "Arial") +
    geom_text(data = metric_df |> filter(is_novel),
              aes(x = -0.05, y = label, label = "★"), inherit.aes = FALSE, hjust = 1,
              size = 2.4, colour = "#B5850C") +
    scale_fill_gradientn(colours = EXPR_PALETTE, limits = c(0, 1), guide = "none") +
    scale_size_continuous(range = DOT_SIZE_RANGE * 1.05, limits = c(0, 100), guide = "none") +
    scale_x_discrete(drop = FALSE) +
    coord_cartesian(xlim = c(0.5, length(segment_order) + 2.3), clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 7.2, base_family = "Arial") +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(angle = 35, hjust = 1, size = 5.9, colour = "grey15"),
      axis.text.y = element_text(size = 6.6, colour = "grey15", lineheight = 0.9),
      plot.margin = margin(2, 2, 0, 2)
    )
}

# ── Shared legend strip ──────────────────────────────────────────────────────────────────
make_legend_strip <- function() {
  grad_raster <- matrix(colorRampPalette(EXPR_PALETTE)(256), nrow = 1)
  pct_breaks <- c(25, 50, 75, 100)
  dot_x <- seq(0.30, 0.50, length.out = length(pct_breaks))
  dot_size_pt <- scales::rescale(pct_breaks, to = DOT_SIZE_RANGE * 1.9, from = c(0, 100))

  p <- ggplot() +
    annotation_raster(grad_raster, xmin = 0.02, xmax = 0.16, ymin = 0.58, ymax = 0.74) +
    annotate("rect", xmin = 0.02, xmax = 0.16, ymin = 0.58, ymax = 0.74, fill = NA, colour = "#B0B0B0", linewidth = 0.25) +
    annotate("text", x = 0.09, y = 0.90, label = "Mean expression (feature-scaled)", size = 2.7, fontface = "bold", colour = "#2C2C2C") +
    annotate("text", x = 0.02, y = 0.46, label = "low", hjust = 0, size = 2.5, colour = "#4A4A4A") +
    annotate("text", x = 0.16, y = 0.46, label = "high", hjust = 1, size = 2.5, colour = "#4A4A4A") +
    annotate("text", x = mean(c(0.30, 0.50)), y = 0.90, label = "% of cells expressing", size = 2.7, fontface = "bold", colour = "#2C2C2C")

  for (i in seq_along(pct_breaks)) {
    p <- p +
      annotate("point", x = dot_x[i], y = 0.68, size = dot_size_pt[i], shape = 21, fill = "#B0392F", colour = "grey25", stroke = 0.2) +
      annotate("text", x = dot_x[i], y = 0.38, label = paste0(pct_breaks[i], "%"), hjust = 0.5, size = 2.5, colour = "#4A4A4A")
  }

  p +
    annotate("rect", xmin = 0.60, xmax = 0.615, ymin = 0.605, ymax = 0.715, fill = tint("#3B6EA8", 0.45), colour = NA) +
    annotate("text", x = 0.627, y = 0.66, label = "reduced specificity (≤ −0.2)", hjust = 0, size = 2.6, colour = "#2C2C2C") +
    annotate("rect", xmin = 0.60, xmax = 0.615, ymin = 0.445, ymax = 0.555, fill = tint("#C73E3A", 0.45), colour = NA) +
    annotate("text", x = 0.627, y = 0.50, label = "increased specificity (≥ 0.2)", hjust = 0, size = 2.6, colour = "#2C2C2C") +
    annotate("text", x = 0.60, y = 0.34, label = "★ novel (Bambu-only) isoform", hjust = 0, size = 2.6, colour = "#2C2C2C") +
    annotate("text", x = 0.60, y = 0.90, label = "Relative specificity", size = 2.7, fontface = "bold", colour = "#2C2C2C", hjust = 0) +
    annotate("text", x = 0.845, y = 0.90, label = "Tree tips", size = 2.7, fontface = "bold", colour = "#2C2C2C", hjust = 0) +
    annotate("text", x = 0.845, y = 0.66, label = "Ast, astroglia; CFu, CFuPN", hjust = 0, size = 2.35, colour = "#2C2C2C") +
    annotate("text", x = 0.845, y = 0.50, label = "CPN=CPN, OPC=OPC", hjust = 0, size = 2.35, colour = "#2C2C2C") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void(base_family = "Arial") +
    theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(1, 6, 1, 6))
}

# ── Build one gene's tree block and matrix block SEPARATELY (no longer combined side by side)

# Every matrix row gets its own tree panel now. Each isoform panel classifies itself off its
# own adv (no single designated "badge_feature" — a QKI row like the Astroglia-leaning
# isoform, adv +0.12, correctly gets no badge since it's below the +0.2 threshold, while
# Constitutive and the CFuPN/Astroglia isoforms each get their own). Returns the raw list of
# panels (not yet wrapped) so the combined multi-gene figure can pad it with blank spacers.
build_gene_tree_panel_list <- function(gene) {
  spec <- gene_specs[[gene]]

  lapply(names(spec$matrix_rows), function(lbl) {
    feature <- unname(spec$matrix_rows[[lbl]])
    bin_df <- bin_for_tree(gene, lbl)
    assay <- if (feature == gene) "RNA" else "iso"
    ta <- feature_tau_adv(feature, assay)

    col_header <- if (lbl == "Gene") "Gene (all isoforms)" else if (lbl == "Canonical/top") "Canonical isoform" else display_label(lbl)
    highlight <- if (feature != gene) {
      hk <- classify_highlight(ta$adv)
      if (identical(hk, "lineage")) {
        top_leaf <- top_leaf_for_feature(feature)
        list(fill = tint("#C73E3A", 0.10), tag = paste0("▶ ", segment_labels[[top_leaf]]), text_colour = "#8C1D1D")
      } else hk
    } else NULL

    make_tree_panel(bin_df, col_header, gene, if (feature == gene) "Gene" else short_id(feature),
                     tau = ta$tau, adv = ta$adv, is_novel = ta$is_novel, highlight = highlight)
  })
}

build_gene_tree_block <- function(gene) {
  wrap_plots(build_gene_tree_panel_list(gene), nrow = 1) +
    plot_annotation(
      title = gene,
      theme = theme(
        plot.title = element_text(size = 11.5, face = "bold", family = "Arial", margin = margin(b = 1)),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(3, 6, 1, 6)
      )
    )
}

build_gene_matrix_block <- function(gene) {
  spec <- gene_specs[[gene]]
  make_matrix_panel(gene, spec$matrix_rows) +
    labs(title = gene) +
    theme(plot.title = element_text(size = 11.5, face = "bold", family = "Arial", margin = margin(b = 3)))
}

message("Building gene showcase panels for: ", paste(names(gene_specs), collapse = ", "))
tree_blocks <- lapply(names(gene_specs), build_gene_tree_block)
matrix_blocks <- lapply(names(gene_specs), build_gene_matrix_block)
names(tree_blocks) <- names(matrix_blocks) <- names(gene_specs)

LEGEND_HEIGHTS <- c(1, 0.28)

# individual per-gene files — tree and matrix saved as two separate figures, one file per gene.
# Every gene now gets its own tree column count (QKI 4, RPS24 5, HIKESHI 3), so there's no
# longer a shared combined tree figure across genes — columns wouldn't line up across rows of
# differing width, and per-gene files were the point of this request anyway.
TREE_PANEL_WIDTH_PER_COL <- 1.85   # narrower per panel than the previous 2.4in/column

for (gene in names(gene_specs)) {
  n_cols <- length(gene_specs[[gene]]$matrix_rows)
  # The legend strip shares the tree row's width (patchwork's `/` forces equal column widths
  # when stacking), and its longer text ("lineage-specific (adv >= +0.2)") needs a minimum
  # amount of room regardless of column count — floor at 7.2in (HIKESHI's 3 columns would
  # otherwise compress to 5.55in and the legend text overlaps).
  tree_width <- max(7.2, TREE_PANEL_WIDTH_PER_COL * n_cols)
  tree_combo <- (wrap_elements(full = tree_blocks[[gene]]) / wrap_elements(full = make_legend_strip())) +
    plot_layout(heights = LEGEND_HEIGHTS)
  ggsave(file.path(MOCKUP_OUT_DIR, paste0(gene, "_tree_panel.pdf")), tree_combo, width = tree_width, height = 2.9, device = cairo_pdf)
  ggsave(file.path(MOCKUP_OUT_DIR, paste0(gene, "_tree_panel.png")), tree_combo, width = tree_width, height = 2.9, dpi = 600, bg = "white")
  ggsave(file.path(MOCKUP_OUT_DIR, paste0(gene, "_tree_panel.svg")), tree_combo, width = tree_width, height = 2.9)

  n_rows <- length(gene_specs[[gene]]$matrix_rows)
  matrix_combo <- (wrap_elements(full = matrix_blocks[[gene]]) / wrap_elements(full = make_legend_strip())) +
    plot_layout(heights = LEGEND_HEIGHTS)
  ggsave(file.path(MOCKUP_OUT_DIR, paste0(gene, "_isoform_matrix.pdf")), matrix_combo, width = 6.6, height = 1.1 + 0.42 * n_rows, device = cairo_pdf)
  ggsave(file.path(MOCKUP_OUT_DIR, paste0(gene, "_isoform_matrix.png")), matrix_combo, width = 6.6, height = 1.1 + 0.42 * n_rows, dpi = 600, bg = "white")
  ggsave(file.path(MOCKUP_OUT_DIR, paste0(gene, "_isoform_matrix.svg")), matrix_combo, width = 6.6, height = 1.1 + 0.42 * n_rows)
}

# combined multi-gene tree figure (all genes stacked, one file). Every real panel is the same
# width as it is in RPS24's own individual file (the gene with the most isoforms): each gene's
# panel list is padded with blank spacer panels up to RPS24's column count, so patchwork divides
# each row's shared width into the SAME number of slots — QKI/HIKESHI just leave some of theirs
# empty on the right instead of stretching their real panels wider to fill the row.
tree_col_counts <- vapply(gene_specs, function(s) length(s$matrix_rows), numeric(1))
max_tree_cols <- max(tree_col_counts)
combined_tree_width <- max(7.2, TREE_PANEL_WIDTH_PER_COL * max_tree_cols)

padded_tree_blocks <- lapply(names(gene_specs), function(gene) {
  panels <- build_gene_tree_panel_list(gene)
  n_missing <- max_tree_cols - length(panels)
  if (n_missing > 0) panels <- c(panels, replicate(n_missing, plot_spacer(), simplify = FALSE))
  wrap_plots(panels, nrow = 1) +
    plot_annotation(
      title = gene,
      theme = theme(
        plot.title = element_text(size = 11.5, face = "bold", family = "Arial", margin = margin(b = 1)),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(3, 6, 1, 6)
      )
    )
})

combined_trees <- wrap_plots(lapply(padded_tree_blocks, function(b) wrap_elements(full = b)), ncol = 1) /
  wrap_elements(full = make_legend_strip()) +
  plot_layout(heights = c(1, 1, 1, 0.30)) +
  plot_annotation(
    title = "QKI, RPS24, HIKESHI — isoform expression on the projected cortical lineage tree",
    subtitle = "Real per-cell pseudotime, binned per segment (adaptive bin count), jittered; dot size = % of cells expressing, colour = mean expression (feature-scaled).",
    theme = theme(
      plot.title = element_text(size = 13.5, face = "bold", family = "Arial", margin = margin(b = 2)),
      plot.subtitle = element_text(size = 7.6, family = "Arial", colour = "#3D3D3D", margin = margin(b = 6)),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(8, 10, 6, 10)
    )
  )
ggsave(file.path(MOCKUP_OUT_DIR, "QKI_RPS24_HIKESHI_tree_panels.pdf"), combined_trees, width = combined_tree_width, height = 9.6, device = cairo_pdf)
ggsave(file.path(MOCKUP_OUT_DIR, "QKI_RPS24_HIKESHI_tree_panels.png"), combined_trees, width = combined_tree_width, height = 9.6, dpi = 600, bg = "white")
ggsave(file.path(MOCKUP_OUT_DIR, "QKI_RPS24_HIKESHI_tree_panels.svg"), combined_trees, width = combined_tree_width, height = 9.6)

# combined multi-gene isoform-matrix-only figure — block heights proportional to each gene's
# actual row count (QKI 4, RPS24 5, HIKESHI 3), legend sized like ~2 extra rows
matrix_row_counts <- vapply(gene_specs, function(s) length(s$matrix_rows), numeric(1))
combined_matrices <- wrap_plots(lapply(matrix_blocks, function(b) wrap_elements(full = b)), ncol = 1) /
  wrap_elements(full = make_legend_strip()) +
  plot_layout(heights = c(matrix_row_counts, 2))
combined_matrix_height <- 1.2 + 0.42 * (sum(matrix_row_counts) + 2)
combined_matrices <- combined_matrices +
  plot_annotation(
    title = "QKI, RPS24, HIKESHI — isoform x segment expression matrix",
    subtitle = "Every curated isoform per gene, aggregated across each whole tree segment. Dot size = % of cells expressing, colour = mean expression (feature-scaled).",
    theme = theme(
      plot.title = element_text(size = 13.5, face = "bold", family = "Arial", margin = margin(b = 2)),
      plot.subtitle = element_text(size = 7.6, family = "Arial", colour = "#3D3D3D", margin = margin(b = 6)),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(8, 10, 6, 10)
    )
  )
ggsave(file.path(MOCKUP_OUT_DIR, "QKI_RPS24_HIKESHI_isoform_matrix.pdf"), combined_matrices, width = 8.6, height = combined_matrix_height, device = cairo_pdf)
ggsave(file.path(MOCKUP_OUT_DIR, "QKI_RPS24_HIKESHI_isoform_matrix.png"), combined_matrices, width = 8.6, height = combined_matrix_height, dpi = 600, bg = "white")
ggsave(file.path(MOCKUP_OUT_DIR, "QKI_RPS24_HIKESHI_isoform_matrix.svg"), combined_matrices, width = 8.6, height = combined_matrix_height)

all_values <- bind_rows(lapply(names(gene_specs), function(g) {
  summarise_whole_segment(g, gene_specs[[g]]$matrix_rows) |> mutate(gene = g)
}))
readr::write_csv(all_values, file.path(MOCKUP_OUT_DIR, "QKI_RPS24_HIKESHI_gene_showcase_values.csv"))

message("Saved gene showcase panels to: ", MOCKUP_OUT_DIR)
