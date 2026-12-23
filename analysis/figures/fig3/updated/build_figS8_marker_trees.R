#!/usr/bin/env Rscript
# Supplementary Figure S8 (2026-10-20 for "canonical markers localised to their corresponding branches"): six canonical
# markers on the URD reference tree, restyled from build_panelD_markers_tree.R (the old Fig 3D).
#   Order follows development: radial glia (HES1), intermediate progenitors (EOMES), then the four branch tips - CFuPN (BCL11B),
#   CPN (CUX2), astroglia (GFAP), glial precursors (OLIG1).
#   Each dot = one pseudotime bin of query cells within one URD segment (adaptive bins: round(n / 35) per segment, 3-9 bins,
#   bins under 8 cells dropped - the same binning as the old panel); placed at the bin's median tree position with a small
#   horizontal jitter for legibility. Size = % of the bin's cells detecting the gene; colour = the bin's mean expression
#   (log-normalised RNA), scaled to the gene's highest bin. Tips named in the panel A colours.
# Input: panelD_cache.rds (7,645 confidently mapped query cells, tree edges and marker expression, written by
# build_panelD_markers_tree.R), so no Seurat object is loaded. Drawn S x larger and scaled back (fig3_pdf_helpers.R).
# Output (PDF only): FigS8_marker_trees.pdf, FigS8_marker_trees_values.csv
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- "."
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
source(file.path(OUT, "fig3_pdf_helpers.R"))
W <- as.numeric(Sys.getenv("PANEL_W_MM", "180")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "112"))
S <- 4
BASE <- 7 * S; FONT <- "Arial"; INK <- "grey10"; MUTED <- "grey40"
TARGET_CELLS_PER_BIN <- 35; MIN_BINS <- 3; MAX_BINS <- 9; MIN_CELLS_PER_BIN <- 8; TREE_JITTER_X <- 0.055
DOT_RANGE <- c(0.5, 4.2) * S
# S8B_COMPACT=1 (2026-12-16): the six markers in ONE row, smaller dots and text -> FigS8B_marker_trees_compact.pdf (180 x 56 mm)
COMPACT <- Sys.getenv("S8B_COMPACT") == "1"
if (COMPACT) { H <- as.numeric(Sys.getenv("PANEL_H_MM", "44")); DOT_RANGE <- c(0.3, 2.1) * S }   # 56 -> 44 mm
TIP_SIZE <- if (COMPACT) 3.5 * S / .pt else (BASE - S) / .pt
X_PAD <- if (COMPACT) 0.5 else 0.3
TITLE_SIZE <- if (COMPACT) BASE else BASE; SUB_SIZE <- if (COMPACT) BASE - 1.5 * S else BASE - S
EXPR_PALETTE <- c("#FFF7EC", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000")   # as the old panel
TIP_COLS <- c(CFuPN = "#377EB8", CPN = "#4DAF4A", Astroglia = "#E41A1C", OPC = "#984EA3")   # = Fig 3A-C; 2026-12-16 GlialPrec -> OPC
# 2026-12-16: SATB2 replaces CUX2 as the general CPN marker (CUX2 better marks newborn CPNs). SATB2 values come from
# cache/figS8_extra_marker_expr.rds (build_figS8_extra_markers_cache.R; same object, layer and cells as panelD_cache.rds, self-checked).
# CUX2 version kept: build_figS8_marker_trees_v1_CUX2_2026-10-20.R / FigS8_marker_trees_CUX2_2026-10-20.pdf
MARKERS <- c(HES1 = "Radial glia", EOMES = "Intermediate progenitors", BCL11B = "CFuPN (deep layer)",
             SATB2 = "CPN (upper layer)", GFAP = "Astroglia", OLIG1 = "OPC")
set.seed(42)

cache <- readRDS(file.path(OUT, "panelD_cache.rds"))
cells <- as.data.table(cache$cell_meta); expr <- cache$marker_expr; edges <- as.data.table(cache$tree_edges)
extra <- readRDS(file.path(OUT, "cache/figS8_extra_marker_expr.rds"))
stopifnot(identical(colnames(extra), colnames(expr)))
expr <- rbind(expr, extra[setdiff(rownames(extra), rownames(expr)), , drop = FALSE])
stopifnot(all(names(MARKERS) %in% rownames(expr)), all(cells$cell %in% colnames(expr)))
tips <- as.data.table(cache$tip_labels_abbrev_df)[, label := c(CFu = "CFuPN", CPN = "CPN", Ast = "Astroglia", GIP = "OPC")[label]]
nb <- cells[, .(n_bins = pmax(MIN_BINS, pmin(MAX_BINS, round(.N / TARGET_CELLS_PER_BIN)))), by = segment]
cells <- merge(cells, nb, by = "segment")
cells[, pt_bin := dplyr::ntile(pseudotime, n_bins[1]), by = segment]

bins <- rbindlist(lapply(names(MARKERS), function(g) {
  d <- copy(cells)[, e := as.numeric(expr[g, cell])]
  b <- d[, .(n_cells = .N, tree_x = median(tree_x), tree_y = median(tree_y), pct = 100 * mean(e > 0), mean_expr = mean(e)),
         by = .(segment, pt_bin)][n_cells >= MIN_CELLS_PER_BIN]
  b[, `:=`(gene = g, scaled = mean_expr / max(mean_expr), x_j = tree_x + runif(.N, -TREE_JITTER_X, TREE_JITTER_X),
           overall_pct = 100 * mean(d$e > 0))]
}))
bins[, gene := factor(gene, names(MARKERS))]

panel <- function(g) {
  b <- bins[gene == g][order(scaled)]
  ggplot() +
    geom_segment(data = edges, aes(x = x1, y = y1, xend = x2, yend = y2), colour = "#C4C4C4", linewidth = (if (COMPACT) 0.25 else 0.4) * S,
                 lineend = "round") +
    geom_point(data = b, aes(x_j, tree_y, size = pct, fill = scaled), shape = 21, colour = "grey30", stroke = (if (COMPACT) 0.08 else 0.12) * S) +
    geom_text(data = tips, aes(tree_x, tree_y + 0.012, label = label, colour = label), vjust = 0, fontface = "bold",
              size = TIP_SIZE, family = FONT) +
    scale_colour_manual(values = TIP_COLS, guide = "none") +
    scale_fill_gradientn(colours = EXPR_PALETTE, limits = c(0, 1), breaks = c(0, 1), labels = c("low", "high"),
                         name = "Mean expression (scaled to the gene's maximum)") +
    scale_size_continuous(range = DOT_RANGE, limits = c(0, 100), breaks = c(25, 50, 75, 100), labels = function(x) paste0(x, "%"),
                          name = "Cells detecting the gene") +
    coord_cartesian(xlim = cache$x_rng + c(-X_PAD, X_PAD), ylim = c(cache$y_rng[1] - 0.01, cache$y_rng[2] + 0.075), expand = FALSE,
                    clip = "off") +
    labs(title = sprintf("<i>%s</i>", g), subtitle = sprintf(if (COMPACT) "%s\ndetected in %.0f%% of cells" else "%s · detected in %.0f%% of cells",
                                                             MARKERS[[g]], b$overall_pct[1])) +
    theme_void(base_size = BASE, base_family = FONT) +
    theme(plot.title = element_text(size = TITLE_SIZE, face = "bold.italic", hjust = 0.5, colour = INK, margin = margin(b = 0.5 * S)),
          plot.subtitle = element_text(size = SUB_SIZE, hjust = 0.5, colour = MUTED, lineheight = 1.05, margin = margin(b = (if (COMPACT) 1 else 1.5) * S)),
          plot.margin = if (COMPACT) margin(1 * S, 1.2 * S, 1 * S, 1.2 * S) else margin(2 * S, 3 * S, 2 * S, 3 * S))
}
ps <- lapply(names(MARKERS), function(g) panel(g) + labs(title = g))
p <- wrap_plots(ps, nrow = if (COMPACT) 1 else 2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.title = element_text(size = BASE - S, colour = INK, lineheight = 1),
        legend.text = element_text(size = BASE - S, colour = INK), legend.key.width = unit(6 * S, "mm"),
        legend.key.height = unit(2.4 * S, "mm"), legend.spacing.x = unit(8 * S, "mm"), legend.margin = margin(0, 6 * S, 0, 6 * S))
p <- p & guides(fill = guide_colourbar(order = 1, title.position = "top", frame.colour = "grey60",
                                       frame.linewidth = 0.2 * S, ticks = FALSE),
                size = guide_legend(order = 2, title.position = "top", nrow = 1,
                                    override.aes = list(fill = "#D7301F", colour = "grey30")))
out <- file.path(OUT, if (COMPACT) "FigS8B_marker_trees_compact.pdf" else "FigS8_marker_trees.pdf")
save_pdf_scaled(p, out, W, H, S)
fwrite(bins[, .(gene, segment, pt_bin, n_cells, tree_x, tree_y, pct_detected = round(pct, 2), mean_expr = signif(mean_expr, 4),
                scaled_expr = round(scaled, 4))], file.path(OUT, "FigS8_marker_trees_values.csv"))
cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", out, W, H))
print(bins[, .(overall_pct = round(overall_pct[1], 1), bins = .N), by = gene])
