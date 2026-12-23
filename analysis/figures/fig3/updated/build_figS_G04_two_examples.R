#!/usr/bin/env Rscript
# Two worked examples of the shared projection-neuron RNA-processing program (CFuPN-G04 / CPN-G04), 2026-12-16.
#   Per example (one row each): LEFT the isoform on the URD reference tree, drawn as Fig. S8B (build_figS8_marker_trees.R): each dot =
#   one pseudotime bin of query cells within one URD segment (round(n / 35) bins per segment, 3-9, bins < 8 cells dropped), placed at
#   the bin's median tree position (small x jitter); size = % of the bin's cells detecting the isoform; colour = the bin's mean
#   expression (reads per 10,000 normalised reads per cell) scaled to the isoform's highest bin.
#   RIGHT observed expression along pseudotime in the CFuPN, CPN and astroglial lineages, normalised as tradeSeq: per lineage, the
#   cells tradeSeq assigned to it, equal-width pseudotime bins (EDGES, same as FigS_G04_heatmap), summed isoform reads / summed
#   exp(offset) x 1e4 = reads per 10,000 normalised reads (absolute scale, so the size of the change is visible); bins < 20 cells
#   dropped. Grey band = lineage specification (CFuPN/CPN branch point of the reference tree -> median pseudotime of newborn PNs);
#   dotted lines = median pseudotime of aRG, IPs, newborn PNs and PNs (as build_figS_G04_examples.R).
# Examples chosen 2026-12-16 from the 457 isoforms in BOTH G04 modules: DDX23-201 (MANE Select; core spliceosome, named in the text;
#   max/min over bins 5.4x CFuPN, 8.3x CPN vs 2.0x astroglia) and HNRNPC-201 (hnRNP, named as a class in the text; most abundant
#   candidate, peak ~3 reads per 10,000; not the canonical isoform).
# Inputs: cache/figS_G04_heatmap_cache.rds (build_figS_G04_heatmap.R: counts, tradeSeq offsets, lineage assignments, pseudotimes),
#   panelD_cache.rds (tree positions + edges of the same 7,645 cells), panelC_cache.rds (cell types), cache/panelAB_reference_tree.rds.
# Output (PDF only): FigS_G04_two_examples.pdf, FigS_G04_two_examples_values.csv
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(Matrix) })
ROOT <- "."
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
source(file.path(OUT, "fig3_pdf_helpers.R"))
W <- as.numeric(Sys.getenv("PANEL_W_MM", "180")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "112"))
S <- 4; FONT <- "Arial"; BASE <- 7 * S; INK <- "#1A1A1A"; MUTED <- "#5A5A5A"
TXT <- function(pt) pt * S / .pt
# Revision 2 (same day): DDX23-201 (~0.1-0.35 reads per 10,000) was too noisy as observed data and HNRNPC-201 also dipped in astroglia;
# replaced after ranking all 457 shared isoforms on the OBSERVED bins (early / trough between 0.30 and 0.48 / late; peak >= 0.5 reads
# per 10,000 in both neuronal lineages; astroglial drop small): LUC7L3-208 (MANE; U1 snRNP-associated SR-related factor; peak ~7;
# drop 2.4x CFuPN, 2.1x CPN vs 1.3x astroglia) and SF3A1-201 (MANE; U2 snRNP SF3a, named in the text; drop 1.9x / 2.3x vs 1.2x).
# Revision 3: LUC7L3-208's drop happens BEFORE the branch point (~0.28, shared progenitors), so astroglia drops too. Re-ranked with a
# stricter OBSERVED rule: neuronal drop measured from the aRG bins (<= 0.245) to
# the trough inside the specification window (0.34-0.48), recovery = last two bins / trough, early-to-pre-branch (0.275-0.325) drop
# <= 1.4-1.6, astroglial early / min(0.27-0.48) small. Only 6/457 pass the strict version; SF3A1-201 is the only splicing gene among them.
# Second = PRPF40A-202 (U1 snRNP-associated; drop 1.8x CFuPN / 2.2x CPN inside the window, recovery 1.9x / 1.7x, astroglia 1.18x).
EX2 <- list(list(id = "ENST00000215793.13-SF3A1", name = "SF3A1-201", canonical = TRUE, note = "U2 snRNP core component (SF3a complex)"),
            list(id = "ENST00000410080.8-PRPF40A", name = "PRPF40A-202", canonical = FALSE, note = "U1 snRNP-associated splicing factor"))
LIN3 <- c(CFuPN = 1L, CPN = 2L, Astroglia = 3L)
LIN_COL <- c(CFuPN = "#377EB8", CPN = "#4DAF4A", Astroglia = "#E41A1C", OPC = "#984EA3")
LIN_LAB <- c(CFuPN = "CFuPN lineage", CPN = "CPN lineage", Astroglia = "Astroglial lineage")
EDGES <- seq(0.14, 0.62, by = 0.04); MIN_CELLS <- 20
TARGET_CELLS_PER_BIN <- 35; MIN_BINS <- 3; MAX_BINS <- 9; MIN_CELLS_PER_BIN <- 8; TREE_JITTER_X <- 0.055
DOT_RANGE <- c(0.3, 2.6) * S
EXPR_PALETTE <- c("#FFF7EC", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000")       # = Fig S8B
set.seed(42)

hm <- readRDS(file.path(OUT, "cache/figS_G04_heatmap_cache.rds")); X <- hm$counts; cells <- hm$cells
ids <- vapply(EX2, `[[`, "", "id"); stopifnot(all(ids %in% rownames(X)), identical(colnames(X), cells$cell))
pd <- readRDS(file.path(OUT, "panelD_cache.rds"))
tc <- as.data.table(pd$cell_meta); edges <- as.data.table(pd$tree_edges)
stopifnot(nrow(tc) == 7645, setequal(tc$cell, cells$cell))
tips <- as.data.table(pd$tip_labels_abbrev_df)[, label := c(CFu = "CFuPN", CPN = "CPN", Ast = "Astroglia", GIP = "OPC")[label]]
ct <- as.data.table(readRDS(file.path(OUT, "panelC_cache.rds")))[, .(cell = cell_id, celltype)]
cells <- ct[cells, on = "cell"]

# stage medians + lineage-specification band (as build_figS_G04_examples.R)
asg <- rbindlist(lapply(c(CFuPN = 1L, CPN = 2L), function(l) cells[get(paste0("l", l)) == 1, .(celltype, t = get(paste0("t", l)))]))
STAGES <- list(aRG = c("aRG", "aRG (cycling)"), IPs = "IPs", `Newborn PNs` = c("Newborn CFuPNs", "Newborn CPNs", "Newborn DL PNs"),
               PNs = c("CFuPNs", "CPNs", "DL PNs"))
stg <- rbindlist(lapply(names(STAGES), function(k) asg[celltype %in% STAGES[[k]], .(stage = k, t = median(t))]))
ed <- as.data.table(readRDS(file.path(OUT, "cache/panelAB_reference_tree.rds"))$edges)
SPEC <- c(max(ed[segment.2 == "5", c(y1, y2)]), stg[stage == "Newborn PNs"]$t)

# ── tree bins (Fig. S8B binning) ──
nb <- tc[, .(n_bins = pmax(MIN_BINS, pmin(MAX_BINS, round(.N / TARGET_CELLS_PER_BIN)))), by = segment]
tc <- merge(tc, nb, by = "segment")
tc[, pt_bin := dplyr::ntile(pseudotime, n_bins[1]), by = segment]
ci <- match(tc$cell, cells$cell)
tree_bins <- rbindlist(lapply(EX2, function(e) {
  d <- copy(tc)[, `:=`(cnt = as.numeric(X[e$id, ci]), e = as.numeric(X[e$id, ci]) / exp(cells$offset[ci]) * 1e4)]
  b <- d[, .(n_cells = .N, tree_x = median(tree_x), tree_y = median(tree_y), pct = 100 * mean(cnt > 0), mean_expr = mean(e)),
         by = .(segment, pt_bin)][n_cells >= MIN_CELLS_PER_BIN]
  b[, `:=`(name = e$name, scaled = mean_expr / max(mean_expr), x_j = tree_x + runif(.N, -TREE_JITTER_X, TREE_JITTER_X))]
}))

# ── pseudobulk along pseudotime (as FigS_G04_heatmap) ──
mids <- head(EDGES, -1) + diff(EDGES) / 2
pbk <- rbindlist(lapply(EX2, function(e) rbindlist(lapply(names(LIN3), function(k) {
  l <- LIN3[[k]]; w <- which(cells[[paste0("l", l)]] == 1); b <- findInterval(cells[[paste0("t", l)]][w], EDGES, rightmost.closed = TRUE)
  rbindlist(lapply(sort(unique(b)), function(j) { ww <- w[b == j]
    data.table(name = e$name, lineage = k, t = mids[j], n_cells = length(ww), rp10k = 1e4 * sum(X[e$id, ww]) / sum(exp(cells$offset[ww]))) }))
}))))[n_cells >= MIN_CELLS]
pbk[, lineage := factor(lineage, names(LIN3))]
# smoothed average (2026-12-16): sliding-window pseudobulk, all of the
# lineage's assigned cells within +/- WIN_HALF of each centre (centres every 0.01 across the lineage's pseudotime range), same
# normalisation (summed reads / summed exp(offset) x 1e4); windows with < MIN_WIN_CELLS cells dropped. The 0.04 bins stay as faint dots.
WIN_HALF <- 0.05; MIN_WIN_CELLS <- 30
sm <- rbindlist(lapply(EX2, function(e) rbindlist(lapply(names(LIN3), function(k) {
  l <- LIN3[[k]]; w <- which(cells[[paste0("l", l)]] == 1); tt <- cells[[paste0("t", l)]][w]
  cen <- seq(ceiling(min(tt) * 100) / 100, floor(max(tt) * 100) / 100, by = 0.01)
  rbindlist(lapply(cen, function(c0) { ww <- w[abs(tt - c0) <= WIN_HALF]
    data.table(name = e$name, lineage = k, t = c0, n_cells = length(ww), rp10k = 1e4 * sum(X[e$id, ww]) / sum(exp(cells$offset[ww]))) }))
}))))[n_cells >= MIN_WIN_CELLS]
sm[, lineage := factor(lineage, names(LIN3))]
# relative scale (2026-12-16): every value divided by the
# isoform's PROGENITOR level = pooled pseudobulk of all cells of the three lineages with pseudotime <= BASE_T (the aRG stage; the same
# progenitors feed all lineages), so A and B share one log axis (1 = progenitor level); the level itself is printed in the panel.
BASE_T <- 0.245; YLIM <- c(0.4, 2.2)
base <- rbindlist(lapply(EX2, function(e) {
  w <- which(Reduce(`|`, lapply(LIN3, function(l) cells[[paste0("l", l)]] == 1 & cells[[paste0("t", l)]] <= BASE_T)))
  data.table(name = e$name, base = 1e4 * sum(X[e$id, w]) / sum(exp(cells$offset[w])), n_base = length(w))
}))
print(base)
sm <- base[sm, on = "name"][, rel := rp10k / base]; pbk <- base[pbk, on = "name"][, rel := rp10k / base]
stopifnot(all(sm$rel >= YLIM[1] & sm$rel <= YLIM[2]))

th <- theme_classic(base_size = BASE, base_family = FONT) +
  theme(plot.title = element_text(size = BASE, colour = INK, margin = margin(b = 0.3 * S)),
        plot.subtitle = element_text(size = BASE - 1.5 * S, colour = MUTED, margin = margin(b = 1 * S)),
        axis.text = element_text(size = BASE - 1.5 * S, colour = INK), axis.title = element_text(size = BASE - 1 * S, colour = INK),
        axis.line = element_line(linewidth = 0.25 * S), axis.ticks = element_line(linewidth = 0.25 * S),
        legend.text = element_text(size = BASE - 1.5 * S), legend.title = element_text(size = BASE - 1 * S),
        plot.margin = margin(1.5 * S, 3 * S, 1.5 * S, 1.5 * S))
tree_panel <- function(e) {
  b <- tree_bins[name == e$name][order(scaled)]
  ggplot() +
    geom_segment(data = edges, aes(x = x1, y = y1, xend = x2, yend = y2), colour = "#C4C4C4", linewidth = 0.3 * S, lineend = "round") +
    geom_point(data = b, aes(x_j, tree_y, size = pct, fill = scaled), shape = 21, colour = "grey30", stroke = 0.08 * S) +
    geom_text(data = tips, aes(tree_x, tree_y + 0.012, label = label, colour = label), vjust = 0, fontface = "bold", size = TXT(5), family = FONT) +
    scale_colour_manual(values = LIN_COL, guide = "none") +
    scale_fill_gradientn(colours = EXPR_PALETTE, limits = c(0, 1), breaks = c(0, 1), labels = c("low", "high"), name = "Mean expression\non the tree",
                         guide = guide_colourbar(order = 1, title.position = "top", barwidth = unit(12 * S, "mm"), barheight = unit(2.4 * S, "mm"))) +
    scale_size_continuous(range = DOT_RANGE, limits = c(0, 100), breaks = c(10, 30, 50), labels = function(x) paste0(x, "%"),
                          name = "Cells detecting\nthe isoform", guide = guide_legend(order = 2, title.position = "top", nrow = 1)) +
    coord_cartesian(xlim = pd$x_rng + c(-0.45, 0.45), ylim = c(pd$y_rng[1] - 0.01, pd$y_rng[2] + 0.07), expand = FALSE, clip = "off") +
    labs(title = bquote(bolditalic(.(e$name)) ~ bold(.(if (e$canonical) "(canonical)" else ""))), subtitle = e$note) +
    th + theme(axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
}
line_panel <- function(e, top) {
  d <- pbk[name == e$name]; ds <- sm[name == e$name]; ymax <- YLIM[2]; b0 <- base[name == e$name]$base
  ggplot(ds, aes(t, rel, colour = lineage)) +
    annotate("rect", xmin = SPEC[1], xmax = SPEC[2], ymin = YLIM[1], ymax = ymax, fill = "grey90") +
    geom_hline(yintercept = 1, colour = "grey30", linewidth = 0.25 * S) +
    geom_vline(xintercept = stg$t, colour = "grey55", linetype = "22", linewidth = 0.22 * S) +
    {if (top) annotate("text", x = stg$t, y = ymax, label = stg$stage, vjust = 1, hjust = c(0.5, 0.5, 1.05, -0.05), size = TXT(5.5),
                       colour = "grey30", family = FONT)} +
    {if (top) annotate("text", x = mean(SPEC), y = YLIM[1] * 1.04, label = "lineage specification", vjust = 0, size = TXT(5.5),
                       colour = "grey40", family = FONT, lineheight = 0.9)} +
    geom_point(data = d[rel >= YLIM[1] & rel <= YLIM[2]], size = 0.7 * S, alpha = 0.35, stroke = 0) +
    geom_line(linewidth = 0.6 * S) +
    scale_colour_manual(values = LIN_COL[names(LIN3)], labels = LIN_LAB, name = NULL,
                        guide = guide_legend(order = 3, nrow = 1, override.aes = list(linewidth = 0.5 * S))) +
    scale_y_log10(breaks = c(0.5, 0.75, 1, 1.5, 2), labels = function(x) paste0(format(x, drop0trailing = TRUE), "\u00d7"), expand = c(0, 0)) +
    coord_cartesian(ylim = YLIM) +
    scale_x_continuous(limits = range(c(ds$t, EDGES[EDGES >= min(d$t) - 0.02 & EDGES <= max(d$t) + 0.02])), breaks = seq(0.2, 0.6, 0.1),
                       expand = expansion(mult = 0.01)) +
    labs(title = " ", subtitle = sprintf("Expression relative to progenitors (1\u00d7 = %.2g reads per 10,000)", b0), x = "Pseudotime", y = "Fold change vs\nprogenitors (log scale)") + th
}
rows <- lapply(seq_along(EX2), function(i) list(tree_panel(EX2[[i]]), line_panel(EX2[[i]], top = i == 1)))
fig <- wrap_plots(unlist(rows, recursive = FALSE), ncol = 2, widths = c(0.85, 1.25)) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = list(c("A", "", "B", ""))) &
  theme(legend.position = "bottom", legend.box = "horizontal", plot.tag = element_text(size = BASE + 2 * S, face = "bold", family = FONT))
out <- file.path(OUT, "FigS_G04_two_examples.pdf")
save_pdf_scaled(fig, out, W, H, S)
fwrite(rbind(sm[, .(isoform = name, view = "pseudotime_smoothed_window_0.1", lineage, segment = NA_character_, pseudotime_mid = t, n_cells,
                    reads_per_10k = signif(rp10k, 4), pct_detecting = NA_real_)],
             pbk[, .(isoform = name, view = "pseudotime", lineage, segment = NA_character_, pseudotime_mid = t, n_cells,
                     reads_per_10k = signif(rp10k, 4), pct_detecting = NA_real_)],
             tree_bins[, .(isoform = name, view = "tree", lineage = NA_character_, segment = as.character(segment), pseudotime_mid = NA_real_,
                           n_cells, reads_per_10k = signif(mean_expr, 4), pct_detecting = round(pct, 1))]),
       file.path(OUT, "FigS_G04_two_examples_values.csv"))
print(sm[, .(min_rel = round(min(rel), 2), max_rel = round(max(rel), 2), peak = signif(max(rp10k), 3), trough = signif(min(rp10k), 3), fold = round(max(rp10k) / min(rp10k), 1)), by = .(name, lineage)])
cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", out, W, H))
