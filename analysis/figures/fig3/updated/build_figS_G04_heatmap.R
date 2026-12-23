#!/usr/bin/env Rscript
# Supplementary figure, heatmap version (2026-12-16). Companion to build_figS_G04_examples.R (curve version, kept).
#   OBSERVED expression (the "tradeSeq output only" rule of Fig 3G-I does not apply here), normalised exactly as tradeSeq:
#   for each lineage, the cells tradeSeq assigned to it (colData(sce)$tradeSeq$dm l1..l4, each cell to one lineage) are split into the SAME
#   equal-width pseudotime bins (EDGES, global URD pseudotime t1..t4, not rescaled per lineage); per bin, expression = summed isoform reads /
#   summed exp(offset) x 1e4 (offset = tradeSeq's per-cell log library size x TMM factor) = reads per 10,000 normalised reads.
#   Bins with < MIN_CELLS cells are left blank.
#   A = the 457 isoforms in BOTH CFuPN-G04 and CPN-G04, each row scaled to its maximum over ALL lineage-bins (so the four lineages are
#       comparable for every isoform); rows ordered by hierarchical clustering (Ward) of the neuronal profiles; under each lineage a strip
#       with the cell-type composition of each bin (Fig 3 palette, fig3_celltype_palette.R). Mean scaled profile drawn above each lineage.
#   B = six key isoforms (as the curve version), same bins and SAME per-isoform scaling/colours as A; magnitude is given as each
#       isoform's peak reads per 10,000 (highest bin in any lineage) next to its name.
#   Note: rows in A were selected as members of the two neuronal G04 modules (i.e. on their neuronal shape), so the neuronal dip is
#   expected by construction; the astroglial / glial-precursor columns were not used for selection and are the fair comparison.
# Input (first run only): full_sce_4lineage_all_isoforms.rds -> cache/figS_G04_heatmap_cache.rds (counts of the plotted isoforms, offsets,
#   assignments, pseudotimes).
# Output (PDF only): FigS_G04_heatmap.pdf, FigS_G04_heatmap_values.csv
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(Matrix) })
ROOT <- "."
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
source(file.path(OUT, "fig3_pdf_helpers.R")); source(file.path(OUT, "fig3_celltype_palette.R"))
TS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms")
RE <- file.path(TS, "association_npoints6_reanalysis")
W <- as.numeric(Sys.getenv("PANEL_W_MM", "180")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "160"))
S <- 4; FONT <- "Arial"; BASE <- 7 * S; INK <- "#1A1A1A"; MUTED <- "#5A5A5A"
TXT <- function(pt) pt * S / .pt
LIN4 <- c(CFuPN = 1L, CPN = 2L, Astroglia = 3L, GlialPrec = 4L)
# 2026-12-16: glial-precursor lineage dropped by default (G04_HM_GLIALPREC=1 keeps it)
if (Sys.getenv("G04_HM_GLIALPREC") != "1") LIN4 <- LIN4[c("CFuPN", "CPN", "Astroglia")]
# G04_HM_AONLY=1: write only the 457-isoform panel (profile + heatmap + cell-type strip), untagged, for the combined figure
#   (assemble_figS_G04.R) -> FigS_G04_heatmap_Aonly.pdf
AONLY <- Sys.getenv("G04_HM_AONLY") == "1"
LIN_LAB <- c(CFuPN = "CFuPN lineage", CPN = "CPN lineage", Astroglia = "Astroglial lineage", GlialPrec = "OPC lineage")
LIN_COL <- c(CFuPN = "#377EB8", CPN = "#4DAF4A", Astroglia = "#E41A1C", GlialPrec = "#984EA3")
EDGES <- seq(0.14, 0.62, by = 0.04); MIN_CELLS <- 20
KEY <- c("ENST00000308025.8-DDX23", "ENST00000377390.8-SF1", "ENST00000261531.12-SNW1", "ENST00000593829.6-LSM4",
         "ENST00000336053.10-HNRNPC", "ENST00000397938.7-EWSR1")
KEY_LAB <- c("DDX23-201", "SF1-204", "SNW1-201", "LSM4-203", "HNRNPC-201", "EWSR1-206")   # GENCODE v47 names (checked in the curve script)
SCALED_PAL <- c("#FFF7EC", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000")       # = Fig S8B
ABS_PAL <- c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B")

mem <- fread(file.path(RE, "herring_style_lineage_specific_isoform_trends/tables/02_lineage_module_membership.csv"),
             select = c("transcript_id", "module"))
shared <- intersect(mem[module == "CFuPN-G04"]$transcript_id, mem[module == "CPN-G04"]$transcript_id)
stopifnot(length(shared) == 457, all(KEY %in% shared))

CACHE <- file.path(OUT, "cache/figS_G04_heatmap_cache.rds")
if (!file.exists(CACHE)) {
  suppressPackageStartupMessages(library(SingleCellExperiment))
  sce <- readRDS(file.path(TS, "full_sce_4lineage_all_isoforms.rds"))
  stopifnot(all(shared %in% rownames(sce)))
  dm <- as.data.table(as.data.frame(colData(sce)$tradeSeq$dm))
  oc <- grep("offset", names(dm), value = TRUE); stopifnot(length(oc) == 1)
  cells <- data.table(cell = colnames(sce), offset = dm[[oc]])
  for (k in names(LIN4)) cells[, (paste0("l", LIN4[[k]])) := dm[[paste0("l", LIN4[[k]])]]][, (paste0("t", LIN4[[k]])) := dm[[paste0("t", LIN4[[k]])]]]
  saveRDS(list(counts = as(counts(sce)[shared, ], "CsparseMatrix"), cells = cells), CACHE); rm(sce); invisible(gc())
}
cc <- readRDS(CACHE); X <- cc$counts; cells <- cc$cells
stopifnot(identical(colnames(X), cells$cell), all(rowSums(cells[, paste0("l", 1:4), with = FALSE]) == 1))
ct <- as.data.table(readRDS(file.path(OUT, "panelC_cache.rds")))[, .(cell = cell_id, celltype)]
cells <- ct[cells, on = "cell"]

# ── pseudobulk per lineage x bin ──
mids <- head(EDGES, -1) + diff(EDGES) / 2
pb <- rbindlist(lapply(names(LIN4), function(k) {
  l <- LIN4[[k]]; w <- which(cells[[paste0("l", l)]] == 1); b <- findInterval(cells[[paste0("t", l)]][w], EDGES, rightmost.closed = TRUE)
  stopifnot(all(b >= 1 & b < length(EDGES)))
  rbindlist(lapply(sort(unique(b)), function(j) { ww <- w[b == j]; lib <- sum(exp(cells$offset[ww]))
    data.table(lineage = k, bin = j, t = mids[j], n_cells = length(ww), isoform = rownames(X), rp10k = 1e4 * rowSums(X[, ww, drop = FALSE]) / lib) }))
}))
pb <- pb[n_cells >= MIN_CELLS]
pb[, lineage := factor(lineage, names(LIN4))]
pb[, scaled := rp10k / max(rp10k), by = isoform]
cat("bins kept per lineage:\n"); print(unique(pb[, .(lineage, bin, t, n_cells)])[, .(bins = .N, cells = sum(n_cells), from = min(t), to = max(t)), by = lineage])

# composition of each kept bin
comp <- rbindlist(lapply(names(LIN4), function(k) { l <- LIN4[[k]]; d <- cells[get(paste0("l", l)) == 1]
  d[, bin := findInterval(get(paste0("t", l)), EDGES, rightmost.closed = TRUE)][, .N, by = .(bin, celltype)][, `:=`(lineage = k, f = N / sum(N)), by = bin] }))
comp <- comp[unique(pb[, .(lineage = as.character(lineage), bin)]), on = .(lineage, bin), nomatch = 0]
comp[, `:=`(t = mids[bin], lineage = factor(lineage, names(LIN4)), celltype = fifelse(is.na(celltype) | !celltype %in% names(FIG3_CT_COL), "Other", celltype))]
comp[, celltype := factor(celltype, c(names(FIG3_CT_COL), "Other"))]
setorder(comp, lineage, bin, celltype); comp[, `:=`(y1 = cumsum(f), y0 = cumsum(f) - f), by = .(lineage, bin)]

# row order: Ward clustering of the neuronal scaled profiles (bins kept in both neuronal lineages)
nm <- dcast(pb[lineage %in% c("CFuPN", "CPN")], isoform ~ lineage + bin, value.var = "scaled")
mm <- as.matrix(nm[, -1]); rownames(mm) <- nm$isoform; mm[is.na(mm)] <- 0
ord <- rownames(mm)[hclust(dist(mm), method = "ward.D2")$order]
pb[, row := match(isoform, ord)]

# ── plotting ──
th <- theme_minimal(base_size = BASE, base_family = FONT) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = BASE - 1.5 * S, colour = INK), strip.text = element_text(size = BASE - 0.5 * S, face = "bold"),
        axis.title = element_text(size = BASE - 1 * S, colour = INK), panel.spacing.x = unit(2 * S, "mm"),
        legend.text = element_text(size = BASE - 1.5 * S), legend.title = element_text(size = BASE - 1 * S),
        plot.margin = margin(1 * S, 2 * S, 1 * S, 1 * S))
XB <- c(0.2, 0.3, 0.4, 0.5)
FREE <- facet_grid(. ~ lineage, scales = "free_x", space = "free_x")             # facet width = the lineage's kept bins (same bin width)
span <- pb[, .(t = c(min(t) - 0.02, max(t) + 0.02)), by = lineage]               # every row of the figure spans exactly the bins
prof <- pb[, .(m = mean(scaled)), by = .(lineage, t)]
p_prof <- ggplot(prof, aes(t, m, colour = lineage)) + geom_blank(data = span, aes(t, 0), inherit.aes = FALSE) +
  geom_line(linewidth = 0.5 * S) + geom_point(size = 0.5 * S) +
  facet_grid(. ~ lineage, scales = "free_x", space = "free_x", labeller = as_labeller(c(CFuPN = "CFuPN", CPN = "CPN", Astroglia = "Astroglia", GlialPrec = "OPC"))) +
  scale_colour_manual(values = LIN_COL, guide = "none") +
  scale_x_continuous(breaks = XB, expand = c(0, 0)) + scale_y_continuous(limits = c(0, 0.85), breaks = c(0, 0.4, 0.8)) +
  labs(x = NULL, y = "Mean\n(scaled)") + th + theme(axis.text.x = element_blank(), axis.line.y = element_line(linewidth = 0.2 * S))
scale_scaled <- function() scale_fill_gradientn(colours = SCALED_PAL, limits = c(0, 1), breaks = c(0, 0.5, 1),
                                                name = "Expression\n(scaled to the\nisoform's maximum)",
                                                guide = guide_colourbar(barheight = unit(14 * S, "mm"), barwidth = unit(3 * S, "mm")))
p_heat <- ggplot(pb, aes(t, row, fill = scaled)) + ggrastr::rasterise(geom_tile(width = diff(EDGES)[1], height = 1), dpi = 600) +
  FREE + scale_scaled() +
  scale_x_continuous(breaks = XB, expand = c(0, 0)) + scale_y_reverse(expand = c(0, 0)) +
  labs(x = NULL, y = sprintf("%d isoforms in both\nCFuPN-G04 and CPN-G04", length(shared))) +
  th + theme(axis.text = element_blank(), strip.text = element_blank(), panel.background = element_rect(fill = "grey95", colour = NA))
p_comp <- ggplot(comp, aes(xmin = t - 0.02, xmax = t + 0.02, ymin = y0, ymax = y1, fill = celltype)) + geom_rect() + FREE + scale_fill_manual(values = c(FIG3_CT_COL, Other = "#D0D0D0"), labels = function(x) fig3_ct_lab(x), name = "Cell type",
                                              guide = guide_legend(ncol = 2, keyheight = unit(2.4 * S, "mm"), keywidth = unit(2.4 * S, "mm"))) +
  scale_x_continuous(breaks = XB, expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
  labs(x = "Pseudotime", y = "Cells") + th + theme(axis.text.y = element_blank(), strip.text = element_blank())
kb <- pb[isoform %in% KEY][, lab := factor(KEY_LAB[match(isoform, KEY)], rev(KEY_LAB))]
peak <- kb[, .(peak = max(rp10k)), by = lab]
ylabs <- setNames(lapply(levels(kb$lab), function(l) bquote(italic(.(l)) ~ ~ "(" * .(trimws(formatC(peak[lab == l]$peak, digits = 2, format = "fg"))) * ")")),
                  levels(kb$lab))
p_key <- ggplot(kb, aes(t, lab, fill = scaled)) + geom_tile(width = diff(EDGES)[1], height = 0.92) +
  FREE + scale_scaled() + scale_y_discrete(labels = ylabs) +
  scale_x_continuous(breaks = XB, expand = c(0, 0)) +
  labs(x = "Pseudotime", y = NULL) +                     # brackets = peak reads per 10,000 (figure legend)
  th + theme(axis.text.y = element_text(size = BASE - 1 * S, colour = INK), strip.text = element_blank(),
                                               panel.background = element_rect(fill = "grey95", colour = NA))
pA <- p_prof / p_heat / p_comp + plot_layout(heights = c(0.55, 3.2, 0.45))
fig <- (pA / p_key) + plot_layout(heights = c(0.55, 3.2, 0.45, 1.1), guides = "collect") +
  plot_annotation(tag_levels = list(c("A", "", "", "B"))) &
  theme(legend.position = "right", plot.tag = element_text(size = BASE + 2 * S, face = "bold", family = FONT))
if (AONLY) fig <- pA + plot_layout(guides = "collect") & theme(legend.position = "right")
out <- file.path(OUT, if (AONLY) "FigS_G04_heatmap_Aonly.pdf" else "FigS_G04_heatmap.pdf")
save_pdf_scaled(fig, out, W, H, S)
fwrite(pb[, .(isoform, lineage, bin, pseudotime_mid = t, n_cells, reads_per_10k = signif(rp10k, 4), scaled = round(scaled, 4))],
       file.path(OUT, "FigS_G04_heatmap_values.csv"))
print(dcast(kb, lab ~ lineage, value.var = "rp10k", fun.aggregate = function(x) round(max(x) / min(x), 1)))
cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", out, W, H))
