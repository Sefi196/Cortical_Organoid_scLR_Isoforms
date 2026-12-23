#!/usr/bin/env Rscript
# Fig 3 panels A and B, rebuilt reproducibly (2026-10-21). The originals (output/uzquiano_label_transfer_new/fig3_panelA_uzquiano_ref_tree.pdf,
# fig3_panelB_segment_timepoint_preview.pdf) came from fig3_draft.r, which needs objects from an old interactive session. This version
# draws no branch points and writes "1 month" etc. instead of "1m".
#   A  Reference trajectory: the 39,248 Uzquiano et al. 2022 reference cells on the URD tree (@tree$cell.layout), coloured by URD
#      segment (@tree$cells.in.segment), tree edges (@tree$tree.layout), lineage tips labelled, pseudotime axis early -> late.
#   B  Query cells by organoid age: the 7,645 confidently mapped organoid cells (panelD_cache.rds: tree_x, tree_y, segment) over the
#      reference cells in light grey, one facet per age (1 month, 3 months, 6 months; age from the cell-name prefix).
#   Segment colours as panel C / atlas_session_setup.R. Points are rasterised (ggrastr); everything else stays vector.
# The URD object (500 MB) is read once and the reference layout cached to cache/panelAB_reference_tree.rds.
# Built at their assembly slots (A_W_MM x AB_H_MM, B_W_MM x AB_H_MM), drawn S x larger and scaled back (fig3_pdf_helpers.R).
# Output (PDF only): fig3_panelA_reference_tree.pdf, fig3_panelB_query_by_age.pdf
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrastr) })
ROOT <- "."
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
source(file.path(OUT, "fig3_pdf_helpers.R"))
A_W <- as.numeric(Sys.getenv("A_W_MM", "47")); B_W <- as.numeric(Sys.getenv("B_W_MM", "131")); H <- as.numeric(Sys.getenv("AB_H_MM", "48"))
S <- 4; FONT <- "Arial"; BASE <- 6 * S; INK <- "#1A1A1A"; MUTED <- "#5A5A5A"
TXT <- function(pt) pt * S / .pt
SEG_COL <- c("1" = "#E41A1C", "2" = "#377EB8", "3" = "#4DAF4A", "4" = "#984EA3", "5" = "#999999", "6" = "#666666", "7" = "#333333")
TIPS <- data.table(x = 1:4, label = c("CFuPN", "CPN", "Astroglia", "OPC"), col = c("#377EB8", "#4DAF4A", "#E41A1C", "#984EA3"))
AGES <- c(one_month = "1 month", three_month = "3 months", six_month = "6 months")
RASTER_DPI <- 600
BG_COL <- Sys.getenv("FIG3B_BG_COL", "#EEEEEE"); BG_SIZE <- as.numeric(Sys.getenv("FIG3B_BG_SIZE", "0.06"))   # panel B reference cells
set.seed(20261219)   # fixed draw order of the shuffled points

# ── reference layout (cached) ──
REF_CACHE <- file.path(OUT, "cache/panelAB_reference_tree.rds")
if (!file.exists(REF_CACHE)) {
  suppressPackageStartupMessages(library(URD))
  u <- readRDS(file.path(ROOT, "data/atlas/Atlas_Uzquiano2022_URD_Object_Fig6.rds"))
  seg <- rbindlist(lapply(names(u@tree$cells.in.segment), function(s) data.table(cell = u@tree$cells.in.segment[[s]], segment = s)))
  seg <- seg[!duplicated(cell)]
  cl <- as.data.table(u@tree$cell.layout)[seg, on = "cell", nomatch = 0]
  dir.create(dirname(REF_CACHE), showWarnings = FALSE)
  saveRDS(list(cells = cl[!is.na(x) & !is.na(y)], edges = as.data.table(u@tree$tree.layout)), REF_CACHE); rm(u); invisible(gc())
}
ref <- readRDS(REF_CACHE); rc <- ref$cells; ed <- ref$edges
cache <- readRDS(file.path(OUT, "panelD_cache.rds"))
q <- as.data.table(cache$cell_meta)[, `:=`(segment = as.character(segment), age = factor(AGES[sub("_org_.*", "", cell)], AGES))]
stopifnot(!anyNA(q$age), nrow(q) == 7645)
cat(sprintf("reference cells %d; query cells %s\n", nrow(rc), paste(sprintf("%s %d", levels(q$age), as.integer(table(q$age))), collapse = ", ")))

Y0 <- min(ed$y1, ed$y2, na.rm = TRUE); Y1 <- max(ed$y1, ed$y2, na.rm = TRUE)
TIP_Y <- Y1 + 0.045; AX_X <- 0.45
tree_lines <- function() geom_segment(data = ed, aes(x = x1, y = y1, xend = x2, yend = y2), colour = "#3A3A3A", linewidth = 0.18 * S)
tip_text <- function(sz) geom_text(data = TIPS, aes(x = x, y = TIP_Y, label = label, colour = col), size = TXT(sz), fontface = "bold", family = FONT)   # colour as a column: survives faceting
axis_arrow <- function() list(
  annotate("segment", x = AX_X, xend = AX_X, y = Y0, yend = Y1, colour = INK, linewidth = 0.3 * S,
           arrow = arrow(length = unit(1.3 * S, "mm"), type = "closed")),
  annotate("text", x = AX_X - 0.16, y = (Y0 + Y1) / 2, label = "pseudotime", angle = 90, size = TXT(5), colour = MUTED, family = FONT, fontface = "italic"),
  annotate("text", x = AX_X, y = Y0 - 0.025, label = "early", size = TXT(4.6), colour = MUTED, family = FONT),
  annotate("text", x = AX_X, y = Y1 + 0.075, label = "late", size = TXT(4.6), colour = MUTED, family = FONT))
theme_tree <- function() theme_void(base_family = FONT) +
  theme(plot.title = element_text(size = BASE, face = "bold", colour = INK, hjust = 0.5, margin = margin(b = 0.3 * S)),
        plot.subtitle = element_text(size = BASE - 1.5 * S, colour = MUTED, face = "italic", hjust = 0.5, margin = margin(b = 1.2 * S)),
        strip.text = element_text(size = BASE - 0.5 * S, face = "bold", colour = INK, margin = margin(b = 0.8 * S)),
        plot.margin = margin(S, S, S, S), plot.background = element_rect(fill = "white", colour = NA))
XL <- c(AX_X - 0.3, 4.35); YL <- c(Y0 - 0.05, TIP_Y + 0.05)

# ── A ──
rcs <- rc[sample(.N)][, col := SEG_COL[segment]]
pa <- ggplot() +
  rasterise(geom_point(data = rcs, aes(x, y, colour = col), size = 0.12 * S, stroke = 0, alpha = 0.6), dpi = RASTER_DPI) +
  scale_colour_identity() + tree_lines() + tip_text(5.2) + axis_arrow() +
  coord_cartesian(xlim = XL, ylim = YL, expand = FALSE, clip = "off") +
  labs(title = "Reference trajectory", subtitle = "Uzquiano et al. 2022 (Cell)") + theme_tree()
save_pdf_scaled(pa, file.path(OUT, "fig3_panelA_reference_tree.pdf"), A_W, H, S)

# ── B ──
# 2026-12-19: the reference cells printed far darker
# than #E3E3E3 because of the ggrastr transparent-black halo (memory ggrastr-transparent-black-halo). Fix switched on for B only
# (A is already saved above), background #EEEEEE and 0.08 -> 0.06. Old B: backup_2026-12-19_panelB/.
ggrastr_white_transparent()
qs <- q[sample(.N)][, col := SEG_COL[segment]]
bg <- rc[, .(x, y)]
pb <- ggplot() +
  rasterise(geom_point(data = bg, aes(x, y), colour = BG_COL, size = BG_SIZE * S, stroke = 0), dpi = RASTER_DPI) +   # was #E3E3E3, 0.08 (2026-12-19)
  tree_lines() +
  rasterise(geom_point(data = qs, aes(tree_x, tree_y, colour = col), size = 0.36 * S, stroke = 0, alpha = 0.8), dpi = RASTER_DPI) +   # 0.22 -> 0.3; 0.36 on 2026-12-19 to keep the weight the dark halo used to add
  scale_colour_identity() + tip_text(4.8) +
  facet_wrap(~ age, nrow = 1) +
  coord_cartesian(xlim = c(0.55, 4.35), ylim = YL, expand = FALSE, clip = "off") +
  labs(title = "Query cells by organoid age", subtitle = sprintf("PGP1 cortical organoids (n = %s cells)", format(nrow(q), big.mark = ","))) +
  theme_tree() + theme(panel.spacing.x = unit(2 * S, "mm"))
save_pdf_scaled(pb, file.path(OUT, "fig3_panelB_query_by_age.pdf"), B_W, H, S)
cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", file.path(OUT, "fig3_panelA_reference_tree.pdf"), A_W, H))
cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", file.path(OUT, "fig3_panelB_query_by_age.pdf"), B_W, H))
