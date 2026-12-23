#!/usr/bin/env Rscript
# Supplementary figure (2026-11-25). Companion to Fig 3B (build_panelAB_trees.R), same tree and cells.
# Revisions the same day: colours = the Figure 3 cell-type palette (rev 1 used the Fig 1 hue palette); per-cell-type trees without
# background cells; the by-age panel (Fig 3B layout coloured by cell type) dropped.
#   One small URD tree per annotated cell type (all ages pooled), in the Fig 3C order (rows = progenitors, CFuPN lineage, CPN +
#   glial lineage): the 7,645 confidently mapped organoid cells of that type only, on the Uzquiano et al. 2022 tree edges, no
#   reference or other cells. Tips named in the Fig 3A colours on every tree. n = cells of that type.
# Colours = Fig 3C (build_panelC_sankey_structured.R) / Fig 3D (build_panelD_module_programs.R) / Fig S9, shaded by fate group.
# Inputs: cache/panelAB_reference_tree.rds (tree edges, written by build_panelAB_trees.R), panelD_cache.rds (query tree
# coordinates, segment), panelC_cache.rds (annotated cell type of the same 7,645 cells). No Seurat object is loaded.
# Drawn S x larger and scaled back (fig3_pdf_helpers.R); points rasterised (ggrastr, transparent-pixel fix on), the rest vector.
# Output (PDF only): FigS_tree_celltypes.pdf; FigS_tree_celltypes_values.csv = per cell type: cells by age, and cells by tree side
# (neuronal = CFuPN, CPN, neuronal trunk segments; glial = Astroglia, GlialPrec, glial trunk; root).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrastr); library(patchwork) })
ROOT <- "."
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
source(file.path(OUT, "fig3_pdf_helpers.R"))
ggrastr_white_transparent()   # dots render at their true colour (see fig3_pdf_helpers.R); light greys otherwise print darker
W <- as.numeric(Sys.getenv("PANEL_W_MM", "180")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "95"))
# 2026-12-16: trees the size of S8B's (= a 30 mm column, as when this panel was 150 mm wide) but the panel the full 180 mm width
# of S8B; the extra width goes into the gaps between trees
# FIGS_TREE_NCOL=6 (2026-12-16): 6 columns = S8B's columns, rows 6/6/3
#   -> FigS_tree_celltypes_6col.pdf (the 5-column version is unchanged)
NCOL <- as.integer(Sys.getenv("FIGS_TREE_NCOL", "5")); stopifnot(NCOL %in% 5:6)
TREE_COL_MM <- 30; PAD_PT <- max(0, (W / NCOL - TREE_COL_MM) / 2) * 72.27 / 25.4
S <- 4; FONT <- "Arial"; BASE <- 7 * S; INK <- "#1A1A1A"; MUTED <- "#5A5A5A"
TXT <- function(pt) pt * S / .pt
RASTER_DPI <- 600
set.seed(42)

# v2 (2026-12-16): rows follow the revised broad groups (Fig. S2B):
#   row 1 progenitors (+ preplate/subplate), row 2 = exactly the deep-layer PN group (incl. *PN, now "Projection neurons"),
#   row 3 upper-layer PNs, astroglia, OPC. Dots = ONE colour per lineage family = the colour of the tree tip it belongs to (progenitors
#   dark grey), so pale shades no longer disappear; tip names on the top row only; tree drawn in grey. v1: build_figS_tree_celltypes_v1_2026-11-25.R
CT_GROUPS <- list(Progenitors = c("aRG (cycling)", "aRG", "oRG", "IPs"),
                  CFuPN = c("Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs", "Progenitors neurons", "Newborn CFuPNs", "CFuPNs"),
                  CPN = c("Newborn CPNs", "CPNs"), Astroglia = c("oRG/Astroglia", "Astroglia"), OPC = "Oligo progenitors")
CT_ORDER <- unlist(CT_GROUPS, use.names = FALSE)
# 2026-12-16: each cell type = its Fig. 3C Sankey colour
source(file.path(OUT, "fig3_celltype_palette.R"))
stopifnot(setequal(CT_ORDER, names(FIG3_CT_COL)))
CT_COL <- FIG3_CT_COL[CT_ORDER]
# FIGS_TREE_MONO=1: every cell type in one dark grey (comparison version for Fig. S8A, 2026-12-16) -> FigS_tree_celltypes_mono.pdf
MONO <- Sys.getenv("FIGS_TREE_MONO", "0") == "1"
if (MONO) CT_COL[] <- "#3A3A3A"
OUT_PDF <- file.path(OUT, if (MONO) "FigS_tree_celltypes_mono.pdf" else if (NCOL == 6) "FigS_tree_celltypes_6col.pdf" else "FigS_tree_celltypes.pdf")
# display names as Fig. S2A (build_figS3_by_timepoint.R): *PN = "Projection neurons"
ct_lab <- c("Preplate/Subplate Neurons" = "Preplate/subplate neurons", "Progenitors neurons" = "Projection neurons")
lab_of <- function(x) ifelse(x %in% names(ct_lab), ct_lab[x], x)
TIPS <- data.table(x = 1:4, label = c("CFuPN", "CPN", "Astroglia", "OPC"), col = c("#377EB8", "#4DAF4A", "#E41A1C", "#984EA3"))
AGES <- c(one_month = "1 month", three_month = "3 months", six_month = "6 months")
SIDE <- c("1" = "glial", "4" = "glial", "6" = "glial", "2" = "neuronal", "3" = "neuronal", "5" = "neuronal", "7" = "root")

# ── data ──
REF_CACHE <- file.path(OUT, "cache/panelAB_reference_tree.rds")
if (!file.exists(REF_CACHE)) stop("Run build_panelAB_trees.R first: it writes ", REF_CACHE)
ed <- readRDS(REF_CACHE)$edges
q <- as.data.table(readRDS(file.path(OUT, "panelD_cache.rds"))$cell_meta)
ct <- as.data.table(readRDS(file.path(OUT, "panelC_cache.rds")))[, .(cell = cell_id, celltype, segment_c = segment)]
q <- ct[q, on = "cell"]
stopifnot(nrow(q) == 7645, !anyNA(q$celltype), all(q$segment_c == q$segment), setequal(q$celltype, CT_ORDER), all(q$segment %in% names(SIDE)))
q[, `:=`(age = factor(AGES[sub("_org_.*", "", cell)], AGES), side = factor(SIDE[segment], c("neuronal", "glial", "root")),
         celltype = factor(celltype, CT_ORDER))]
stopifnot(!anyNA(q$age))
by_age <- dcast(q[, .N, by = .(celltype, age)], celltype ~ age, value.var = "N", fill = 0, drop = FALSE)
by_side <- dcast(q[, .N, by = .(celltype, side)], celltype ~ side, value.var = "N", fill = 0, drop = FALSE)
setnames(by_side, c("neuronal", "glial", "root"), c("side_neuronal", "side_glial", "side_root"))
tab <- by_age[by_side, on = "celltype"][, total := side_neuronal + side_glial + side_root][, pct_glial_side := round(100 * side_glial / total, 1)]
fwrite(tab, file.path(OUT, "FigS_tree_celltypes_values.csv"))
print(tab)

Y0 <- min(ed$y1, ed$y2, na.rm = TRUE); Y1 <- max(ed$y1, ed$y2, na.rm = TRUE)
XL <- c(0.55, 4.35); YL <- c(Y0 - 0.03, Y1 + 0.075)
per_ct <- function(k, tips = FALSE) {
  me <- q[celltype == k]
  ggplot() +
    geom_segment(data = ed, aes(x = x1, y = y1, xend = x2, yend = y2), colour = "#BDBDBD", linewidth = 0.16 * S, lineend = "round") +
    rasterise(geom_point(data = me[sample(.N)], aes(tree_x, tree_y), colour = CT_COL[[k]], size = 0.5 * S, stroke = 0, alpha = 0.85),
              dpi = RASTER_DPI) +
    (if (tips) annotate("text", x = TIPS$x, y = Y1 + 0.04, label = TIPS$label, colour = TIPS$col, size = TXT(3.9), fontface = "bold",
                        family = FONT)) +
    coord_cartesian(xlim = XL, ylim = YL, expand = FALSE, clip = "off") +
    labs(title = lab_of(k), subtitle = sprintf("n = %s", format(nrow(me), big.mark = ","))) +
    theme_void(base_family = FONT) +
    theme(plot.title = element_text(size = BASE - 1 * S, face = "bold", colour = INK, hjust = 0.5, margin = margin(b = 0.2 * S)),
          plot.subtitle = element_text(size = BASE - 2 * S, colour = MUTED, face = "italic", hjust = 0.5, margin = margin(b = 0.4 * S)),
          plot.margin = margin(0.8 * S, (1 + PAD_PT) * S, 0.8 * S, (1 + PAD_PT) * S), plot.background = element_rect(fill = "white", colour = NA))
}
LAYOUT <- list(c("aRG (cycling)", "aRG", "oRG", "IPs", "Preplate/Subplate Neurons"),
               c("Newborn DL PNs", "DL PNs", "Progenitors neurons", "Newborn CFuPNs", "CFuPNs"),
               c("Newborn CPNs", "CPNs", "oRG/Astroglia", "Astroglia", "Oligo progenitors"))
if (NCOL == 6) LAYOUT <- list(c("aRG (cycling)", "aRG", "oRG", "IPs", "Preplate/Subplate Neurons", "Newborn DL PNs"),
                              c("DL PNs", "Progenitors neurons", "Newborn CFuPNs", "CFuPNs", "Newborn CPNs", "CPNs"),
                              c("oRG/Astroglia", "Astroglia", "Oligo progenitors"))
stopifnot(setequal(unlist(LAYOUT), CT_ORDER), anyDuplicated(unlist(LAYOUT)) == 0)
fig <- wrap_plots(unlist(lapply(seq_along(LAYOUT), function(r) c(lapply(LAYOUT[[r]], per_ct, tips = r == 1),
                                                                 rep(list(plot_spacer()), NCOL - length(LAYOUT[[r]])))),
                         recursive = FALSE), ncol = NCOL)
save_pdf_scaled(fig, OUT_PDF, W, H, S)
cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", OUT_PDF, W, H))
