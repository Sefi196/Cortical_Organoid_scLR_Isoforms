#!/usr/bin/env Rscript
# =============================================================================
# Fig. S2 (cell types in the merged dataset) and Fig. S3 (curated marker-gene dot plot), rebuilt 2026-11-02 so the panels follow the
# order in which the text cites them. In the Results the text now cites S2 before S3:
#   [SUPERSEDED 2026-12-10: Fig. S2 is now build_figS2_replicate_composition.R -> FigS2_replicate_composition.pdf (JSD | broad groups per
#    organoid | cells per cell type + grouping; no UMAPs). The S2 below is kept as FigS2_celltypes_merged_umaps_2026-12-10.pdf.]
#   Fig. S2 (REVISED 2026-12-09, reviewer response; old PDF kept as FigS2_celltypes_merged_old_groups_2026-11-02.pdf):
#            A  UMAP of the jointly integrated (all-stage) object, by time point and by cell type (top row), UMAP arrows as Fig 2H
#            B  annotated cell types -> REVISED broad groups (code/broad_celltype_groups.R: 9 groups + Other), one curly bracket per group;
#               also the colour key of the cell-type UMAP
#            C  cells per cell type, in the order of B
#            The old composition panel (broad cell types per organoid) was dropped. "Progenitors neurons" is labelled Progenitor neurons.
#   (The pooled Fig. S3 below is superseded by build_figS3_by_timepoint.R; kept only so this script still reproduces it.)
#   Fig. S3  the 56 curated marker genes (Table S2) across the 22 annotated cell types; genes grouped by marker group (Table S2) and each
#            group labelled with the cell type in which its genes are, on average, most highly expressed (computed, not assumed)
# Data: merged no-MT object (output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs; = Fig 1 objects), RNA assay
# (log-normalised data layer), 9,613 cells. Dot plot as Seurat DotPlot: mean of expm1(data) per cell type, log1p, z-scored across cell
# types and clipped at +-2.5; % of cells with > 0 counts. Colours: Fig 1 cell-type palette, Fig 2 broad-cell-type palette.
# Output (PDF only): analysis/figures/figS2_S3/FigS2_celltypes_merged.pdf (180 mm wide), FigS3_marker_dotplot.pdf (180 mm wide),
#                    figS2_S3_cache.rds (~4 min to rebuild), figS3_marker_group_labels.csv
# Run from the project root:  Rscript analysis/figures/figS2_S3/build_figS2_S3.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- getwd(); OUT_DIR_S23 <- file.path(ROOT, "analysis/figures/figS2_S3"); dir.create(OUT_DIR_S23, showWarnings = FALSE)
source(file.path(ROOT, "analysis/figures/fig3/updated/fig3_pdf_helpers.R"))           # save_pdf_scaled (draw S x, Ghostscript back)
save_pdf_scaled <- function(p, out, W, H, S) {                                  # as fig3_pdf_helpers.R, but never auto-rotate (the dot
  big <- tempfile(fileext = ".pdf")                                                 # plot's mostly vertical text made Ghostscript turn the page)
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}
source(file.path(ROOT, "code/broad_celltype_groups.R"))                          # revised broad groups (BROAD_MAP, BROAD_COLS, ...)
CACHE <- file.path(OUT_DIR_S23, "figS2_S3_cache.rds")
MK <- fread(file.path(ROOT, "output/sups/Supplementary_marker_genes_celltype_dotplot.csv"))
S <- 4; FONT <- "Arial"; BASE <- 6.5 * S; LW <- 0.25 * S
TXT <- function(pt) pt * S / .pt

celltype_colours <- c("aRG" = "#00B2F3", "aRG (cycling)" = "#00A6FF", "Subcortical progenitors" = "#7B96FF", "oRG" = "#00BFC4", "IPs" = "#00BADE",
  "Progenitors neurons" = "#00C1A7", "CFuPNs" = "#DB8E00", "DL PNs" = "#C79800", "Preplate/Subplate Neurons" = "#AEA200", "Newborn CFuPNs" = "#8FAA00",
  "Newborn DL PNs" = "#64B200", "CPNs" = "#F8766D", "Newborn CPNs" = "#EC8239", "IN progenitors" = "#B385FF", "Immature IN" = "#D874FD",
  "oRG/Astroglia" = "#00B81B", "Astroglia" = "#00BD5C", "Oligo progenitors" = "#00C085", "Cajal-Retzius" = "#EF67EB", "CH" = "#FF6B94",
  "pre-delaminating Neural Crest" = "#8C8C8C", "Unknown" = "#C8C8C8")
lineage_colours <- c(Progenitors = "#00A6FF", Neural_Progenitors = "#00BFC4", Deep_layer = "#C79800", Upper_layer = "#F8766D",
                     Interneurons = "#B385FF", Astroglia = "#00BD5C", Oligo = "#00C085", Other = "#8C8C8C")
lineage_lab <- c(Progenitors = "Progenitors", Neural_Progenitors = "Neural progenitors", Deep_layer = "Deep-layer neurons",
                 Upper_layer = "Upper-layer neurons", Interneurons = "Interneurons", Astroglia = "Astroglia", Oligo = "Oligodendrocytes", Other = "Other")
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")   # *PN: "Projection neurons"
lab_of <- function(x) ifelse(x %in% names(ct_lab), ct_lab[x], x)

# ---- cache: everything the two figures need from the 9,613-cell object ----
if (!file.exists(CACHE)) {
  suppressPackageStartupMessages({ library(Seurat); library(qs) })
  obj <- qread(file.path(ROOT, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"))
  cat("reductions:", paste(Reductions(obj), collapse = ", "), "\n")
  md <- as.data.table(obj@meta.data, keep.rownames = "cell")
  stopifnot(all(c("celltype", "lineage", "sample") %in% names(md)))
  red <- intersect(c("umap.harm", "umap_harmony", "umap.harmony", "umap"), Reductions(obj))[1]; stopifnot(!is.na(red))
  um <- as.data.table(Embeddings(obj, red)[, 1:2], keep.rownames = "cell"); setnames(um, c("cell", "u1", "u2"))
  DefaultAssay(obj) <- "RNA"; obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
  dat <- LayerData(obj, assay = "RNA", layer = "data")
  if (max(dat) == 0 || identical(dat, LayerData(obj, assay = "RNA", layer = "counts"))) {
    obj <- NormalizeData(obj, verbose = FALSE); dat <- LayerData(obj, assay = "RNA", layer = "data") }
  genes <- intersect(MK$gene, rownames(dat)); stopifnot(length(genes) == nrow(MK))
  X <- dat[genes, md$cell, drop = FALSE]
  ct <- md$celltype
  avg <- sapply(split(seq_along(ct), ct), function(i) Matrix::rowMeans(expm1(X[, i, drop = FALSE])))
  pct <- sapply(split(seq_along(ct), ct), function(i) 100 * Matrix::rowMeans(X[, i, drop = FALSE] > 0))
  saveRDS(list(md = md[, .(cell, sample, celltype, lineage, time_point = if ("time_point" %in% names(md)) time_point else NA_character_)],
               um = um, red = red, avg = avg, pct = pct), CACHE)
  rm(obj, dat, X); invisible(gc())
}
C <- readRDS(CACHE); md <- merge(C$md, C$um, by = "cell")
md[, celltype := factor(celltype, levels = intersect(names(celltype_colours), unique(celltype)))]
stopifnot(!anyNA(md$celltype))
md[, lineage := factor(lineage, levels = names(lineage_colours))]                   # OLD groups (pooled S3 strip only)
md[, broad := factor(broad_group(celltype), levels = c(BROAD_ORDER, "Other"))]     # revised groups (Fig. S2A, C)
broad_lab <- c(BROAD_LAB, Other = "Other")
ROW_ORDER <- c(names(BROAD_MAP), BROAD_EXCLUDED)                                      # cell types in group order (C, D)
md[, age := fifelse(grepl("1", sample), "1 month", fifelse(grepl("3", sample), "3 months", "6 months"))]
md[, org := sub("^org[_-]", "", sample)]
cat(sprintf("cells %d | cell types %d | UMAP %s\n", nrow(md), uniqueN(md$celltype), C$red))
print(md[, .N, by = .(age, sample)][order(sample)])

theme_s <- function() theme_classic(base_family = FONT, base_size = BASE) +
  theme(axis.text = element_text(size = BASE - 0.5 * S, colour = "black"), axis.title = element_text(size = BASE - 0.5 * S),
        axis.line = element_line(linewidth = LW), axis.ticks = element_line(linewidth = LW), plot.title = element_text(size = BASE, face = "bold"),
        legend.text = element_text(size = BASE - 0.8 * S), legend.title = element_text(size = BASE - 0.5 * S),
        plot.tag = element_text(size = 10 * S, face = "bold"), strip.background = element_blank(),
        strip.text = element_text(size = BASE - 0.3 * S, face = "bold"))

# ============================ Fig. S2 =========================================================================================
# B UMAP of the all-stage object: by time point and by cell type
set.seed(1); mdr <- md[sample(.N)]
age_cols <- c("1 month" = "#56B4E9", "3 months" = "#E69F00", "6 months" = "#CC79A7")
umap_theme <- theme_void(base_family = FONT, base_size = BASE) + theme(plot.title = element_text(size = BASE, face = "bold", hjust = 0.5),
  legend.text = element_text(size = BASE - 0.8 * S), legend.key.size = unit(2 * S, "mm"), plot.tag = element_text(size = 10 * S, face = "bold"))
umap_axes <- function(d) {                          # small UMAP 1 / UMAP 2 arrows at the lower left, as the Fig 1 and Fig 2H UMAPs
  xr <- range(d$u1); yr <- range(d$u2)
  ax <- xr[1] - 0.06 * diff(xr); ay <- yr[1] - 0.06 * diff(yr); al <- 0.22 * min(diff(xr), diff(yr))
  list(annotate("segment", x = ax, xend = ax + al, y = ay, yend = ay, linewidth = 0.3 * S, arrow = arrow(length = unit(0.8 * S, "mm"), type = "closed")),
       annotate("segment", x = ax, xend = ax, y = ay, yend = ay + al, linewidth = 0.3 * S, arrow = arrow(length = unit(0.8 * S, "mm"), type = "closed")),
       annotate("text", x = ax + 0.03 * diff(xr), y = ay - 0.03 * diff(yr), label = "UMAP 1", hjust = 0, vjust = 1, size = TXT(5), family = FONT),
       annotate("text", x = ax - 0.03 * diff(xr), y = ay + 0.03 * diff(yr), label = "UMAP 2", angle = 90, hjust = 0, vjust = 0, size = TXT(5), family = FONT),
       coord_fixed(clip = "off"))
}
umap_theme <- umap_theme + theme(plot.margin = margin(1.5 * S, 1.5 * S, 5 * S, 5 * S, "mm"))
pB1 <- ggplot(mdr, aes(u1, u2, colour = age)) + geom_point(size = 0.35 * S, stroke = 0) + scale_colour_manual(values = age_cols, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.2 * S))) + umap_axes(mdr) + labs(title = "Time point") + umap_theme +
  theme(legend.position = "bottom")
pB2 <- ggplot(mdr, aes(u1, u2, colour = celltype)) + geom_point(size = 0.35 * S, stroke = 0) + scale_colour_manual(values = celltype_colours, guide = "none") +
  umap_axes(mdr) + labs(title = "Cell type (colours as in B)") + umap_theme
# C cell types -> broad cell types: cell types (coloured as in B) listed by group, one curly bracket per group (colour as in A)
brace <- function(y_lo, y_hi, x0, w, id, n = 60) {          # vertical curly bracket, opening left, tip pointing right at the middle
  mid <- (y_lo + y_hi) / 2; d <- min(0.35, (mid - y_lo) / 2.2); k <- 8 / d
  y <- seq(y_lo, mid, length.out = n)
  x <- plogis(k * (y - (y_lo + d / 2))) + plogis(k * (y - (mid - d / 2))); x <- (x - x[1]) / (x[n] - x[1])
  h <- data.table(x = x0 + w * x, y = y)
  rbind(h, h[rev(seq_len(n))][, y := 2 * mid - y][-1])[, id := id]
}
GAP <- 0.45
rows <- data.table(celltype = ROW_ORDER[ROW_ORDER %in% as.character(md$celltype)])
rows[, broad := broad_group(celltype)]
rows[, y := -(seq_len(.N) - 1) - GAP * (rleid(broad) - 1)]
grp <- rows[, .(y_lo = min(y) - 0.38, y_hi = max(y) + 0.38, n = .N), by = broad][, y_mid := (y_lo + y_hi) / 2]
grp[, w := pmin(0.20, 0.06 + 0.03 * n)]                    # narrower brackets for short groups, so 1-2 rows still read as "}"
br <- rbindlist(lapply(seq_len(nrow(grp)), function(i) brace(grp$y_lo[i], grp$y_hi[i], 0.30, grp$w[i], grp$broad[i])))
br[, broad := id]
pC <- ggplot() +
  geom_path(data = br, aes(x, y, group = id, colour = broad), linewidth = 0.3 * S, lineend = "round") +
  geom_point(data = rows, aes(0, y, colour = celltype), size = 1.3 * S) +
  geom_text(data = rows, aes(-0.12, y, label = lab_of(celltype)), hjust = 1, size = TXT(5.6), family = FONT) +
  geom_text(data = grp, aes(0.30 + w + 0.10, y_mid, label = broad_lab[broad]), hjust = 0, size = TXT(5.8), family = FONT, fontface = "bold") +
  scale_colour_manual(values = c(celltype_colours, BROAD_COLS), guide = "none") +
  scale_x_continuous(limits = c(-2.35, 2.75), expand = c(0, 0)) + scale_y_continuous(expand = expansion(add = 0.3)) +
  labs(title = "Cell types grouped into broad cell types") + theme_void(base_family = FONT, base_size = BASE) +
  theme(plot.title = element_text(size = BASE, face = "bold", hjust = 0.5), plot.tag = element_text(size = 10 * S, face = "bold"))
# D cells per cell type
nct <- md[, .N, by = celltype][, celltype := factor(as.character(celltype), levels = ROW_ORDER)][order(celltype)]
pD <- ggplot(nct, aes(celltype, N, fill = celltype)) + geom_col(width = 0.75) +
  geom_text(aes(label = format(N, big.mark = ",")), vjust = -0.4, size = TXT(4.8), family = FONT) +
  scale_fill_manual(values = celltype_colours, guide = "none") + scale_x_discrete(labels = function(x) lab_of(x)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)), labels = scales::comma) +
  labs(x = NULL, y = "Cells", title = sprintf("Cells per cell type (n = %s)", format(nrow(md), big.mark = ","))) + theme_s() +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, size = BASE - 1 * S))
# layout:
#   top: A UMAPs by time point and by cell type (side by side) | bottom: B cell types -> broad groups (colour key of the cell-type UMAP),
#   C cells per cell type
s2 <- (pB1 | pB2) / ((pC | pD) + plot_layout(widths = c(1, 1.1))) + plot_layout(heights = c(1, 1.05)) &
  theme(plot.tag = element_text(size = 10 * S, face = "bold"))
s2 <- s2 + plot_annotation(tag_levels = list(c("A", "", "B", "C")))
out2 <- file.path(OUT_DIR_S23, "FigS2_celltypes_merged.pdf"); save_pdf_scaled(s2, out2, W = 180, H = 165, S = S)
cat("Wrote", out2, "\n")

# ============================ Fig. S3 =========================================================================================
avg <- C$avg; pct <- C$pct
sc <- t(scale(t(log1p(avg)))); sc[sc > 2.5] <- 2.5; sc[sc < -2.5] <- -2.5
dd <- merge(melt(as.data.table(sc, keep.rownames = "gene"), id.vars = "gene", variable.name = "celltype", value.name = "z"),
            melt(as.data.table(pct, keep.rownames = "gene"), id.vars = "gene", variable.name = "celltype", value.name = "pct"), by = c("gene", "celltype"))
dd <- merge(dd, MK[, .(gene, plot_order, marker_group)], by = "gene")
# label each marker group by the cell type with the highest mean z over its genes (and the runner-up, if within 0.25)
grp <- dd[, .(z = mean(z)), by = .(marker_group, celltype)][order(marker_group, -z)]
glab <- grp[, .(top = as.character(celltype[1]), second = as.character(celltype[2]), z1 = z[1], z2 = z[2]), by = marker_group]
glab <- merge(glab, unique(MK[, .(marker_group, suggested_annotation)]), by = "marker_group")
fwrite(glab, file.path(OUT_DIR_S23, "figS3_marker_group_labels.csv"))
print(glab)
# group labels = where the group's genes are highest (figS3_marker_group_labels.csv: top / second cell type by mean z), named readably
LABELS <- c("1" = "Radial glia", "2" = "IPs", "3" = "Cycling cells", "4" = "Cajal-Retzius / cortical hem", "5" = "Deep-layer neurons",
            "6" = "Preplate / subplate", "7" = "Subcortical progenitors", "8" = "oRG / astroglia", "9" = "Upper-layer neurons", "10" = "CPNs",
            "11" = "CFuPNs", "12" = "Astroglia", "13" = "Oligodendrocyte progenitors", "14" = "IPs / newborn neurons", "15" = "IN progenitors",
            "16" = "Interneurons")
stopifnot(setequal(names(LABELS), as.character(glab$marker_group)))
CUSTOM <- Sys.getenv("FIGS3_GROUP_LABELS")                                       # optional "1=Radial glia;2=IPs;..." overrides
lab_g <- LABELS
if (nzchar(CUSTOM)) for (kv in strsplit(strsplit(CUSTOM, ";")[[1]], "=")) lab_g[kv[1]] <- kv[2]
row_order <- rev(levels(md$celltype))
dd[, celltype := factor(as.character(celltype), levels = row_order)]
dd[, gene := factor(gene, levels = MK[order(plot_order), gene])]
dd[, grp_f := factor(marker_group, levels = sort(unique(marker_group)), labels = lab_g[as.character(sort(unique(marker_group)))])]
row_lin <- unique(md[, .(celltype = as.character(celltype), lineage)])
dd <- merge(dd, row_lin, by = "celltype"); dd[, celltype := factor(celltype, levels = row_order)]
strip_rows <- unique(dd[, .(celltype, lineage)])[, grp_f := factor(levels(dd$grp_f)[1], levels = levels(dd$grp_f))]
p3 <- ggplot(dd, aes(gene, celltype)) +
  geom_point(aes(size = pct, fill = z), shape = 21, colour = "grey35", stroke = 0.08 * S) +
  geom_tile(data = strip_rows, aes(x = -0.3, y = celltype, fill = NULL), fill = lineage_colours[as.character(strip_rows$lineage)],
            width = 0.6, height = 0.95, inherit.aes = FALSE) +
  facet_grid(~grp_f, scales = "free_x", space = "free_x", labeller = label_wrap_gen(width = 12)) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5), breaks = c(-2, -1, 0, 1, 2), name = "Scaled average\nexpression") +
  scale_size_area(max_size = 2.4 * S, limits = c(0, 100), breaks = c(25, 50, 75, 100), name = "% cells\nexpressing") +
  guides(fill = guide_colourbar(barwidth = unit(14 * S, "mm"), barheight = unit(1.6 * S, "mm"), order = 1)) +
  scale_y_discrete(labels = function(x) lab_of(x)) + scale_x_discrete(expand = expansion(add = c(0.9, 0.5))) +
  coord_cartesian(clip = "off") + labs(x = NULL, y = NULL) + theme_s() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = BASE - 1 * S),
        axis.text.y = element_text(size = BASE - 0.8 * S), axis.line = element_blank(), axis.ticks = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.1 * S), panel.spacing.x = unit(0.6 * S, "mm"),
        strip.text = element_text(angle = 90, hjust = 0, vjust = 0.5, size = BASE - 1 * S, face = "bold"),
        strip.clip = "off", legend.position = "bottom", legend.box = "horizontal")
out3 <- file.path(OUT_DIR_S23, "FigS3_marker_dotplot.pdf"); save_pdf_scaled(p3, out3, W = 180, H = 125, S = S)
cat("Wrote", out3, "\n")

# ---- Table S2 with the group labels of Fig. S3 (replaces the earlier hand-written "suggested_annotation") ----
t2 <- merge(MK[, .(plot_order, gene, marker_group)], data.table(marker_group = as.integer(names(LABELS)), group_label = unname(LABELS)), by = "marker_group")
t2 <- merge(t2, glab[, .(marker_group, highest_in = lab_of(top), second_highest_in = lab_of(second))], by = "marker_group")[order(plot_order)]
fwrite(t2[, .(plot_order, gene, marker_group, group_label, highest_in, second_highest_in)], file.path(OUT_DIR_S23, "Table_S2_marker_genes.csv"))
cat("Wrote", file.path(OUT_DIR_S23, "Table_S2_marker_genes.csv"), "\n")
