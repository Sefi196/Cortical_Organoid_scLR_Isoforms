#!/usr/bin/env Rscript
# =============================================================================
# New Fig. S3 (replaces the pooled FigS3_marker_dotplot.pdf): the 56 curated marker genes (Table S2) in every annotated
# cell type, one panel per time point: A 1 month, B 3 months, C 6 months. Same style and gene order as the new Fig. 1F
# (analysis/figures/fig1/build_fig1F_marker_dotplot.R): genes across the top, cell types as rows, plain (no group headers or colour strips).
# Rows follow the revised broad groups (code/broad_celltype_groups.R), then the cell types not in Fig. 1F (subcortical progenitors,
# Cajal-Retzius, cortical hem, neural crest, unknown). Every cell type x time point group is shown (smallest: unknown at 1 month, 14 cells).
#
# Values as Fig. S3 / Fig. 1F (Seurat DotPlot style, RNA assay log-normalised data): mean of expm1(data) per group, log1p, z-scored per
# gene WITHIN EACH TIME POINT (colours compare cell types inside a panel, not across panels), clipped at +-2.5; a gene with identical
# averages in every cell type of a time point gets z = 0; % of cells with > 0 counts.
#
# Data: analysis/figures/figS2_S3/figS3_by_age_cache.rds (cell type x time point means, built by build_figS3_dotplot_by_age.R from the
# merged no-MT object = Fig 1 object; ~4 min to rebuild, needs the Seurat object). Gene order read from Fig. 1F's values CSV, so run the
# Fig. 1F script first. Self-check: cell-number-weighted per-age means reproduce the pooled per-cell-type means of figS2_S3_cache.rds.
# Output (PDF only): analysis/figures/figS2_S3/FigS3_marker_dotplot_by_timepoint.pdf (180 mm wide), figS3_by_timepoint_values.csv
# Run from the project root (~20 s):  Rscript analysis/figures/figS2_S3/build_figS3_by_timepoint.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- getwd(); OUT_DIR_S3TP <- file.path(ROOT, "analysis/figures/figS2_S3")
source(file.path(ROOT, "code/broad_celltype_groups.R"))

save_pdf_scaled <- function(p, out, W, H, S) {        # draw at S x size, then shrink with Ghostscript (cairo_pdf mangles 5-6 pt text)
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}

A  <- readRDS(file.path(OUT_DIR_S3TP, "figS3_by_age_cache.rds"))
F1 <- fread(file.path(ROOT, "analysis/figures/fig1/fig1F_dotplot_values.csv"))
GENES <- unique(F1[order(gene_order), gene])
# 2026-12-19: Fig. 1E now has the 56 cached genes + ARX (Table S2 v3); genes beyond the cache are computed below (FIGS2A)
T2v3 <- fread(file.path(OUT_DIR_S3TP, "Table_S2_marker_genes_v3.csv"))
stopifnot(all(rownames(A$avg) %in% GENES), setequal(GENES, T2v3[grepl("^Fig. 1E", shown_in), gene]))

# ---- FIGS2A=1 (2026-12-15): panel A of the combined Fig. S2 (cell-type annotation). Adds the cortical hem markers RSPO2 and LMX1A
# (cited in the Results; not in the 56-gene list) at the right end, drops the A/B/C tags (the assembly adds the panel letter), and
# writes FigS2A_* files; the default run is unchanged. Extra genes from the RNA counts cached by the reference comparison
# (rc04_ours_rna_counts.qs = same 9,613 cells) with Seurat LogNormalize (counts / library size x 1e4): self-checked against the cache.
FIGS2A <- Sys.getenv("FIGS2A") == "1"
if (FIGS2A) {
  suppressPackageStartupMessages({ library(Matrix); library(qs) })
  EXTRA <- setdiff(T2v3[grepl("S2A", shown_in), gene], rownames(A$avg))   # 2026-12-19: ARX, RSPO2, LMX1A, OTX2, TP73, LHX5 (Table S2 v3)
  O <- qread(file.path(ROOT, "analysis/figures/figS_ref_composition/rc04_ours_rna_counts.qs"))
  md <- O$meta; tpk <- c("1 month" = "one_month", "3 months" = "three_month", "6 months" = "six_month")
  md[, grp := paste(celltype, tpk[age], sep = "|")]; lib <- colSums(O$counts)
  norm_avg <- function(g) { X <- O$counts[g, md$cell, drop = FALSE]; X <- t(t(X) / lib[md$cell] * 1e4)
    idx <- split(seq_len(nrow(md)), md$grp)
    list(avg = sapply(idx, function(i) Matrix::rowMeans(X[, i, drop = FALSE]))[, colnames(A$avg), drop = FALSE],
         pct = sapply(idx, function(i) 100 * Matrix::rowMeans(X[, i, drop = FALSE] > 0))[, colnames(A$avg), drop = FALSE]) }
  chk <- norm_avg(c("VIM", "RELN", "SATB2", "GSX2"))                       # must reproduce the Seurat-object cache
  stopifnot(setequal(md$grp, colnames(A$avg)), max(abs(chk$avg - A$avg[rownames(chk$avg), ]) / pmax(A$avg[rownames(chk$avg), ], 1e-9)) < 1e-8,
            max(abs(chk$pct - A$pct[rownames(chk$pct), ])) < 1e-8)
  ex <- norm_avg(EXTRA); A$avg <- rbind(A$avg, ex$avg); A$pct <- rbind(A$pct, ex$pct); GENES <- c(GENES, setdiff(EXTRA, GENES))
  cat("FIGS2A: added", paste(EXTRA, collapse = ", "), "(self-check vs cache OK)\n"); rm(O); invisible(gc())
}
if (!FIGS2A) GENES <- intersect(GENES, rownames(A$avg))                # legacy Fig. S3 by time point: cached genes only

ROW_ORDER <- c(names(BROAD_MAP), BROAD_EXCLUDED)                     # broad-group order, then the cell types not in Fig. 1F
# FIGS2A_CH_TOP (2026-12-19): default ON = the cortical hem row first in every panel
if (FIGS2A && Sys.getenv("FIGS2A_CH_TOP", "1") == "1") ROW_ORDER <- c("CH", setdiff(ROW_ORDER, "CH"))
# FIGS2A (2026-12-16):
#   * neural crest (33 cells) and unknown (14 cells), both 1 month only, are left out of panel A (z recomputed without them);
#   * genes are ordered PER TIME POINT by the row where their scaled expression peaks (rows top to bottom, then by that peak z), so each
#     panel reads as a diagonal; each panel therefore has its own column order (labels are printed on every panel).
#   * a marker detected in < MIN_PCT_SHOW % of cells in EVERY cell type of a time point is not drawn in that panel (its z there is noise
#     and it would sit in an arbitrary row): 1 month 8 (DLX1, AQP4, OLIG1, GSX2, DLX2, OLIG2, GFAP, INHBA), 3 months 6 (OLIG1, DLX1,
#     GAD2, OLIG2, DLX2, GSX2), 6 months 4 (LMX1A, NEUROD4, LHX9, RSPO2). They stay in the values CSV (shown_in_panel = FALSE).
#   FIGS2A_FIXED_ORDER=1 keeps the shared Fig. 1F gene order (and every gene) instead.
MIN_PCT_SHOW <- 10
# MIN_MEAN_SHOW (2026-12-18): a marker is drawn at a time point only if ONE cell type there has >= MIN_PCT_SHOW % of cells detecting it
#   AND a mean of >= MIN_MEAN_SHOW normalised counts per 10,000 (mean of expm1(data); 0.5 = about one UMI per cell at the median depth of
#   17,962 UMIs). Hides low-level detection, e.g. SATB2 at 1 month (31% of aRG, mean 0.32 vs 8.86 in 3-month CPNs); keeps the genuinely
#   low-level markers (OLIG1/OLIG2/GSX2 at 6 months 0.60-0.71, NEUROD4 0.55, PPP1R17 0.57-0.93). MIN_MEAN_SHOW=0 restores the 12-16 rule.
MIN_MEAN_SHOW <- as.numeric(Sys.getenv("MIN_MEAN_SHOW", "0"))   # 0 = off
# FIGS2A_CT_RULE (2026-12-18): default ON = a marker is drawn at a
#   time point only if a cell type it marks (its Table S2 marker group, mapped below; broad groups from code/broad_celltype_groups.R)
#   is present at that age; the 10% detection rule still applies on top. FIGS2A_CT_RULE=0 turns it off.
CT_RULE <- Sys.getenv("FIGS2A_CT_RULE", "1") == "1"
bm <- function(b) names(BROAD_MAP)[BROAD_MAP %in% b]
GRP_CT <- list("Radial glia" = bm(c("aRG", "oRG")), "IPs" = bm("IP"), "Cycling cells" = c("aRG (cycling)", "IN progenitors"),
  "Cajal-Retzius / cortical hem" = c("Cajal-Retzius", "CH"), "Deep-layer neurons" = bm("DL_PN"), "Preplate / subplate" = bm("Preplate"),
  "Subcortical progenitors" = "Subcortical progenitors", "oRG / astroglia" = bm(c("oRG", "Astroglia")), "Upper-layer neurons" = bm("UL_PN"),
  "CPNs" = bm("UL_PN"), "CFuPNs" = bm("DL_PN"), "Astroglia" = bm("Astroglia"), "Oligodendrocyte progenitors" = bm("OPC"),
  "IPs / newborn neurons" = bm("IP"), "IN progenitors" = bm("IN"), "Interneurons" = bm("IN"), "Cortical hem" = "CH", "Neural crest" = "pre-delaminating Neural Crest")
S2T <- fread(file.path(OUT_DIR_S3TP, "Table_S2_marker_genes_v3.csv"))
stopifnot(setequal(S2T$group_label, names(GRP_CT)), all(unlist(GRP_CT) %in% c(names(BROAD_MAP), BROAD_EXCLUDED)))
GENE_CT <- setNames(GRP_CT[S2T$group_label], S2T$gene)
DROP_CT <- if (FIGS2A) c("pre-delaminating Neural Crest", "Unknown") else character(0)
# FIGS2A_ORDER (2026-12-18): default "shared" = the Fig. 1F gene order
#   (+ RSPO2, LMX1A at the end, next to the cortical hem rows) in all three panels; a marker below the display rule at a time point is an
#   EMPTY column there, so the columns line up between panels. FIGS2A_ORDER=diagonal restores the 12-16 per-panel diagonal order.
SHARED <- FIGS2A && Sys.getenv("FIGS2A_ORDER", "diagonal") == "shared"   # default: the per-panel diagonal
DIAG <- FIGS2A && !SHARED && Sys.getenv("FIGS2A_FIXED_ORDER") != "1"
HIDE <- FIGS2A && Sys.getenv("FIGS2A_FIXED_ORDER") != "1"            # display rule (pct + mean floor) applies in both orders
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")   # *PN: "Projection neurons"
lab_of <- function(x) ifelse(x %in% names(ct_lab), ct_lab[x], x)
AGES <- c(one_month = "1 month", three_month = "3 months", six_month = "6 months")

kt <- data.table(grp = colnames(A$avg))[, `:=`(celltype = sub("\\|.*$", "", grp), time_point = sub("^.*\\|", "", grp))]
kt[, n := A$n[grp]]
stopifnot(all(kt$celltype %in% ROW_ORDER), all(kt$time_point %in% names(AGES)), sum(kt$n) == 9613, all(DROP_CT %in% kt$celltype))

# self-check: weighted mean of the per-age means == pooled per-cell-type means used for Fig. 1F
P <- readRDS(file.path(OUT_DIR_S3TP, "figS2_S3_cache.rds"))$avg
rec <- sapply(colnames(P), function(ct) { k <- kt[celltype == ct]; A$avg[rownames(P), k$grp, drop = FALSE] %*% k$n / sum(k$n) })
stopifnot(max(abs(rec - P)) < 1e-8); cat("self-check vs pooled per-cell-type means: OK\n")
if (length(DROP_CT)) { cat(sprintf("left out: %s\n", paste(kt[celltype %in% DROP_CT, sprintf("%s %s (%d cells)", celltype, time_point, n)], collapse = "; ")))
  kt <- kt[!celltype %in% DROP_CT] }

# ---- z per gene within each time point ----
sc <- do.call(cbind, lapply(split(kt$grp, kt$time_point), function(g) {
  g <- g[order(match(sub("\\|.*$", "", g), ROW_ORDER))]
  m <- log1p(A$avg[, g, drop = FALSE]); s <- apply(m, 1, sd); z <- (m - rowMeans(m)) / s
  if (any(s == 0)) cat(sprintf("%s: flat across its cell types (z = 0): %s\n", kt[grp == g[1], time_point], paste(rownames(m)[s == 0], collapse = ", ")))
  z[s == 0, ] <- 0; z }))
stopifnot(!anyNA(sc), setequal(colnames(sc), kt$grp))
sc[sc > 2.5] <- 2.5; sc[sc < -2.5] <- -2.5
dd <- merge(melt(as.data.table(sc, keep.rownames = "gene"), id.vars = "gene", variable.name = "grp", value.name = "z"),
            melt(as.data.table(A$pct, keep.rownames = "gene"), id.vars = "gene", variable.name = "grp", value.name = "pct"), by = c("gene", "grp"))
dd[, grp := as.character(grp)]
dd <- merge(dd, kt, by = "grp")
dd[, mean_expm1 := A$avg[cbind(gene, grp)]]
# per-time-point diagonal order: peak row (in display order), then descending z at the peak
dd[, row_rank := match(celltype, ROW_ORDER)]
pk <- dd[order(-z, row_rank), .SD[1], by = .(time_point, gene)][order(time_point, row_rank, -z)]
pk[, diag_order := seq_len(.N), by = time_point]
dd <- merge(dd, pk[, .(time_point, gene, peak_celltype = celltype, diag_order)], by = c("time_point", "gene"))
dd[, shown := !HIDE | any(pct >= MIN_PCT_SHOW & mean_expm1 >= MIN_MEAN_SHOW), by = .(time_point, gene)]
if (HIDE && CT_RULE) {
  stopifnot(all(GENES %in% names(GENE_CT)))
  dd[, ct_present := any(GENE_CT[[gene[1]]] %in% celltype), by = .(time_point, gene)]
  for (tp in names(AGES)) cat(sprintf("%s: marked cell type absent (not drawn): %s | present but < %d%% everywhere (not drawn): %s\n", AGES[tp],
    paste(unique(dd[time_point == tp & !ct_present, gene]), collapse = ", "), MIN_PCT_SHOW,
    paste(unique(dd[time_point == tp & ct_present & !shown, gene]), collapse = ", ")))
  dd[, shown := shown & ct_present]
}
if (HIDE) for (tp in names(AGES)) cat(sprintf("%s: not drawn (no cell type with >= %d%% of cells and mean >= %.2f): %s\n", AGES[tp], MIN_PCT_SHOW, MIN_MEAN_SHOW,
  paste(unique(dd[time_point == tp & !shown, gene]), collapse = ", ")))
fwrite(dd[order(match(time_point, names(AGES)), match(celltype, ROW_ORDER), match(gene, GENES))][
  , .(time_point = AGES[time_point], celltype, celltype_label = lab_of(celltype), cells = n, gene, gene_order = match(gene, GENES),
      column_order_in_panel = if (DIAG) diag_order else match(gene, GENES), peak_celltype_in_time_point = lab_of(peak_celltype), shown_in_panel = shown,
      mean_expm1, pct_expressed = pct, scaled_z_within_time_point = z)],
  file.path(OUT_DIR_S3TP, if (FIGS2A) "figS2A_marker_dotplot_values.csv" else "figS3_by_timepoint_values.csv"))

# ---- plot: one panel per time point, Fig. 1F style ----
S <- 4; FONT <- "Arial"; BASE <- 6.5 * S; LW <- 0.25 * S
panel <- function(tp) {
  d <- copy(dd[time_point == tp & shown])
  glev <- if (DIAG) unique(d[order(diag_order), gene]) else GENES
  d[, `:=`(gene = factor(gene, levels = glev), celltype = factor(celltype, levels = rev(intersect(ROW_ORDER, unique(celltype)))))]
  ggplot(d, aes(gene, celltype)) +
    geom_point(aes(size = pct, colour = z), shape = 16) +
    scale_colour_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5),
                           breaks = c(-2, -1, 0, 1, 2), name = "Scaled average\nexpression") +
    scale_size_area(max_size = 2.4 * S, limits = c(0, 100), breaks = c(25, 50, 75), name = "% expressed") +
    scale_x_discrete(position = "top", drop = FALSE) + scale_y_discrete(labels = function(x) lab_of(x)) +
    labs(x = NULL, y = NULL, title = sprintf("%s (%s cells)", AGES[tp], format(sum(kt[time_point == tp, n]), big.mark = ","))) +
    theme_classic(base_family = FONT, base_size = BASE) +
    theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, size = BASE - 1 * S, colour = "black"),
          axis.text.y = element_text(size = BASE - 0.5 * S, colour = "black"),
          axis.line = element_blank(), axis.ticks = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = LW),
          plot.title = element_text(size = BASE, face = "bold", margin = margin(0, 0, 1 * S, 0, "mm")),
          plot.tag = element_text(size = 10 * S, face = "bold"),
          plot.margin = margin(1 * S, 2 * S, 2 * S, 1.5 * S, "mm"))
}
n_rows <- kt[, .N, by = time_point][match(names(AGES), time_point), N]
if (DIAG) for (tp in names(AGES)) cat(sprintf("%s columns by peak row: %s\n", AGES[tp],
  paste(pk[time_point == tp & gene %in% dd[time_point == tp & shown, gene], .(k = sprintf("%s %d", lab_of(celltype[1]), .N)), by = celltype]$k, collapse = "; ")))
p <- (panel("one_month") / panel("three_month") / panel("six_month")) +
  plot_layout(heights = n_rows, guides = "collect") + plot_annotation(tag_levels = if (FIGS2A) list(c("", "", "")) else "A") &
  guides(colour = guide_colourbar(barwidth = unit(14 * S, "mm"), barheight = unit(1.6 * S, "mm"), title.vjust = 0.9, order = 1),
         size = guide_legend(title.vjust = 0.6, order = 2)) &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(4 * S, "mm"),
        legend.text = element_text(size = BASE - 0.8 * S), legend.title = element_text(size = BASE - 0.5 * S))
out <- file.path(OUT_DIR_S3TP, if (FIGS2A) "FigS2A_marker_dotplot_by_timepoint.pdf" else "FigS3_marker_dotplot_by_timepoint.pdf")
save_pdf_scaled(p, out, W = 180, H = 175, S = S)
cat("Wrote", out, "\n")
