#!/usr/bin/env Rscript
# =============================================================================
# Fig. 1F, rebuilt with the revised broad cell-type groups (reviewer response, 2026-12-09; groups in code/broad_celltype_groups.R):
# aRG | oRG | IP | preplate/subplate neurons | deep-layer PNs | upper-layer PNs | interneurons | astroglia | OPC.
# Cajal-Retzius, cortical hem, neural crest, subcortical progenitors and unknown cells are not shown (as "Other" was not shown before).
#
# All 56 curated marker genes of the old Fig. 1F, Fig. S3 and Table S2. Values as Seurat DotPlot on the RNA assay (log-normalised data):
#   mean of expm1(data) per group, log1p, z-scored across the shown groups and clipped at +-2.5; % of cells with > 0 counts.
# Genes are ordered as in the old Fig. 1F (figure1.qmd lineage dot plot): each gene goes to the group where z x (% expressed / 100) is
# highest, groups in BROAD_ORDER, then by that score and by max z.
#
# Data: analysis/figures/figS2_S3/figS2_S3_cache.rds (per-cell-type mean expm1(data) and % expressing for the 56 genes, from the
# merged no-MT object = Fig 1 object, 9,613 cells). Group values are the cell-count-weighted means of the per-cell-type values, which is
# exactly the mean over the group's cells. Self-check: the same calculation with the OLD groups must reproduce the old Fig. 1F gene order.
#
# Output (PDF only): analysis/figures/fig1/Fig1F_marker_dotplot[_by_marker_set].pdf (180 mm wide)
#                    analysis/figures/fig1/fig1F_dotplot_values[_by_marker_set].csv, fig1F_group_cell_counts.csv
# Run from the project root (~20 s):  Rscript analysis/figures/fig1/build_fig1F_marker_dotplot.R
#   genes grouped by curated marker set instead (see below):  FIG1F_GENE_ORDER=markerset Rscript analysis/figures/fig1/build_fig1F_marker_dotplot.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); OUT_DIR_FIG1 <- file.path(ROOT, "analysis/figures/fig1"); dir.create(OUT_DIR_FIG1, showWarnings = FALSE)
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

C  <- readRDS(file.path(ROOT, "analysis/figures/figS2_S3/figS2_S3_cache.rds"))
md <- C$md
MK <- fread(file.path(ROOT, "output/sups/Supplementary_marker_genes_celltype_dotplot.csv"))     # the 56 genes (Table S2)
stopifnot(setequal(rownames(C$avg), MK$gene), nrow(md) == 9613)
n_ct <- md[, .N, by = celltype]; setkey(n_ct, celltype)

# ---- group means: cell-count-weighted mean of the per-cell-type values ----
group_values <- function(map, levels) {
  w_mean <- function(M) sapply(levels, function(g) {
    ct <- names(map)[map == g]; stopifnot(all(ct %in% colnames(M)))
    w <- n_ct[ct, N]; as.numeric(M[, ct, drop = FALSE] %*% w / sum(w)) })
  A <- w_mean(C$avg); P <- w_mean(C$pct); rownames(A) <- rownames(P) <- rownames(C$avg)
  z <- t(scale(t(log1p(A)))); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
  score <- z * P / 100
  dom <- apply(score, 1, which.max)
  ord <- rownames(z)[order(dom, -apply(score, 1, max), -apply(z, 1, max))]
  list(A = A, P = P, z = z, dom = setNames(levels[dom], rownames(z)), order = ord)
}

# ---- self-check: old groups must give the old Fig. 1F gene order ----
old <- unique(md[lineage != "Other", .(celltype = as.character(celltype), lineage)])
old_map <- setNames(old$lineage, old$celltype)
OLD_1F <- c("GLI3", "ID4", "UBE2C", "CENPF", "TOP2A", "MKI67", "ENPP2", "EOMES", "NHLH1", "RASGRP1", "PPP1R17", "NEUROD4", "SLC17A6", "LHX9",
            "LMO3", "LDB2", "BCL11B", "TBR1", "TLE4", "PLXND1", "NTRK2", "RELN", "SATB2", "CUX2", "PLXNA4", "NEUROD2", "BHLHE22", "EPHA3",
            "INHBA", "GAD2", "DLX1", "DLX2", "GAD1", "PAX6", "AQP4", "GFAP", "FAM107A", "HOPX", "SPARC", "TNC", "LIFR", "VIM", "GJA1",
            "SOX2", "NES", "HES1", "AGT", "TMEM163", "SCG2", "EGFR", "ASCL1", "DLL1", "OLIG2", "OLIG1", "HES6", "GSX2")
chk <- group_values(old_map, c("Progenitors", "Neural_Progenitors", "Deep_layer", "Upper_layer", "Interneurons", "Astroglia", "Oligo"))
stopifnot(identical(chk$order, OLD_1F))
cat("self-check passed: old groups reproduce the old Fig. 1F gene order\n")

# ---- 2026-12-19: Table S2 v3 markers (ARX added for interneurons). Fig. 1E shows the Table S2 genes with
# shown_in "Fig. 1E; ..." = the 56 curated genes + ARX. Genes not in the cache are computed from the RNA counts of the same cells
# (rc04_ours_rna_counts.qs, Seurat LogNormalize), self-checked against the cache for genes it has. ----
T2v3 <- fread(file.path(ROOT, "analysis/figures/figS2_S3/Table_S2_marker_genes_v3.csv"))
F1GENES <- T2v3[grepl("^Fig. 1E", shown_in), gene]; EXTRA1F <- setdiff(F1GENES, rownames(C$avg))
stopifnot(all(rownames(C$avg) %in% F1GENES))
if (length(EXTRA1F)) {
  suppressPackageStartupMessages({ library(Matrix); library(qs) })
  O <- qread(file.path(ROOT, "analysis/figures/figS_ref_composition/rc04_ours_rna_counts.qs")); om <- O$meta; olib <- colSums(O$counts)
  pc <- function(g) { X <- O$counts[g, om$cell, drop = FALSE]; X <- t(t(X) / olib[om$cell] * 1e4); idx <- split(seq_len(nrow(om)), om$celltype)
    list(avg = do.call(cbind, lapply(idx, function(i) Matrix::rowMeans(X[, i, drop = FALSE])))[, colnames(C$avg), drop = FALSE],
         pct = do.call(cbind, lapply(idx, function(i) 100 * Matrix::rowMeans(X[, i, drop = FALSE] > 0)))[, colnames(C$avg), drop = FALSE]) }
  ck <- pc(c("VIM", "SATB2", "GAD2"))
  stopifnot(max(abs(ck$avg - C$avg[rownames(ck$avg), ]) / pmax(C$avg[rownames(ck$avg), ], 1e-9)) < 1e-8, max(abs(ck$pct - C$pct[rownames(ck$pct), ])) < 1e-8)
  ex <- pc(EXTRA1F); C$avg <- rbind(C$avg, ex$avg); C$pct <- rbind(C$pct, ex$pct); rm(O); invisible(gc())
  cat("added from counts (self-check vs cache OK):", paste(EXTRA1F, collapse = ", "), "\n")
}

# ---- new groups ----
md[, broad := broad_group(celltype)]
counts <- md[, .(cells = .N, organoids = uniqueN(sample)), by = broad][order(match(broad, c(BROAD_ORDER, "Other")))]
counts[, label := c(BROAD_LAB, Other = "Other (not shown)")[broad]]
print(counts)
fwrite(counts, file.path(OUT_DIR_FIG1, "fig1F_group_cell_counts.csv"))

G <- group_values(BROAD_MAP, BROAD_ORDER)

# ---- gene order: FIG1F_GENE_ORDER = "dominant" (default; old Fig. 1F rule) or "markerset" ----
# markerset: each gene goes under the group its curated Table S2 marker set marks (column block), blocks in BROAD_ORDER, genes within a
# block by score (z x % expressed) in that group. Sets for cell types not shown (4 Cajal-Retzius/cortical hem: SPARC, RELN; 7 subcortical
# progenitors: NES, NTRK2, ENPP2) fall back to the dominant rule. FAM107A is moved from the astroglia set to oRG, a classic oRG marker
# that sat with HOPX/LIFR/TNC in an earlier version of the curated list (figure1.qmd).
MODE <- Sys.getenv("FIG1F_GENE_ORDER", "dominant"); stopifnot(MODE %in% c("dominant", "markerset"))
if (MODE == "markerset") {
  SET2GROUP <- c("1" = "aRG", "2" = "IP", "3" = "aRG", "5" = "DL_PN", "6" = "Preplate", "8" = "oRG", "9" = "UL_PN", "10" = "UL_PN",
                 "11" = "DL_PN", "12" = "Astroglia", "13" = "OPC", "14" = "IP", "15" = "IN", "16" = "IN")      # sets 4 and 7: fallback
  GENE_OVERRIDE <- c(FAM107A = "oRG")
  stopifnot(all(SET2GROUP %in% BROAD_ORDER), all(GENE_OVERRIDE %in% BROAD_ORDER))
  blk <- setNames(unname(SET2GROUP[as.character(MK$marker_group)]), MK$gene)
  blk[names(GENE_OVERRIDE)] <- GENE_OVERRIDE
  fb <- names(blk)[is.na(blk)]; blk[fb] <- G$dom[fb]
  cat("fallback (dominant rule) for:", paste0(fb, " -> ", blk[fb]), "\n")
  own <- G$z[cbind(names(blk), blk)] * G$P[cbind(names(blk), blk)] / 100
  G$dom   <- blk[rownames(G$z)]
  G$order <- names(blk)[order(match(blk, BROAD_ORDER), -own)]
}
SUFFIX <- if (MODE == "markerset") "_by_marker_set" else ""

cat("gene order mode:", MODE, "\n")

dd <- merge(melt(as.data.table(G$z, keep.rownames = "gene"), id.vars = "gene", variable.name = "group", value.name = "z"),
            melt(as.data.table(G$P, keep.rownames = "gene"), id.vars = "gene", variable.name = "group", value.name = "pct"), by = c("gene", "group"))
dd <- merge(dd, melt(as.data.table(G$A, keep.rownames = "gene"), id.vars = "gene", variable.name = "group", value.name = "mean_expm1"),
            by = c("gene", "group"))
dd[, `:=`(group = as.character(group), column_block = G$dom[gene], gene_order = match(gene, G$order))]
fwrite(dd[order(gene_order, match(group, BROAD_ORDER))][, .(gene_order, gene, column_block, group, group_label = BROAD_LAB[group],
                                                             mean_expm1, pct_expressed = pct, scaled_z = z)],
       file.path(OUT_DIR_FIG1, paste0("fig1F_dotplot_values", SUFFIX, ".csv")))
cat("genes per column block:\n"); print(table(factor(G$dom[G$order], levels = BROAD_ORDER)))

# ---- plot (style of the old Fig. 1F: genes across the top, groups as rows, first group at the bottom) ----
S <- 4; FONT <- "Arial"; BASE <- 6.5 * S; LW <- 0.25 * S
dd[, gene := factor(gene, levels = G$order)]
dd[, group := factor(group, levels = BROAD_ORDER)]
p <- ggplot(dd, aes(gene, group)) +
  geom_point(aes(size = pct, colour = z), shape = 16) +
  scale_colour_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5),
                         breaks = c(-2, -1, 0, 1, 2), name = "Scaled average\nexpression") +
  scale_size_area(max_size = 2.4 * S, limits = c(0, 100), breaks = c(25, 50, 75), name = "% expressed") +
  scale_x_discrete(position = "top") + scale_y_discrete(labels = BROAD_LAB) +
  guides(colour = guide_colourbar(barwidth = unit(14 * S, "mm"), barheight = unit(1.6 * S, "mm"), title.vjust = 0.9, order = 1),
         size = guide_legend(title.vjust = 0.6, order = 2)) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_family = FONT, base_size = BASE) +
  theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, size = BASE - 1 * S, colour = "black"),
        axis.text.y = element_text(size = BASE - 0.5 * S, colour = "black"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = LW),
        legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(4 * S, "mm"),
        legend.text = element_text(size = BASE - 0.8 * S), legend.title = element_text(size = BASE - 0.5 * S),
        plot.margin = margin(1.5 * S, 2 * S, 1.5 * S, 1.5 * S, "mm"))
out <- file.path(OUT_DIR_FIG1, paste0("Fig1F_marker_dotplot", SUFFIX, ".pdf"))
save_pdf_scaled(p, out, W = as.numeric(Sys.getenv("FIG1F_W", "200")), H = 58, S = S)   # 200 mm = full Fig 1 width (was 180 x 62)
cat("Wrote", out, "\n")
