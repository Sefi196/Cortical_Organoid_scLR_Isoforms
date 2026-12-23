#!/usr/bin/env Rscript
# =============================================================================
# rc10 - Fig. S3B (2026-12-16).
# Rows: the nine broad cell types (code/broad_celltype_groups.R), each shown twice: this study (long-read, all time points pooled) and the
# published PGP1 short-read cells (Paulsen et al., 2022, 1 month; Velasco et al., 2019 / Uzquiano et al., 2022, 3 and 6 months; pooled).
# Published cell types are put into the broad groups by the S3A correspondences (REF2BROAD below); published Cortical Hem, Unknown and
# types with < 50 cells at an age are left out, as are our "Other" cells (as in rc04 and Fig. 1F).
# Genes: two curated annotation markers per broad type, chosen a priori from Table S2 (output/sups/Supplementary_marker_genes_celltype_dotplot.csv),
# NOT ranked on either dataset: aRG ID4 + MKI67 (our aRG group includes cycling aRG), oRG HOPX + TNC, IP EOMES + NHLH1,
# preplate LHX9 + SLC17A6, DL PNs TBR1 + BCL11B, UL PNs SATB2 + CUX2, IN DLX1 + GAD2, astroglia GFAP + AQP4, OPC OLIG1 + OLIG2.
# Values per dataset, computed identically from raw counts (= Seurat DotPlot on log-normalised data, as Fig. 1F): mean of counts per 10,000
# per group, log1p, z-scored across the nine groups WITHIN each dataset (platform differences cancel), clipped at +-2.5; % of cells > 0.
# Output (PDF only): FigS3B_marker_dotplot_vs_published.pdf (default all 56 genes, 184 x 76 mm full width; RC10_GENES=18: 80 x 83 mm) + rc10_marker_dotplot_values.csv
# Run from the project root (~2 min; loads the reference count matrices).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(ggplot2); library(qs) })
ROOT <- getwd(); OUT_DIR_RC10 <- file.path(ROOT, "analysis/figures/figS_ref_composition")
source(file.path(ROOT, "code/broad_celltype_groups.R"))

GENES <- c("ID4", "MKI67", "HOPX", "TNC", "EOMES", "NHLH1", "LHX9", "SLC17A6", "TBR1", "BCL11B", "SATB2", "CUX2", "DLX1", "GAD2",
           "GFAP", "AQP4", "OLIG1", "OLIG2")
MK <- fread(file.path(ROOT, "output/sups/Supplementary_marker_genes_celltype_dotplot.csv")); stopifnot(all(GENES %in% MK$gene))
# 2026-12-16: the agreement numbers for the text are computed over ALL 56 Table S2 markers;
# the plot shows the 18 above (two per broad type) for readability.
# 2026-12-19: Table S2 v3 - ALL = the marker genes of Fig. 1E (56 curated + ARX), in Fig. 1E order
T2v3 <- fread(file.path(ROOT, "analysis/figures/figS2_S3/Table_S2_marker_genes_v3.csv"))
ALL <- unique(fread(file.path(ROOT, "analysis/figures/fig1/fig1F_dotplot_values.csv"))[order(gene_order), gene])
stopifnot(all(MK$gene %in% ALL), setequal(ALL, T2v3[grepl("^Fig. 1E", shown_in), gene]))
REF2BROAD <- c("aRG" = "aRG", "Cycling Progenitors" = "aRG", "oRG" = "oRG", "IP" = "IP", "IPCs" = "IP", "Subcortical" = "Preplate",
               "Newborn PNs" = "DL_PN", "Newborn DL PNs" = "DL_PN", "Unspecified PN" = "DL_PN", "CFuPN" = "DL_PN", "CPN" = "UL_PN",
               "IN progenitors" = "IN", "Immature IN" = "IN", "oRG/Astroglia" = "Astroglia", "Astroglia" = "Astroglia",
               "Glial precursors" = "OPC")
MIN_REF_CELLS <- 50

# per-group mean CP10k and % > 0 for GENES; library size = all genes of the cell
summarise_ds <- function(cnt, grp, GENES = ALL) {
  lib <- colSums(cnt); X <- cnt[GENES, , drop = FALSE]
  cp <- X %*% Diagonal(x = 1e4 / lib)
  f <- factor(grp, levels = BROAD_ORDER); M <- t(fac2sparse(f)); n <- as.numeric(table(f)); stopifnot(all(n > 0))
  A <- as.matrix(cp %*% M) / rep(n, each = length(GENES)); P <- 100 * as.matrix((X > 0) %*% M) / rep(n, each = length(GENES))
  dimnames(A) <- dimnames(P) <- list(GENES, BROAD_ORDER)
  z <- t(scale(t(log1p(A)))); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
  merge(melt(as.data.table(z, keep.rownames = "gene"), id.vars = "gene", variable.name = "group", value.name = "z"),
        melt(as.data.table(P, keep.rownames = "gene"), id.vars = "gene", variable.name = "group", value.name = "pct"), by = c("gene", "group"))[
    , cells := n[match(group, BROAD_ORDER)]]
}

# ---- this study (rc04 cache: RNA counts of the merged no-MT object = Fig. 1 object) ----
O <- qread(file.path(OUT_DIR_RC10, "rc04_ours_rna_counts.qs"))
O$meta[, broad := broad_group(celltype)]; ko <- O$meta$broad != "Other"
D_ours <- summarise_ds(O$counts[, ko], O$meta$broad[ko])[, dataset := "This study"]

# ---- published: Paulsen 1 month (control) + Velasco/Uzquiano 3 and 6 months ----
R1 <- qread(file.path(ROOT, "data/external/Paulson/pgp1_ref_1m_counts_paulsen_labels.qs"))
R36 <- qread(file.path(ROOT, "data/external/velasco_GSE129519/pgp1_ref_3m_6m_counts_uzquiano_labels.qs"))
R1$meta[, age := "1 month"]
keep_ref <- function(meta) { meta <- meta[celltype %in% names(REF2BROAD)]
  meta[meta[, .N, by = .(age, celltype)][N >= MIN_REF_CELLS], on = .(age, celltype), nomatch = 0] }
m1 <- keep_ref(copy(R1$meta)); m36 <- keep_ref(copy(R36$meta))
stopifnot(all(ALL %in% rownames(R1$counts)), all(ALL %in% rownames(R36$counts)), all(ALL %in% rownames(O$counts)))
lib <- c(colSums(R1$counts[, m1$cell]), colSums(R36$counts[, m36$cell]))
Xr <- cbind(R1$counts[ALL, m1$cell], R36$counts[ALL, m36$cell])
# summarise_ds needs library sizes from ALL genes of each matrix (gene sets differ), so build a 1-row helper matrix of the totals
cnt_r <- rbind(Xr, `__rest__` = lib - colSums(Xr))
grp_r <- unname(REF2BROAD[c(m1$celltype, m36$celltype)])
D_ref <- summarise_ds(cnt_r, grp_r)[, dataset := "Published"]
rm(R1, R36); invisible(gc())
cat("published cells per broad type:\n"); print(D_ref[gene == GENES[1], .(group, cells)])
cat("this study cells per broad type:\n"); print(D_ours[gene == GENES[1], .(group, cells)])

DA <- rbind(D_ours, D_ref)
# agreement over ALL 56 markers (numbers for the text): per gene, Pearson r of the scaled profile across the nine types
WA <- dcast(DA, gene + group ~ dataset, value.var = "z")
agA <- merge(WA[, .(r = cor(`This study`, Published), same_peak = group[which.max(`This study`)] == group[which.max(Published)],
                    peak_this_study = group[which.max(`This study`)], peak_published = group[which.max(Published)]), by = gene],
             T2v3[, .(gene, marker_group, group_label)], by = "gene", all.x = TRUE)
fwrite(agA[order(-r)][, r := round(r, 3)], file.path(OUT_DIR_RC10, "rc10_marker_agreement_all56.csv"))
cat(sprintf("
ALL %d markers: median r = %.2f (IQR %.2f-%.2f; %d with r >= 0.8); peak type identical in %d (%.0f%%)
", nrow(agA), median(agA$r),
            quantile(agA$r, .25), quantile(agA$r, .75), sum(agA$r >= 0.8), sum(agA$same_peak), 100 * mean(agA$same_peak)))
cat("lowest agreement / different peak:\n"); print(agA[r < 0.6 | !same_peak][order(r)])
# plotted genes: RC10_GENES = "all" (default, 2026-12-16; Fig. 1F gene order, full page width) or "18"
GMODE <- Sys.getenv("RC10_GENES", "all"); stopifnot(GMODE %in% c("all", "18"))
if (GMODE == "all") {
  F1 <- fread(file.path(ROOT, "analysis/figures/fig1/fig1F_dotplot_values.csv"))
  GENES <- unique(F1[order(gene_order), gene]); stopifnot(setequal(GENES, ALL))
}
D <- DA[gene %in% GENES]
D[, `:=`(gene = factor(gene, GENES), group = factor(group, BROAD_ORDER), dataset = factor(dataset, c("Published", "This study")))]
fwrite(D[order(group, dataset, gene), .(broad_cell_type = BROAD_LAB[as.character(group)], dataset, gene, scaled_z = round(z, 3),
                                        pct_expressed = round(pct, 1), cells)], file.path(OUT_DIR_RC10, "rc10_marker_dotplot_values.csv"))
# agreement summary: per gene, Pearson r of the z profile across the nine types, this study vs published
W <- dcast(D, gene + group ~ dataset, value.var = "z")
agree <- W[, .(r = cor(`This study`, Published)), by = gene]
cat("\nper-gene agreement of the scaled profile (r across the 9 types):\n"); print(agree[order(-r)])
cat(sprintf("PLOTTED 18: median r = %.2f; peak type identical in %d/%d genes\n", median(agree$r),
            W[, .(same = group[which.max(`This study`)] == group[which.max(Published)]), by = gene][, sum(same)], length(GENES)))

# ---- plot (Fig. 1F style; genes italic) ----
S <- 4; FONT <- "Arial"; BASE <- 6.5 * S; LW <- 0.25 * S
lab_grp <- BROAD_LAB; lab_grp["Preplate"] <- "Preplate/subplate\nneurons"   # replace, not append (c() kept the one-line name first)
p <- ggplot(D, aes(gene, dataset)) +
  geom_point(aes(size = pct, colour = z), shape = 16) +
  facet_grid(group ~ ., switch = "y", labeller = as_labeller(lab_grp)) +
  scale_colour_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5),
                         breaks = c(-2, 0, 2), name = "Scaled\nexpression") +
  scale_size_area(max_size = (if (GMODE == "all") 2.0 else 2.3) * S, limits = c(0, 100), breaks = c(25, 75), name = "%\nexpressed") +
  scale_x_discrete(position = "top") +
  guides(colour = guide_colourbar(barwidth = unit(9 * S, "mm"), barheight = unit(1.4 * S, "mm"), title.position = "left",
                                  title.vjust = 0.9, order = 1),
         size = guide_legend(title.position = "left", title.vjust = 0.6, order = 2)) +
  labs(x = NULL, y = NULL, title = "Annotation markers",
       subtitle = if (GMODE == "all") "Annotation marker genes of Fig. 1E (Table S2; same order): this study (long-read) vs published PGP1 cells (short-read; 1, 3 and 6 months pooled)" else
         "This study (long-read) vs published PGP1 cells\n(short-read; 1, 3 and 6 months pooled)") +
  theme_classic(base_family = FONT, base_size = BASE) +
  theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, size = 5.5 * S, colour = "black", face = "italic"),
        axis.text.y = element_text(size = 5 * S, colour = "grey30"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        panel.border = element_rect(colour = "grey40", fill = NA, linewidth = LW * 0.8),
        panel.spacing.y = unit(0.5 * S, "mm"),
        strip.placement = "outside", strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0, hjust = 1, size = 5.7 * S, colour = "black", lineheight = 0.95),
        plot.title = element_text(size = 6.5 * S, face = "bold", hjust = 0), plot.title.position = "plot",
        plot.subtitle = element_text(size = 5.5 * S, hjust = 0, lineheight = 1.1, margin = margin(0, 0, 1 * S, 0, "mm")),
        legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(1 * S, "mm"),
        legend.text = element_text(size = 5 * S), legend.title = element_text(size = 5.5 * S),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-1 * S, 0, 0, 0, "mm"),
        plot.margin = margin((if (GMODE == "all") 1 else 4.5) * S, 1.5 * S, 0.5 * S, 0.5 * S, "mm"))

save_pdf_scaled <- function(p, out, W, H, S) {
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}
W_MM <- as.numeric(Sys.getenv("RC10_W", if (GMODE == "all") "184" else "80")); H_MM <- as.numeric(Sys.getenv("RC10_H", if (GMODE == "all") "64" else "83"))
out <- file.path(OUT_DIR_RC10, "FigS3B_marker_dotplot_vs_published.pdf")
save_pdf_scaled(p, out, W = W_MM, H = H_MM, S = S); cat(sprintf("Wrote %s (%g x %g mm)\n", out, W_MM, H_MM))
