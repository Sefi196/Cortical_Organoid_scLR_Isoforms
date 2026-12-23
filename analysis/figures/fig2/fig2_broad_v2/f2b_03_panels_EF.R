#!/usr/bin/env Rscript
# =============================================================================
# Fig 2E and 2F with the REVISED broad groups (reviewer response, 2026-12-09; code/broad_celltype_groups.R). Same definitions and style
# as f2v2_03_build_figure2.R / f2v2_04_layers.R (old 7-group panels):
#   E  marker genes of each broad group found at the gene level only, at both levels, or only through an isoform (FindAllMarkers,
#      f2b_01_markers_and_pseudobulk.R); only genes present in both assays (shared universe).
#   F  each pair of broad groups: genes found by DTE or DTU but not DGE, as % of DGE genes (bold); below: DTE | DTU genes, EACH
#      counted against DGE (2026-12-16; was "DTE + DTU-only", which framed DTU as an add-on to DTE). Only genes TESTED by DGE count.
#        DGE  gene padj < 0.05 (pseudobulk DESeq2, RNA; MT genes excluded)      DTE  >= 1 isoform padj < 0.05 (pseudobulk DESeq2, iso)
#        DTU  DTUrtle gene q < 0.01, min tx q < 0.01, >= 1 sig tx, max |dIF| > 0.2 (paper filter)
#      DESeq2: f2b_02_deseq2.R -> output/DE_broad_v2_no_mt. DTUrtle: code/dturtle_broad_v2.slurm -> output/DTU/DTUrtle_broad_v2_no_mt.
#      Until all 36 DTUrtle contrasts exist, F is a DGE + DTE preview (DTU layer = 0) written as Fig2F_broad_v2_preview_DGE_DTE_only.pdf.
# Output (PDF only): analysis/figures/fig2/fig2_broad_v2/Fig2E_broad_v2.pdf, Fig2F_broad_v2[_preview_DGE_DTE_only].pdf,
#                    f2b_panelE_numbers.csv, f2b_layers_by_contrast.csv
# Run from the project root (~1 min):  Rscript analysis/figures/fig2/fig2_broad_v2/f2b_03_panels_EF.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(scales) })
ROOT <- getwd(); OUT_DIR_F2B <- file.path(ROOT, "analysis/figures/fig2/fig2_broad_v2")
DE_DIR_F2B <- file.path(ROOT, "output/DE_broad_v2_no_mt"); DTU_DIR_F2B <- file.path(ROOT, "output/DTU/DTUrtle_broad_v2_no_mt")
source(file.path(ROOT, "code/broad_celltype_groups.R"))
gene_of <- function(feature) sub("^[^-]+-", "", feature)

# ---- style (as f2v2_03_build_figure2.R) ----
BASE_FAMILY <- "Arial"; BASE_SIZE <- 7; TXT <- 6 / .pt; OUTLINE <- "#4a4a4a"; LW <- 0.25
seurat3 <- setNames(hcl(h = c(135, 255), c = 55, l = 65), c("green", "blue"))
marker_cols <- c("Gene only" = "#D9D9D9", "Both" = seurat3[["green"]], "Isoform only" = seurat3[["blue"]])
theme_f2 <- theme_classic(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        axis.text = element_text(size = BASE_SIZE, colour = "black"), axis.title = element_text(size = BASE_SIZE, colour = "black"),
        plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold", hjust = 0), legend.text = element_text(size = BASE_SIZE - 0.5),
        legend.title = element_blank(), legend.key.size = unit(2.6, "mm"), panel.grid = element_blank(), plot.margin = margin(3, 4, 3, 3))
theme_hbar <- theme_f2 + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

# ============================ E ============================
uni <- fread(file.path(OUT_DIR_F2B, "f2b_marker_gene_universe.csv"))$gene
gm  <- fread(file.path(OUT_DIR_F2B, "f2b_gene_markers.csv"))
im  <- fread(file.path(OUT_DIR_F2B, "f2b_iso_markers.csv"))[, parent := gene_of(gene)]
stopifnot(all(unique(gm$cluster) %in% BROAD_ORDER), all(unique(im$cluster) %in% BROAD_ORDER))
mk <- rbindlist(lapply(BROAD_ORDER, function(l) {
  G <- intersect(gm[cluster == l, gene], uni); P <- intersect(im[cluster == l, parent], uni)
  data.table(group = l, class = names(marker_cols), n = c(length(setdiff(G, P)), length(intersect(G, P)), length(setdiff(P, G))),
             iso_only_isoforms = nrow(im[cluster == l & parent %in% setdiff(P, G)]))
}))
mk[, `:=`(pct = 100 * n / sum(n), total = sum(n)), by = group]
numE <- dcast(mk, group + total + iso_only_isoforms ~ class, value.var = "n")[match(BROAD_ORDER, group)]
numE[, `:=`(label = BROAD_LAB[group], pct_isoform_only = round(100 * `Isoform only` / total, 1), pct_both = round(100 * Both / total, 1),
            pct_gene_only = round(100 * `Gene only` / total, 1))]
numE <- rbind(numE, numE[, .(group = "ALL (sum over groups)", total = sum(total), iso_only_isoforms = sum(iso_only_isoforms), Both = sum(Both),
                             `Gene only` = sum(`Gene only`), `Isoform only` = sum(`Isoform only`), label = "All groups",
                             pct_isoform_only = round(100 * sum(`Isoform only`) / sum(total), 1), pct_both = round(100 * sum(Both) / sum(total), 1),
                             pct_gene_only = round(100 * sum(`Gene only`) / sum(total), 1))])
fwrite(numE, file.path(OUT_DIR_F2B, "f2b_panelE_numbers.csv")); print(numE)
mk[, `:=`(group = factor(group, rev(BROAD_ORDER)), class = factor(class, rev(names(marker_cols))))]
pE <- ggplot(mk, aes(pct, group, fill = class)) +
  geom_col(width = 0.55, colour = OUTLINE, linewidth = LW) +
  geom_text(data = unique(mk[, .(group, total)]), aes(x = 101.5, y = group, label = comma(total)), inherit.aes = FALSE,
            hjust = 0, size = TXT, family = BASE_FAMILY, colour = "grey30") +
  scale_fill_manual(values = marker_cols, breaks = names(marker_cols)) + scale_y_discrete(labels = BROAD_LAB) +
  scale_x_continuous(expand = c(0, 0), breaks = c(0, 50, 100), labels = function(x) paste0(x, "%")) +
  coord_cartesian(xlim = c(0, 100), clip = "off") + guides(fill = guide_legend(nrow = 1)) +
  labs(x = "Marker genes", y = NULL) + theme_hbar +
  theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, -4, 0), plot.margin = margin(3, 18, 3, 3))
ggsave(file.path(OUT_DIR_F2B, "Fig2E_broad_v2.pdf"), pE, width = 80, height = 62, units = "mm", device = cairo_pdf)
cat("Wrote Fig2E_broad_v2.pdf\n")

# ============================ F ============================
contrasts <- as.data.table(t(combn(BROAD_ORDER, 2)))[, contrast := paste0(V1, "_vs_", V2)]; setnames(contrasts, c("A", "B", "contrast"))
have_de  <- file.exists(file.path(DE_DIR_F2B, contrasts$contrast, "iso_full_results.csv"))
have_dtu <- file.exists(file.path(DTU_DIR_F2B, contrasts$contrast, paste0("dtu_table_", contrasts$contrast, ".csv")))
cat(sprintf("DESeq2 contrasts available: %d/36 | DTUrtle contrasts available: %d/36\n", sum(have_de), sum(have_dtu)))
if (!all(have_de)) stop("DESeq2 not finished: run f2b_02_deseq2.R first")
DTU_DONE <- all(have_dtu)
lay <- rbindlist(lapply(seq_len(nrow(contrasts)), function(k) {
  ct <- contrasts$contrast[k]
  g   <- fread(file.path(DE_DIR_F2B, ct, "RNA_full_results.csv"))[!grepl("^MT-", feature)]
  iso <- fread(file.path(DE_DIR_F2B, ct, "iso_full_results.csv"))
  tested <- g[!is.na(padj), feature]; dge <- g[padj < 0.05, feature]
  dte <- unique(gene_of(iso[!is.na(padj) & padj < 0.05, feature]))
  dtu_g <- character(0)
  if (have_dtu[k]) {
    dtu <- fread(file.path(DTU_DIR_F2B, ct, paste0("dtu_table_", ct, ".csv")))
    dif_col <- grep("^max\\(", names(dtu), value = TRUE)
    dtu_g <- dtu[gene_qvalue < 0.01 & minimal_tx_qvalue < 0.01 & number_significant_tx >= 1 & abs(get(dif_col)) > 0.2, gene_ID]
  }
  add_dte <- setdiff(intersect(dte, tested), dge); add_dtu <- setdiff(intersect(dtu_g, tested), union(dge, dte))
  data.table(contrast = ct, A = contrasts$A[k], B = contrasts$B[k], genes_tested = length(tested), dge = length(dge),
             added_dte = length(add_dte), added_dtu = length(add_dtu), dte_genes_untested = length(setdiff(dte, tested)),
             dtu_available = have_dtu[k], dtu_genes = length(dtu_g), dtu_not_dge = length(setdiff(intersect(dtu_g, tested), dge)))
}))
lay[, pct_added := 100 * (added_dte + added_dtu) / dge]
fwrite(lay, file.path(OUT_DIR_F2B, "f2b_layers_by_contrast.csv"))
print(lay[order(-pct_added), .(contrast, dge, added_dte, added_dtu, pct_added = round(pct_added, 1))])
cat(sprintf("median %% added: %.1f (range %.1f-%.1f) | median added by DTE: %s | DTU layer %s\n", median(lay$pct_added),
            min(lay$pct_added), max(lay$pct_added), median(lay$added_dte), if (DTU_DONE) "included" else "NOT YET (DTUrtle pending)"))

lay[, `:=`(i = match(A, BROAD_ORDER), j = match(B, BROAD_ORDER))]
lay[, `:=`(x = factor(BROAD_LAB[BROAD_ORDER[pmin(i, j)]], BROAD_LAB), y = factor(BROAD_LAB[BROAD_ORDER[pmax(i, j)]], rev(BROAD_LAB)))]
lay[, xb := as.numeric(x) + (0.1 * (nchar(gsub(",", "", comma(added_dte))) - nchar(gsub(",", "", comma(dtu_not_dge)))) +
                                0.05 * (lengths(regmatches(comma(added_dte), gregexpr(",", comma(added_dte)))) -
                                        lengths(regmatches(comma(dtu_not_dge), gregexpr(",", comma(dtu_not_dge)))))) / 2]
pF <- ggplot(lay, aes(x, y, fill = pct_added)) +
  geom_tile(width = 0.94, height = 0.94, colour = OUTLINE, linewidth = LW) +
  geom_text(aes(label = sprintf("+%.0f%%", pct_added)), vjust = -0.15, size = 5.5 / .pt, family = BASE_FAMILY, fontface = "bold") +
  # DTE | DTU drawn as three pieces (cairo_pdf squeezes the spaces of small text, so a " | " string prints as "258 |75"),
  # the bar shifted so the whole "DTE | DTU" label is centred in the tile (xb, set above)
  geom_text(aes(x = xb - 0.06, label = comma(added_dte)), vjust = 1.35, hjust = 1, size = 4.5 / .pt, family = BASE_FAMILY) +
  geom_text(aes(x = xb, label = "|"), vjust = 1.35, size = 4.5 / .pt, family = BASE_FAMILY) +
  geom_text(aes(x = xb + 0.06, label = comma(dtu_not_dge)), vjust = 1.35, hjust = 0, size = 4.5 / .pt, family = BASE_FAMILY) +
  annotate("text", x = 8.45, y = 6.6, hjust = 1, vjust = 1, size = (BASE_SIZE - 1.5) / .pt, family = BASE_FAMILY, colour = "grey30",
           lineheight = 0.95, label = "Bold: genes found only at the\nisoform level, as % of DGE genes\nBelow: DTE | DTU genes\nnot found by DGE") +
  scale_fill_gradient(low = "white", high = seurat3[["blue"]], limits = c(0, NA), name = "% more genes than DGE") +
  guides(fill = guide_colourbar(title.position = "top", direction = "horizontal",
                                theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(2, "mm")))) +
  labs(x = NULL, y = NULL, title = if (DTU_DONE) NULL else "PREVIEW: DGE + DTE only (DTU layer pending DTUrtle)") +
  theme_f2 +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "inside", legend.position.inside = c(1, 1), legend.justification = c(1, 1),
        legend.title = element_text(size = BASE_SIZE - 1), legend.text = element_text(size = BASE_SIZE - 1.5), legend.background = element_blank(),
        plot.title = element_text(size = BASE_SIZE - 0.5, colour = "#B2182B"))
outF <- file.path(OUT_DIR_F2B, if (DTU_DONE) "Fig2F_broad_v2.pdf" else "Fig2F_broad_v2_preview_DGE_DTE_only.pdf")
ggsave(outF, pF, width = 110, height = 95, units = "mm", device = cairo_pdf)
cat("Wrote", basename(outF), "\n")
