#!/usr/bin/env Rscript
# =============================================================================
# Figure 2 with the REVISED broad cell-type groups (reviewer response, 2026-12-09; code/broad_celltype_groups.R).
# Copy of ../fig2_v2/f2v2_03_build_figure2.R; A-D unchanged (no grouping), E-H moved to the 9 new groups:
#   E  broad-group markers by assay level        f2b_{gene,iso}_markers.csv, f2b_marker_gene_universe.csv  (f2b_01)
#   F  genes found by DTE or DTU but not DGE (% of DGE); tiles DTE | DTU, each vs DGE (2026-12-16) f2b_layers_by_contrast.csv (f2b_03)
#   G gene vs isoform fold change, IP vs deep-layer PNs
#                                                f2b_gene_vs_isoform_IP_vs_DL_PN.csv                       (f2b_04)
#   H  ERGIC3 microexon switch, IP vs deep-layer PNs  f2b_ergic3_pb_broad.csv, f2b_dtu_volcano_IP_vs_DL_PN.csv (f2b_04)
# Until DTUrtle (job 36550408) has finished, F has no DTU layer and the H usage brackets read "DTU pending";
# the output is then Figure2_broad_v2_PREVIEW.pdf. Afterwards: rerun f2b_03, f2b_04, then this -> Figure2_broad_v2.pdf.
# Run from anywhere (~1 min):  Rscript analysis/figures/fig2/fig2_broad_v2/f2b_05_build_figure2.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggrepel)
})

ROOT_DIR <- "."
OUT_DIR_F2V2 <- file.path(ROOT_DIR, "analysis/figures/fig2/fig2_v2")   # unchanged inputs (A-D, IsoViz image, UMAP)
OUT_DIR_F2B  <- file.path(ROOT_DIR, "analysis/figures/fig2/fig2_broad_v2")
source(file.path(ROOT_DIR, "code/broad_celltype_groups.R"))
SHOW_CT <- "IP_vs_DL_PN"; SHOW_AB <- c("IP", "DL_PN")
DTU_DONE <- file.exists(file.path(OUT_DIR_F2B, paste0("f2b_dtu_volcano_", SHOW_CT, ".csv")))
CHECK_DIR <- file.path(ROOT_DIR, "analysis/figures/fig2/landscape_checks")

# "detected" = >= 5 reads in >= 5 cells; shown in A. B-D use every quantified feature by
# default (F2_ISOFORM_SET=expressed restricts them to detected features instead).
DETECT_MIN_COUNTS <- 5
DETECT_MIN_CELLS  <- 5
# pseudobulk floor for the ERGIC3 organoid dots
PB_MIN_CELLS  <- 20
PB_MIN_ERGIC3 <- 20

# ---- style (Fig 1 / Fig S1) --------------------------------------------------
BASE_FAMILY <- "Arial"
BASE_SIZE   <- 7
TXT         <- 6 / .pt
OUTLINE     <- "#4a4a4a"
LW          <- 0.25

tableau10 <- c(blue = "#4E79A7", orange = "#F28E2B", teal = "#76B7B2", gold = "#EDC948",
               purple = "#B07AA1", red = "#E15759", lgrey = "#D3D3D3", grey = "#999999")
biotype_colours <- c(
  "Protein coding" = tableau10[["blue"]], "lncRNA" = tableau10[["orange"]],
  "Retained intron" = tableau10[["teal"]], "NMD" = tableau10[["gold"]],
  "Novel" = tableau10[["purple"]], "Pseudogene" = tableau10[["red"]],
  "Unannotated" = tableau10[["lgrey"]], "Other" = tableau10[["grey"]]
)
sqanti_colours <- c(FSM = tableau10[["blue"]], NIC = tableau10[["orange"]],
                    NNC = tableau10[["red"]], Other = tableau10[["grey"]])
layer_cols <- c("DGE" = tableau10[["gold"]], "Added by DTE" = tableau10[["blue"]],
                "Added only by DTU" = tableau10[["purple"]])
# E-G share one colour language: grey = no isoform-specific result, green = gene and isoform
# result, blue = isoform change hidden at the gene level (also F). Green and blue sit at the hue
# angles of the Seurat / ggplot palette of Fig 1, at lower chroma (100 -> 55). "Gene only" in E
# takes the grey of G, so it stays weaker than "Isoform only", the central message.
seurat3 <- setNames(hcl(h = c(135, 255), c = 55, l = 65), c("green", "blue"))
no_iso_grey <- "#D9D9D9"
marker_cols <- c("Gene only" = no_iso_grey, "Both" = seurat3[["green"]], "Isoform only" = seurat3[["blue"]])
fc_cols <- c("No isoform change" = "#BDBDBD",   # darker than E: tiny points read lighter than bars
             "Gene and isoform change" = seurat3[["green"]],
             "Isoform changes, gene does not" = seurat3[["blue"]])
lineage_colours <- c(Progenitors = "#00A6FF", Neural_Progenitors = "#00BFC4",
                     Deep_layer = "#C79800", Upper_layer = "#F8766D",
                     Interneurons = "#B385FF", Astroglia = "#00BD5C", Oligo = "#00C085")
lineage_labels <- c(Progenitors = "Progenitors", Neural_Progenitors = "Neural progenitors",
                    Deep_layer = "Deep-layer neurons", Upper_layer = "Upper-layer neurons",
                    Interneurons = "Interneurons", Astroglia = "Astroglia", Oligo = "Oligodendrocytes")
# revised broad groups replace the old 7 lineages everywhere below
lineage_colours <- BROAD_COLS[BROAD_ORDER]; lineage_labels <- BROAD_LAB[BROAD_ORDER]
iso_cols <- c("Skips microexon" = "#4D4D4D", "Includes microexon" = "#D62728")

celltype_order <- c(
  "aRG", "aRG (cycling)", "oRG", "oRG/Astroglia", "Subcortical progenitors", "IPs",
  "Progenitors neurons", "Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs",
  "Newborn CFuPNs", "CFuPNs", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN",
  "Astroglia", "Oligo progenitors", "Cajal-Retzius", "CH",
  "pre-delaminating Neural Crest", "Unknown"
)

theme_f2 <- theme_classic(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(
    axis.line    = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks   = element_line(linewidth = 0.3, colour = "black"),
    axis.text    = element_text(size = BASE_SIZE, colour = "black"),
    axis.title   = element_text(size = BASE_SIZE, colour = "black"),
    plot.title   = element_text(size = BASE_SIZE + 0.5, face = "bold", hjust = 0),
    legend.text  = element_text(size = BASE_SIZE - 0.5),
    legend.title = element_blank(),
    legend.key.size = unit(2.6, "mm"),
    panel.grid   = element_blank(),
    plot.margin  = margin(3, 4, 3, 3)
  )
theme_hbar <- theme_f2 + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

numbers <- list()   # every number quoted in the results text, written at the end

simplify_biotype <- function(bt) {
  fcase(
    bt == "protein_coding", "Protein coding",
    bt %in% c("lncRNA", "lincRNA", "antisense", "processed_transcript",
              "sense_intronic", "macro_lncRNA"), "lncRNA",
    bt == "processed_pseudogene", "Pseudogene",
    is.na(bt), "Unannotated",
    default = "Other"
  )
}

# =============================================================================
# data
# =============================================================================
genes <- fread(file.path(CHECK_DIR, "f2_gene_detection.csv"))
isos  <- fread(file.path(CHECK_DIR, "f2_isoform_detection.csv"))
genes[, detected := total_counts >= DETECT_MIN_COUNTS & n_cells >= DETECT_MIN_CELLS]
isos[,  detected := total_counts >= DETECT_MIN_COUNTS & n_cells >= DETECT_MIN_CELLS]

# feature set for B-D
ISOFORM_SET <- Sys.getenv("F2_ISOFORM_SET", "all")
stopifnot(ISOFORM_SET %in% c("expressed", "all"))
genes[, expressed := if (ISOFORM_SET == "all") TRUE else detected]
isos[,  expressed := if (ISOFORM_SET == "all") TRUE else detected]
SET_WORD <- if (ISOFORM_SET == "all") "all" else "expressed"
# panel headings and grey explanatory subtext: off by default (that text lives in the figure legend);
# F2_HEADINGS=1 draws them again -> Figure2_v2_headings.pdf
HEADINGS <- Sys.getenv("F2_HEADINGS", "0") == "1"
hd <- function(x) if (HEADINGS) x else NULL
isos[, `:=`(tx = sub("-.*", "", feature), gene = sub("^[^-]+-", "", feature))]

sq <- fread(file.path(ROOT_DIR, "output/sqanti/remove_unknownstrand_classification_no_mt.txt"),
            select = c("isoform", "structural_category"))
isos <- merge(isos, sq, by.x = "tx", by.y = "isoform", all.x = TRUE)

# isoform -> gene as quantified (Bambu GTF gene_id; written by an awk one-liner into landscape_checks)
t2g <- fread(file.path(CHECK_DIR, "f2_tx2gene_bambu_gtf.tsv"), header = FALSE, col.names = c("tx", "gene_id"))
isos <- merge(isos, t2g, by = "tx", all.x = TRUE)
stopifnot(!anyNA(isos$gene_id))

iso_df <- as.data.table(readRDS(file.path(ROOT_DIR, "data/isoform_df_ensembl_canonical_no_MT.rds")))
isos <- merge(isos, iso_df[, .(feature, biotype_group)], by = "feature", all.x = TRUE)
isos[is.na(biotype_group), biotype_group := "Unannotated"]

gene_bt <- fread(file.path(ROOT_DIR, "output/figures/fig2/tables/panel_E_gene_biotype_biomart_lookup.csv"))
genes <- merge(genes, gene_bt, by.x = "feature", by.y = "gene_id", all.x = TRUE)
genes[, biotype_group := simplify_biotype(gene_biotype)]
stopifnot(nrow(genes) == 50993, nrow(isos) == 223447)

# =============================================================================
# A: quantified vs detected (always the breakdown, whatever the B-D set)
# =============================================================================
cat_df <- rbind(
  data.table(feature = "Genes", level = c("Quantified", "Expressed"),
             n = c(nrow(genes), sum(genes$detected))),
  data.table(feature = "Known isoforms", level = c("Quantified", "Expressed"),
             n = c(isos[novel == FALSE, .N], isos[novel == FALSE & detected == TRUE, .N])),
  data.table(feature = "Novel isoforms", level = c("Quantified", "Expressed"),
             n = c(isos[novel == TRUE, .N], isos[novel == TRUE & detected == TRUE, .N]))
)
cat_df[, `:=`(feature = factor(feature, rev(c("Genes", "Known isoforms", "Novel isoforms"))),
              level = factor(level, c("Expressed", "Quantified")))]
numbers$catalogue <- dcast(cat_df, feature ~ level, value.var = "n")
numbers$isoforms_any_read <- isos[total_counts > 0, .N]

p_A <- ggplot(cat_df, aes(n / 1e3, feature, fill = interaction(level, feature))) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = OUTLINE, linewidth = LW) +
  geom_text(aes(label = comma(n)), position = position_dodge(width = 0.8), hjust = -0.12,
            size = TXT, family = BASE_FAMILY) +
  # 2026-12-18: swatch key, as in Fig. 5A.
  # 2026-12-19: the key moved from above the bars to its own strip under the x axis
  # (p_Akey below; stacked with p_A in the assembly). Old version: Figure2_broad_v2_keyAbove_2026-12-19.pdf
  scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
  scale_fill_manual(values = c(
    "Expressed.Genes" = tableau10[["teal"]], "Quantified.Genes" = alpha(tableau10[["teal"]], 0.35),
    "Expressed.Known isoforms" = tableau10[["blue"]], "Quantified.Known isoforms" = alpha(tableau10[["blue"]], 0.35),
    "Expressed.Novel isoforms" = tableau10[["purple"]], "Quantified.Novel isoforms" = alpha(tableau10[["purple"]], 0.35)
  ), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.42)), breaks = c(0, 100, 200)) +
  labs(x = "Thousands", y = NULL, title = hd("Genes and isoforms"), tag = "A",
       subtitle = hd(sprintf("Light: quantified; dark: detected\n(≥%d reads in total, in ≥%d cells)",
                 DETECT_MIN_COUNTS, DETECT_MIN_CELLS))) +
  theme_hbar +
  theme(plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30"))

A_XMAX <- max(cat_df$n) / 1e3
A_KEY_Y <- c(0.62, 0.28)                                  # two rows, 0.34 units apart = the old spacing above the bars
p_Akey <- ggplot() +
  annotate("rect", xmin = 0, xmax = 14, ymin = A_KEY_Y - 0.11, ymax = A_KEY_Y + 0.11,
           fill = c(alpha("grey30", 0.35), "grey30"), colour = OUTLINE, linewidth = LW) +
  annotate("text", x = 18, y = A_KEY_Y, hjust = 0, size = TXT, family = BASE_FAMILY,
           label = c("Quantified", sprintf("Detected in \u2265%d cells and \u2265%d reads", DETECT_MIN_CELLS, DETECT_MIN_COUNTS))) +
  scale_x_continuous(limits = c(0, A_XMAX), expand = expansion(mult = c(0, 0.42))) +
  scale_y_continuous(limits = c(0, 0.85), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void(base_family = BASE_FAMILY) + theme(plot.margin = margin(0, 4, 0, 3))
A_KEY_H <- c(3.2, 0.85)                                   # panel heights in y units (bars 0.4-3.6, key 0-0.85): same bar thickness
p_A_full <- (p_A / p_Akey) + plot_layout(heights = A_KEY_H)

# =============================================================================
# B: SQANTI structural categories (expressed isoforms)
# =============================================================================
sq_df <- isos[expressed == TRUE & !is.na(structural_category), .(cat = fcase(
  structural_category == "full-splice_match", "FSM",
  structural_category == "novel_in_catalog", "NIC",
  structural_category == "novel_not_in_catalog", "NNC",
  default = "Other"))][, .N, by = cat]
sq_df[, pct := 100 * N / sum(N)]
sq_df <- sq_df[match(c("FSM", "NIC", "NNC", "Other"), cat)]
numbers$sqanti_expressed <- sq_df
numbers$sqanti_other_breakdown <- isos[expressed == TRUE & !structural_category %in%
  c("full-splice_match", "novel_in_catalog", "novel_not_in_catalog"), .N, by = structural_category]

rows_y <- c(Reference = 5, FSM = 4, NIC = 3, NNC = 2, Other = 1)
exons <- rbind(
  data.table(row = "Reference", xmin = c(0, 2, 4, 6), xmax = c(1, 3, 5, 7)),
  data.table(row = "FSM",   xmin = c(0, 2, 4, 6), xmax = c(1, 3, 5, 7)),
  data.table(row = "NIC",   xmin = c(0, 4, 6),    xmax = c(1, 5, 7)),        # known sites, new combination
  data.table(row = "NNC",   xmin = c(0, 2, 4, 6), xmax = c(1, 2.6, 5, 7)),     # novel donor site
  data.table(row = "Other", xmin = c(1.6, 4.4),   xmax = c(2.6, 5.6))
)
exons[, y := rows_y[row]]
exons[, fill := fifelse(row == "Reference", "black", sqanti_colours[row])]
introns <- exons[, .(xs = head(xmax, -1), xe = tail(xmin, -1)), by = .(row, y, fill)]
stat_lab <- sq_df[, .(row = cat, y = rows_y[cat], pct = sprintf("%.1f%%", pct), n = comma(N),
                      col = sqanti_colours[cat])]

p_B <- ggplot() +
  geom_segment(data = introns, aes(x = xs, xend = xe, y = y, yend = y, colour = I(fill)), linewidth = 0.35) +
  geom_rect(data = exons, aes(xmin = xmin, xmax = xmax, ymin = y - 0.24, ymax = y + 0.24, fill = I(fill))) +
  annotate("text", x = -0.3, y = rows_y, hjust = 1, size = TXT, family = BASE_FAMILY,
           fontface = c("plain", "bold", "bold", "bold", "bold"),
           label = c("Reference", "FSM", "NIC", "NNC", "Other")) +
  annotate("segment", x = -2.45, xend = -2.45, y = 0.7, yend = 3.3, linewidth = 0.3) +
  annotate("text", x = -2.75, y = 2, label = "Novel", angle = 90, size = TXT, family = BASE_FAMILY) +
  annotate("text", x = -2.75, y = 4, label = "Known", angle = 90, size = TXT, family = BASE_FAMILY) +
  geom_text(data = stat_lab, aes(x = 7.5, y = y, label = pct, colour = I(col)), hjust = 0,
            size = TXT, family = BASE_FAMILY, fontface = "bold") +
  geom_text(data = stat_lab, aes(x = 12.6, y = y, label = n), hjust = 1, size = TXT,
            family = BASE_FAMILY, colour = "grey30") +
  annotate("text", x = c(7.5, 12.6), y = 5, label = c("%", "Isoforms"), hjust = c(0, 1),
           size = TXT, family = BASE_FAMILY, colour = "grey30") +
  coord_cartesian(xlim = c(-3, 12.8), ylim = c(0.6, 5.4), clip = "off") +
  labs(title = hd(paste0("Structural categories (", SET_WORD, " isoforms)")), tag = "B") +
  theme_void(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold", margin = margin(l = 14)),
        plot.margin = margin(3, 4, 3, 3))

# =============================================================================
# C: expressed isoforms per expressed gene
# =============================================================================
ipg <- isos[expressed == TRUE, .N, by = gene_id]
ipg[, bin := cut(N, c(0, 1, 3, 6, Inf), labels = c("1", "2-3", "4-6", ">=7"))]
ipg_df <- ipg[, .(genes = .N), by = bin][, pct := 100 * genes / sum(genes)][order(bin)]
numbers$isoforms_per_gene <- ipg_df
numbers$genes_with_expressed_isoform <- nrow(ipg)

p_C <- ggplot(ipg_df, aes(bin, pct, fill = bin)) +
  geom_col(width = 0.7, colour = OUTLINE, linewidth = LW) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.4, size = TXT, family = BASE_FAMILY) +
  scale_fill_manual(values = c("1" = "#A8C4DC", "2-3" = "#7AA3C3", "4-6" = "#4E79A7", ">=7" = "#2E5580"),
                    guide = "none") +
  scale_x_discrete(labels = c("1", "2-3", "4-6", "\u22657")) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, max(ipg_df$pct) * 1.18),
                     labels = function(x) paste0(x, "%")) +
  labs(x = if (ISOFORM_SET == "all") "Isoforms per gene" else "Expressed isoforms per gene",
       y = "Genes", title = hd("Isoform complexity"), tag = "C") +
  theme_f2

# =============================================================================
# D: share of features vs share of reads, by biotype
# =============================================================================
biotype_share <- function(d, unit) {
  feat  <- d[expressed == TRUE, .N, by = biotype_group][, pct := 100 * N / sum(N)]
  reads <- d[, .(r = sum(total_counts)), by = biotype_group][, pct := 100 * r / sum(r)]
  out <- rbind(feat[, .(biotype_group, measure = paste("%", unit), pct, n = N)],
               reads[, .(biotype_group, measure = "% of reads", pct, n = NA_real_)])
  out[, unit := unit]
}
bt_df <- rbind(biotype_share(genes, "genes"), biotype_share(isos, "isoforms"))
bt_df[, measure_type := fifelse(grepl("reads", measure), "Reads", "Features")]
numbers$biotype <- dcast(bt_df, unit + biotype_group ~ measure_type, value.var = "pct")

bt_plot <- function(u, title) {
  d <- bt_df[unit == u]
  ord <- d[measure_type == "Features"][order(pct), biotype_group]
  d[, biotype_group := factor(biotype_group, ord)]
  d[, facet := factor(fifelse(measure_type == "Features", paste("% of", SET_WORD, u), "% of reads"),
                      c(paste("% of", SET_WORD, u), "% of reads"))]
  ggplot(d, aes(pct, biotype_group, fill = biotype_group)) +
    geom_col(width = 0.72, colour = OUTLINE, linewidth = LW) +
    geom_text(aes(label = sprintf("%.1f", pct)), hjust = -0.15, size = TXT, family = BASE_FAMILY) +
    facet_grid(. ~ facet) +
    scale_fill_manual(values = biotype_colours, guide = "none") +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 112), breaks = c(0, 50, 100)) +
    labs(x = NULL, y = NULL, title = title) +
    theme_hbar +
    theme(strip.background = element_blank(), strip.text = element_text(size = BASE_SIZE),
          panel.spacing.x = unit(4, "mm"))
}
# bare figure: short "Genes" / "Isoforms" headers so the two halves are told apart
p_D1 <- bt_plot("genes", if (HEADINGS) "Genes by biotype" else "Genes") + labs(tag = "D")
p_D2 <- bt_plot("isoforms", if (HEADINGS) "Isoforms by biotype" else "Isoforms")
if (!HEADINGS) {
  p_D1 <- p_D1 + theme(plot.title = element_text(size = BASE_SIZE, face = "bold", hjust = 0.5))
  p_D2 <- p_D2 + theme(plot.title = element_text(size = BASE_SIZE, face = "bold", hjust = 0.5))
}

# =============================================================================
# F: what each layer adds, all 21 lineage contrasts (f2v2_04_layers.R)
# =============================================================================
lay <- fread(file.path(OUT_DIR_F2B, "f2b_layers_by_contrast.csv"))
DTU_DONE <- DTU_DONE && all(lay$dtu_available)
lay[, label := paste(lineage_labels[A], "vs", lineage_labels[B])]
ord_e <- lay[order(pct_added), label]
lay_long <- melt(lay[, .(contrast, label, DGE = dge, `Added by DTE` = added_dte, `Added only by DTU` = added_dtu)],
                 id.vars = c("contrast", "label"), variable.name = "layer", value.name = "n")
lay_long[, `:=`(label = factor(label, ord_e), layer = factor(layer, rev(names(layer_cols))))]
lab_e <- lay[, .(label = factor(label, ord_e), total = dge + added_dte + added_dtu, pct_added,
                 face = fifelse(contrast == SHOW_CT, "bold", "plain"))]
numbers$layers <- lay[order(-pct_added), .(contrast, dge, added_dte, dtu_not_dge, added_dtu, pct_added = round(pct_added, 1))]
numbers$layers_summary <- lay[, .(median_pct_added = median(pct_added), min = min(pct_added), max = max(pct_added),
                                  total_added_dte = sum(added_dte), total_added_dtu = sum(added_dtu))]

# lineage x lineage grid (lower triangle, Fig 1 order): % of genes added to DGE by DTE / DTU
lin_ord <- names(lineage_labels)
lay[, `:=`(i = match(A, lin_ord), j = match(B, lin_ord), added = added_dte + added_dtu)]
lab_F <- replace(lineage_labels, "Preplate", "Preplate/subplate")   # shorter axis label: 8 x 8 grid
lay[, `:=`(x = factor(lab_F[lin_ord[pmin(i, j)]], lab_F),
           y = factor(lab_F[lin_ord[pmax(i, j)]], rev(lab_F)))]
# DTE vs DTU: per pair, genes added by DTE and genes added only by DTU (not DGE, not DTE);
# dtu_not_dge - added_dtu = DTU genes that DTE also finds
lay[, dtu_also_dte := dtu_not_dge - added_dtu]
numbers$dte_vs_dtu <- lay[, .(median_added_dte = median(added_dte), median_added_dtu_only = median(added_dtu),
                              median_dtu_not_dge = median(dtu_not_dge), median_dtu_also_dte = median(dtu_also_dte),
                              sum_added_dte = sum(added_dte), sum_added_dtu_only = sum(added_dtu),
                              sum_dtu_not_dge = sum(dtu_not_dge))]
dte_dtu_note <- with(numbers$dte_vs_dtu, sprintf(
  "Median per pair, genes not found by DGE:\nDTE %s, DTU %s", comma(median_added_dte), comma(median_dtu_not_dge)))
# 2026-12-16: tiles now show DTE | DTU, EACH counted against DGE
# (genes tested by DGE, not DGE-significant); the bold % is unchanged = genes found by DTE or DTU but not DGE, as % of DGE.
tile_key <- "Bold: genes found only at the\nisoform level, as % of DGE genes\nBelow: DTE | DTU genes\nnot found by DGE"

lay[, xb := as.numeric(x) + (0.1 * (nchar(gsub(",", "", comma(added_dte))) - nchar(gsub(",", "", comma(dtu_not_dge)))) +
                                0.05 * (lengths(regmatches(comma(added_dte), gregexpr(",", comma(added_dte)))) -
                                        lengths(regmatches(comma(dtu_not_dge), gregexpr(",", comma(dtu_not_dge)))))) / 2]
p_layers <- ggplot(lay, aes(x, y, fill = pct_added)) +
  geom_tile(width = 0.94, height = 0.94, colour = OUTLINE, linewidth = LW) +
  geom_tile(data = lay[contrast == SHOW_CT], width = 0.94, height = 0.94,
            fill = NA, colour = "black", linewidth = 0.6) +
  geom_text(aes(label = sprintf("+%.0f%%", pct_added)), vjust = -0.15,
            size = 5.5 / .pt, family = BASE_FAMILY, fontface = "bold") +
  # DTE | DTU drawn as three pieces (cairo_pdf squeezes the spaces of small text, so a " | " string prints as "258 |75"),
  # the bar shifted so the whole "DTE | DTU" label is centred in the tile (xb, set above)
  geom_text(aes(x = xb - 0.06, label = comma(added_dte)), vjust = 1.35, hjust = 1, size = 4.5 / .pt, family = BASE_FAMILY) +
  geom_text(aes(x = xb, label = "|"), vjust = 1.35, size = 4.5 / .pt, family = BASE_FAMILY) +
  geom_text(aes(x = xb + 0.06, label = comma(dtu_not_dge)), vjust = 1.35, hjust = 0, size = 4.5 / .pt, family = BASE_FAMILY) +
  # the empty upper triangle holds the colour key, the tile key and (headings version) the DTE vs DTU summary
  annotate("text", x = 8.45, y = 6.6, hjust = 1, vjust = 1, label = tile_key, size = (BASE_SIZE - 1.5) / .pt,
           family = BASE_FAMILY, colour = "grey30", lineheight = 0.95) +
  (if (HEADINGS) annotate("text", x = 8.45, y = 5.6, hjust = 1, vjust = 1, label = dte_dtu_note, size = (BASE_SIZE - 1) / .pt,
           family = BASE_FAMILY, colour = "grey30", lineheight = 0.95)) +
  scale_fill_gradient(low = "white", high = seurat3[["blue"]], limits = c(0, NA), name = "% more genes than DGE") +
  guides(fill = guide_colourbar(title.position = "top", direction = "horizontal",
                                theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(2, "mm")))) +
  labs(x = NULL, y = NULL, tag = "F", title = hd("Genes found only at isoform level"),
       subtitle = hd("Each broad-cell-type pair: genes found by DTE or DTU but not DGE, as % of DGE genes\n(below: DTE | DTU genes, each not found by DGE; outlined: G, H)")) +
  theme_f2 +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "inside", legend.position.inside = c(1, 1), legend.justification = c(1, 1),
        legend.title = element_text(size = BASE_SIZE - 1), legend.text = element_text(size = BASE_SIZE - 1.5),
        legend.background = element_blank(),
        plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30"))

# =============================================================================
# G: gene vs isoform fold change, neural progenitors vs deep layer (f2v2_04_layers.R)
# =============================================================================
ERGIC3_TX <- c(skip = "ENST00000348547.7-ERGIC3", incl = "ENST00000357394.8-ERGIC3")
FC_LIM <- 8
# pt; G is width-limited (square), the slack below it keeps its top level with H (title or image)
G_BOTTOM_PAD <- if (HEADINGS) 30 else as.numeric(Sys.getenv("F2_G_PAD", "0"))
fc <- fread(file.path(OUT_DIR_F2B, paste0("f2b_gene_vs_isoform_", SHOW_CT, ".csv")))
fc[, `:=`(gx = pmax(pmin(g_l2fc, FC_LIM), -FC_LIM), iy = pmax(pmin(i_l2fc, FC_LIM), -FC_LIM))]
fc_n <- fc[, .(isoforms = .N, genes = uniqueN(gene)), by = cls]
numbers$gene_vs_isoform <- fc_n
numbers$hidden_fold_changes <- fc[cls == "Isoform changes, gene does not",
                                  .(median_abs_gene_l2fc = median(abs(g_l2fc)), median_abs_iso_l2fc = median(abs(i_l2fc)))]
fc_lab <- setNames(sprintf("%s (%s)", fc_n$cls, comma(fc_n$isoforms)), fc_n$cls)
erg <- fc[feature %in% ERGIC3_TX]
erg[, iso := fifelse(feature == ERGIC3_TX[["incl"]], "Includes microexon", "Skips microexon")]
erg[, `:=`(lx = 1.6, ly = fifelse(iso == "Skips microexon", 6.2, -3.4),
           # gene / isoform names in italics (plotmath, parsed below; 2026-12-16)
           lab = fifelse(iso == "Skips microexon", 'bolditalic("ERGIC3-202")~bold("(canonical)")',
                         'bolditalic("ERGIC3-203")~bold("(microexon)")'))]
hid <- fc_n[cls == "Isoform changes, gene does not"]

p_scatter <- ggplot(fc, aes(gx, iy)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.25) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_point(data = fc[cls == "No isoform change"], aes(colour = cls), size = 0.25, stroke = 0) +
  geom_point(data = fc[cls == "Gene and isoform change"], aes(colour = cls), size = 0.4, stroke = 0, alpha = 0.7) +
  geom_point(data = fc[cls == "Isoform changes, gene does not"], aes(colour = cls), size = 0.5, stroke = 0, alpha = 0.9) +
  geom_point(data = erg, aes(fill = iso), shape = 21, colour = "black", size = 2.2, stroke = 0.4) +
  geom_segment(data = erg, aes(x = gx, y = iy, xend = lx, yend = ly), colour = "black", linewidth = 0.25) +
  geom_text(data = erg, aes(x = lx, y = ly, label = lab, colour = NULL), hjust = 0, vjust = 0.5, size = TXT, parse = TRUE,
            family = BASE_FAMILY, fontface = "bold", colour = iso_cols[erg$iso]) +
  annotate("text", x = FC_LIM, y = -FC_LIM, hjust = 1, vjust = 0, size = TXT, family = BASE_FAMILY,
           colour = hcl(255, 55, 45), fontface = "bold",
           label = sprintf("%s isoforms in %s genes\nchange while their gene does not",
                           comma(hid$isoforms), comma(hid$genes))) +
  scale_colour_manual(values = fc_cols, labels = fc_lab, breaks = names(fc_cols)) +
  scale_fill_manual(values = iso_cols, guide = "none") +
  scale_x_continuous(limits = c(-FC_LIM, FC_LIM)) + scale_y_continuous(limits = c(-FC_LIM, FC_LIM)) +
  coord_fixed(clip = "off") +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.8, alpha = 1))) +
  labs(x = "Gene log2 fold change", y = "Isoform log2 fold change", tag = "G",
       title = if (HEADINGS) "Isoform changes hidden at the gene level" else "IP vs deep-layer PNs",
       subtitle = hd("IP vs deep-layer PNs\n(> 0: higher in IP)\nOne point per isoform")) +
  theme_f2 +
  theme(legend.position = "bottom", legend.justification = "left", legend.margin = margin(-2, 0, 0, 0),
        plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30"),
        plot.margin = margin(3, 22, G_BOTTOM_PAD, 3))   # bottom pad top-aligns G with H
if (!HEADINGS) p_scatter <- p_scatter + theme(plot.title = element_text(size = BASE_SIZE, face = "bold", hjust = 0.5))

# =============================================================================
# E: lineage markers (FindAllMarkers, f2v2_05_lineage_markers.R) by detection level,
#    in gene units, restricted to genes present in BOTH assays
# =============================================================================
uni <- fread(file.path(OUT_DIR_F2B, "f2b_marker_gene_universe.csv"))$gene
lgm <- fread(file.path(OUT_DIR_F2B, "f2b_gene_markers.csv"))
lim <- fread(file.path(OUT_DIR_F2B, "f2b_iso_markers.csv"))
lim[, parent := sub("^[^-]+-", "", gene)]
mk_parts <- lapply(names(lineage_labels), function(l) {
  G <- intersect(lgm[cluster == l, gene], uni)
  P <- intersect(lim[cluster == l, parent], uni)
  iso_only <- lim[cluster == l & parent %in% setdiff(P, G), gene]
  list(counts = data.table(lineage = l, class = names(marker_cols),
                           n = c(length(setdiff(G, P)), length(intersect(G, P)), length(setdiff(P, G))),
                           iso_only_isoforms = length(iso_only)),
       iso_only = iso_only)
})
mk <- rbindlist(lapply(mk_parts, `[[`, "counts"))
mk[, `:=`(pct = 100 * n / sum(n), total = sum(n)), by = lineage]
numbers$lineage_markers <- dcast(mk, lineage + iso_only_isoforms ~ class, value.var = "n")
numbers$lineage_markers_universe <- data.table(shared_gene_universe = length(uni),
                                               gene_markers_outside_universe = nrow(lgm[!gene %in% uni]),
                                               iso_markers_outside_universe = nrow(lim[!parent %in% uni]))
iso_df_bt <- as.data.table(readRDS(file.path(ROOT_DIR, "data/isoform_df_ensembl_canonical_no_MT.rds")))[, .(feature, biotype_group)]
io <- iso_df_bt[data.table(feature = unlist(lapply(mk_parts, `[[`, "iso_only"))), on = "feature"]
numbers$iso_only_marker_biotypes <- io[, .N, by = biotype_group][, pct := round(100 * N / sum(N), 1)][order(-N)]

mk[, `:=`(lineage = factor(lineage, rev(names(lineage_labels))), class = factor(class, rev(names(marker_cols))))]
mk_lab <- unique(mk[, .(lineage, total)])
p_markers <- ggplot(mk, aes(pct, lineage, fill = class)) +
  geom_col(width = 0.55, colour = OUTLINE, linewidth = LW) +
  geom_text(data = mk_lab, aes(x = 101.5, y = lineage, label = comma(total)), inherit.aes = FALSE,
            hjust = 0, size = TXT, family = BASE_FAMILY, colour = "grey30") +
  scale_fill_manual(values = marker_cols, breaks = names(marker_cols)) +
  scale_y_discrete(labels = lineage_labels) +
  scale_x_continuous(expand = c(0, 0), breaks = c(0, 50, 100), labels = function(x) paste0(x, "%")) +
  coord_cartesian(xlim = c(0, 100), clip = "off") +
  guides(fill = guide_legend(nrow = 1)) +
  labs(x = "Marker genes", y = NULL, tag = "E", title = hd("Broad cell-type markers by assay level"),
       subtitle = hd("Genes present in both assays\nRight: number of marker genes")) +
  theme_hbar +
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = if (HEADINGS) margin(0, 0, -4, 0) else margin(5, 0, -4, 14),   # bare: clear the tag
        plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30"),
        plot.title.position = "plot", legend.location = "plot",
        plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold", hjust = 0, margin = margin(l = 12, b = 2)),
        plot.margin = margin(3, 18, 3, 3))

# =============================================================================
# H: ERGIC3 microexon switch
# =============================================================================
gtf <- fread(cmd = sprintf("grep -E '%s|%s' %s", sub("-ERGIC3", "", ERGIC3_TX[1]), sub("-ERGIC3", "", ERGIC3_TX[2]),
                           file.path(ROOT_DIR, "output/sqanti/no_mt_for_sqanti.gtf")),
             header = FALSE, sep = "\t")[V3 == "exon"]
gtf[, tx := sub('.*transcript_id "([^"]+)".*', "\\1", V9)]
ex <- gtf[, .(tx, start = V4, end = V5)]
ex[, iso := fifelse(tx == sub("-ERGIC3", "", ERGIC3_TX[["incl"]]), "Includes microexon", "Skips microexon")]

# compress introns to a fixed width so the 15-nt microexon is visible
GAP_W <- 120
blocks <- unique(ex[, .(start, end)])[order(start)]
merged <- blocks[, .(start = start[1], end = max(end)), by = .(grp = cumsum(c(1, head(cummax(end), -1) < tail(start, -1))))]
merged[, gap_before := c(0, pmin(start[-1] - head(end, -1), GAP_W))]
merged[, new_start := cumsum(c(0, head(end - start, -1) + 1)) + cumsum(gap_before)]
to_x <- function(pos) {
  i <- findInterval(pos, merged$start)
  merged$new_start[i] + (pos - merged$start[i])
}
ex[, `:=`(x0 = to_x(start), x1 = to_x(end) + 1)]
ex[, `:=`(width = end - start + 1, y = fifelse(iso == "Includes microexon", 1, 2))]
micro <- ex[iso == "Includes microexon" & width < 30]
stopifnot(nrow(micro) == 1, micro$width == 15)
numbers$microexon <- micro[, .(chr = "chr20", start, end, width)]

# IsoViz (Wan et al., 2024) view of the locus: the image of the earlier Figure 2 (extracted from that
# PDF; ERGIC3-202 = ENST00000348547, canonical; ERGIC3-203 = ENST00000357394). The red box marks the
# 15-nt microexon of ERGIC3-203; its pixel position (x ~1025, y ~237 from the top) was read off the image.
isoviz <- png::readPNG(file.path(OUT_DIR_F2V2, "ERGIC3_IsoViz_Wan2024.png"))
iv_w <- ncol(isoviz)
iv_h <- nrow(isoviz)
p_H1 <- ggplot() +
  annotation_raster(isoviz, xmin = 0, xmax = iv_w, ymin = 0, ymax = iv_h) +
  annotate("rect", xmin = 1012, xmax = 1038, ymin = iv_h - 257, ymax = iv_h - 217, fill = NA,
           colour = iso_cols[["Includes microexon"]], linewidth = 0.7) +
  scale_x_continuous(limits = c(0, iv_w), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, iv_h), expand = c(0, 0)) +
  coord_fixed() +
  labs(title = hd(expression(bolditalic("ERGIC3")*": an isoform switch invisible at the gene level")), tag = "H",
       subtitle = hd(expression("Red box: 15-nt microexon (+5 amino acids), present only in "*italic("ERGIC3-203")))) +
  theme_void(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold", margin = margin(l = 14)),
        plot.subtitle = element_text(size = BASE_SIZE - 1, colour = iso_cols[["Includes microexon"]],
                                     margin = margin(l = 14, t = 2, b = 2)),
        plot.margin = margin(3, 4, 0, 3))

# H bottom row: only the two broad cell types compared in G (neural progenitors vs deep-layer neurons)
NP_DL <- SHOW_AB
np_dl_labels <- c(IP = "IP", DL_PN = "Deep-layer\nPNs")
pb <- setnames(fread(file.path(OUT_DIR_F2B, "f2b_ergic3_pb_broad.csv")), "group", "lineage")[lineage %in% NP_DL]
iso_cols_pb <- grep("-ERGIC3$", names(pb), value = TRUE)   # isoform columns only (not gene_ERGIC3)
stopifnot(!"gene_ERGIC3" %in% iso_cols_pb)
pb[, ergic3_iso_total := rowSums(.SD), .SDcols = iso_cols_pb]
pb <- pb[n_cells >= PB_MIN_CELLS & ergic3_iso_total >= PB_MIN_ERGIC3]
pb[, lineage := factor(lineage, NP_DL)]
numbers$ergic3_pseudobulks <- pb[, .N, by = lineage]

# bars: mean over organoid pseudobulks, error bars: 95% t-interval of that mean (floored at 0)
mean_ci <- function(v) {
  n <- length(v)
  h <- if (n > 1) qt(0.975, n - 1) * sd(v) / sqrt(n) else NA_real_
  list(mean = mean(v), lo = max(mean(v) - h, 0), hi = mean(v) + h, n = n)
}
p_stars <- function(p) fcase(p < 0.001, "***", p < 0.01, "**", p < 0.05, "*", default = "NS")
# significance bracket; b: x0, x1, y, label, col
bracket <- function(b, tick) list(
  geom_segment(data = b, aes(x = x0, xend = x1, y = y, yend = y, colour = I(col)), inherit.aes = FALSE, linewidth = 0.35, show.legend = FALSE),
  geom_segment(data = b, aes(x = x0, xend = x0, y = y, yend = y - tick, colour = I(col)), inherit.aes = FALSE, linewidth = 0.35, show.legend = FALSE),
  geom_segment(data = b, aes(x = x1, xend = x1, y = y, yend = y - tick, colour = I(col)), inherit.aes = FALSE, linewidth = 0.35, show.legend = FALSE),
  geom_text(data = b, aes(x = (x0 + x1) / 2, y = y, label = label, colour = I(col)), inherit.aes = FALSE,
            vjust = -0.15, size = TXT, family = BASE_FAMILY, fontface = "bold", show.legend = FALSE)
)
h_theme <- theme_f2 +
  theme(plot.title = element_text(size = BASE_SIZE - 1, colour = "grey30", face = "plain"),
        plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30"),
        plot.title.position = "plot", axis.text.x = element_text(size = BASE_SIZE - 1))

# gene level: DESeq2 on organoid pseudobulks (Table S2)
dge <- fread(file.path(ROOT_DIR, "output/DE_broad_v2_no_mt", SHOW_CT, "RNA_full_results.csv"))[feature == "ERGIC3"]
numbers$ergic3_dge <- dge[, .(log2FoldChange, padj)]
numbers$ergic3_dte <- fc[gene == "ERGIC3", .(feature, i_l2fc, i_padj)]
gene_cpm <- pb[, .(sample, lineage, cpm = 1e6 * gene_ERGIC3 / rna_lib)]
gene_sum <- gene_cpm[, mean_ci(cpm), by = lineage]
numbers$ergic3_gene_cpm <- gene_sum
br_gene <- data.table(x0 = 1, x1 = 2, y = max(gene_sum$hi, gene_cpm$cpm) * 1.08, label = p_stars(dge$padj), col = "black")

p_Hgene <- ggplot(gene_cpm, aes(lineage, cpm)) +
  geom_col(data = gene_sum, aes(lineage, mean, fill = lineage), inherit.aes = FALSE,
           width = 0.6, alpha = 0.35, colour = OUTLINE, linewidth = LW) +
  geom_errorbar(data = gene_sum, aes(lineage, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.22, linewidth = 0.35) +
  geom_point(aes(colour = lineage), position = position_jitter(width = 0.1, seed = 1), size = 0.8, stroke = 0) +
  bracket(br_gene, tick = br_gene$y * 0.03) +
  scale_fill_manual(values = lineage_colours, guide = "none") +
  scale_colour_manual(values = lineage_colours, guide = "none") +
  scale_x_discrete(labels = np_dl_labels) +
  scale_y_continuous(limits = c(0, br_gene$y * 1.3), expand = c(0, 0), breaks = c(0, 25, 50, 75)) +
  # title + subtitle both in subtitle style; plotmath for the log2 subscript
  labs(x = NULL, y = "Gene (CPM)", title = hd("Gene level")) +
  h_theme

# isoform level: share of ERGIC3 reads per organoid pseudobulk; significance = DTUrtle transcript q
dtu <- if (DTU_DONE) fread(file.path(OUT_DIR_F2B, paste0("f2b_dtu_volcano_", SHOW_CT, ".csv")))[tx_id %in% ERGIC3_TX] else
  data.table(tx_id = ERGIC3_TX, gene_q = NA_real_, tx_q = NA_real_, prop_ip = NA_real_, prop_dl = NA_real_, dIF = NA_real_)
numbers$ergic3_dtu <- dtu[, .(tx_id, gene_q, tx_q, prop_ip, prop_dl, dIF)]
# isoform usage: share of all ERGIC3 isoform reads per organoid pseudobulk; bracket per isoform =
# DTUrtle transcript q
iso_labels <- c("Skips microexon" = "ERGIC3-202", "Includes microexon" = "ERGIC3-203")
iso_breaks <- names(iso_labels)                                         # legend: same order, names in italics
iso_labels_it <- expression(italic("ERGIC3-202"), italic("ERGIC3-203"))
frac <- pb[, .(sample, lineage,
               `Skips microexon` = 100 * get(ERGIC3_TX[["skip"]]) / ergic3_iso_total,
               `Includes microexon` = 100 * get(ERGIC3_TX[["incl"]]) / ergic3_iso_total)]
frac <- melt(frac, id.vars = c("sample", "lineage"), variable.name = "iso", value.name = "pct")
frac[, iso := factor(iso, names(iso_cols))]
frac_sum <- frac[, mean_ci(pct), by = .(lineage, iso)]
numbers$ergic3_fraction <- dcast(frac_sum, lineage ~ iso, value.var = "mean")
# each bracket sits just above its own isoform's bars (dodge offsets -/+0.175 for width 0.7)
br_iso <- frac_sum[, .(y = max(hi, frac[iso == .BY$iso, pct]) + 6), by = iso]
br_iso[, `:=`(x0 = 1 + fifelse(iso == "Skips microexon", -0.175, 0.175), col = iso_cols[as.character(iso)],
              label = p_stars(dtu$tx_q[match(ERGIC3_TX[fifelse(iso == "Includes microexon", "incl", "skip")], dtu$tx_id)]))]
br_iso[, x1 := x0 + 1]
if (!DTU_DONE) br_iso[, label := "DTU pending"]
# the brackets overlap in x, so the higher one clears the lower one's label (~25% of the axis)
br_iso[, y := { lo <- which.min(y); y[-lo] <- max(y[-lo], y[lo] + 25); y }]
stopifnot(!anyNA(br_iso$label))

p_Husage <- ggplot(frac, aes(lineage, pct)) +
  geom_col(data = frac_sum, aes(lineage, mean, fill = iso), inherit.aes = FALSE, position = position_dodge(width = 0.7),
           width = 0.65, alpha = 0.35, colour = OUTLINE, linewidth = LW) +
  geom_errorbar(data = frac_sum, aes(lineage, ymin = lo, ymax = hi, group = iso), inherit.aes = FALSE,
                position = position_dodge(width = 0.7), width = 0.22, linewidth = 0.35) +
  geom_point(aes(colour = iso, fill = iso),
             position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.7, seed = 1), size = 0.8, stroke = 0) +
  bracket(br_iso, tick = 3) +
  scale_fill_manual(values = iso_cols, breaks = iso_breaks, labels = iso_labels_it) +
  scale_colour_manual(values = iso_cols, breaks = iso_breaks, labels = iso_labels_it) +
  scale_x_discrete(labels = np_dl_labels) +
  scale_y_continuous(limits = c(0, max(br_iso$y) + 24), expand = c(0, 0), breaks = seq(0, 100, 50),
                     labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "Isoform usage", title = hd("Isoform level: usage")) +
  h_theme +
  theme(legend.position = "top", legend.justification = "left", legend.key.size = unit(2.2, "mm"),
        legend.text = element_text(size = BASE_SIZE - 1), legend.margin = margin(-2, 0, -6, -20))

# isoform level in cells: 3-month UMAP (as Fig 1), log-normalised expression, shared colour scale
# capped at the 90th percentile of non-zero values (f2v2_11_cache_ergic3_umap.R)
um <- fread(file.path(OUT_DIR_F2V2, "f2v2_ergic3_umap_3month.csv"))
um_max <- unname(quantile(unlist(um[, ERGIC3_TX, with = FALSE])[unlist(um[, ERGIC3_TX, with = FALSE]) > 0], 0.9))
numbers$ergic3_umap <- data.table(cells = nrow(um), colour_cap = um_max,
                                  pct_cells_skip = 100 * mean(um[[ERGIC3_TX[["skip"]]]] > 0),
                                  pct_cells_incl = 100 * mean(um[[ERGIC3_TX[["incl"]]]] > 0))
umap_panel <- function(k, title) {
  d <- um[, .(UMAP1, UMAP2, e = get(ERGIC3_TX[[k]]))][order(e)]
  col <- iso_cols[[if (k == "incl") "Includes microexon" else "Skips microexon"]]
  # small UMAP 1 / UMAP 2 arrows at the lower left (as the Fig 1 UMAPs)
  xr <- range(d$UMAP1); yr <- range(d$UMAP2)
  ax <- xr[1] - 0.06 * diff(xr); ay <- yr[1] - 0.06 * diff(yr); al <- 0.22 * min(diff(xr), diff(yr))
  ggplot(d, aes(UMAP1, UMAP2, colour = e)) +
    geom_point(size = 0.4, stroke = 0) +
    annotate("segment", x = ax, xend = ax + al, y = ay, yend = ay, linewidth = 0.3,
             arrow = arrow(length = unit(0.8, "mm"), type = "closed")) +
    annotate("segment", x = ax, xend = ax, y = ay, yend = ay + al, linewidth = 0.3,
             arrow = arrow(length = unit(0.8, "mm"), type = "closed")) +
    annotate("text", x = ax + 0.03 * diff(xr), y = ay - 0.03 * diff(yr), label = "UMAP 1", hjust = 0, vjust = 1,
             size = (BASE_SIZE - 2) / .pt, family = BASE_FAMILY) +
    annotate("text", x = ax - 0.03 * diff(xr), y = ay + 0.03 * diff(yr), label = "UMAP 2", angle = 90, hjust = 0, vjust = 0,
             size = (BASE_SIZE - 2) / .pt, family = BASE_FAMILY) +
    scale_colour_gradient(low = "grey88", high = col, limits = c(0, um_max), oob = scales::squish,
                          breaks = c(0, floor(um_max * 10) / 10), name = "Expr.") +
    guides(colour = guide_colourbar(theme = theme(legend.key.height = unit(6, "mm"), legend.key.width = unit(1.5, "mm")))) +
    coord_fixed(clip = "off") +
    labs(title = title) +
    theme_void(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
    theme(plot.title = element_text(size = BASE_SIZE - 1, face = "bold", hjust = 0, colour = col),
          legend.position = "right", legend.title = element_text(size = BASE_SIZE - 1.5),
          legend.text = element_text(size = BASE_SIZE - 1.5),
          legend.key.height = unit(5, "mm"), legend.key.width = unit(1.5, "mm"),
          legend.margin = margin(0, 0, 0, 2), plot.margin = margin(2, 2, 6, 6))
}
p_Humap <- wrap_elements(full = umap_panel("skip", expression(bolditalic("ERGIC3-202"))) / umap_panel("incl", expression(bolditalic("ERGIC3-203"))) +
  plot_annotation(subtitle = hd("Isoform expression, 3-month organoids"),
                  theme = theme(plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30", family = BASE_FAMILY))))

# =============================================================================
# assemble (180 mm wide)
# =============================================================================
tag_theme <- theme(plot.tag = element_text(size = 10, face = "bold", family = BASE_FAMILY),
                   plot.tag.position = c(0, 1))
row <- function(...) wrap_elements(full = wrap_plots(...) & tag_theme)
# spacers either side of the H bottom row; the UMAP column is height-limited, so its plots leave slack to the
# right inside their own column, and the left spacer is the larger one to centre the group under the IsoViz image
# G | H widths; bare figure: G wider so its square reaches the bottom of H
G_H_W <- if (HEADINGS) c(0.68, 1.32) else { g <- as.numeric(Sys.getenv("F2_G_W", "0.8")); c(g, 2 - g) }
H_SIDE <- c(as.numeric(Sys.getenv("F2_H_LEFT", "0.25")), as.numeric(Sys.getenv("F2_H_RIGHT", "0")))
# bottom: gene and usage bars stacked in a narrow column beside the two stacked UMAPs
# the UMAPs are height-limited: their column is sized to fit them and spare width goes to the right edge
p_H <- wrap_elements(full = p_H1 & tag_theme) /
  ((plot_spacer() | (p_Hgene / p_Husage) | p_Humap | plot_spacer()) + plot_layout(widths = c(H_SIDE[1], 0.5, 0.85, H_SIDE[2]))) +
  plot_layout(heights = c(1.65, 2))
fig <- wrap_plots(
  row(p_A_full, p_B, p_C, widths = c(1, 1.5, 0.85)),
  row(p_D1, p_D2, widths = c(1, 1.1)),
  row(wrap_elements(full = p_markers & tag_theme), wrap_elements(full = p_layers & tag_theme), widths = c(0.72, 1.28)),
  row(wrap_elements(full = p_scatter & tag_theme), wrap_elements(full = p_H & tag_theme), widths = G_H_W),
  ncol = 1, heights = c(0.8, 0.62, 1.25, 1.65)
)

sfx <- paste0(if (ISOFORM_SET == "all") "" else "_expressed_only", if (HEADINGS) "_headings" else "")
sfx <- paste0(sfx, if (DTU_DONE) "" else "_PREVIEW")
if (!DTU_DONE) fig <- fig + plot_annotation(title = "PREVIEW: DTUrtle (job 36550408) not finished - F has no DTU layer, H usage brackets pending",
  theme = theme(plot.title = element_text(size = 7, colour = "#B2182B", face = "bold", family = BASE_FAMILY)))
out_pdf <- file.path(OUT_DIR_F2B, paste0("Figure2_broad_v2", sfx, ".pdf"))
ggsave(out_pdf, fig, width = 180, height = 263, units = "mm", device = cairo_pdf)
fig_ad <- wrap_plots(
  row(p_A_full, p_B, p_C, widths = c(1, 1.5, 0.85)),
  row(p_D1, p_D2, widths = c(1, 1.1)),
  ncol = 1, heights = c(0.8, 0.75)
)
if (FALSE) ggsave(file.path(OUT_DIR_F2V2, paste0("Figure2_v2_AD", sfx, ".pdf")), fig_ad,   # A-D unchanged: see ../fig2_v2
       width = 180, height = 92, units = "mm", device = cairo_pdf)
out_num <- file.path(OUT_DIR_F2B, paste0("Figure2_broad_v2_numbers", sfx, ".txt"))

sink(out_num)
cat(sprintf("A: detected = >= %d reads in >= %d cells\nB-D feature set: %s\n\n",
            DETECT_MIN_COUNTS, DETECT_MIN_CELLS,
            if (ISOFORM_SET == "all") "all quantified features" else "detected features only"))
for (n in names(numbers)) { cat("==", n, "\n"); print(numbers[[n]]); cat("\n") }
sink()
message("written: ", out_pdf)
