#!/usr/bin/env Rscript
# =============================================================================
# Fig 5 panels C-D (v17, 2026-10-29): C = scDRS bubbles (where and when), D = r for
# every pair + BD vs MDD and SCZ vs ASD scatters (y = x, bold quadrant labels). Code sections are still named by their earlier letters
# ("compare panel (E since v15)"). Usage examples and lineage modules are built but not placed. v14: E and F out of the figure for now, C full
# width with the key below, D = SCZ vs BD and SCZ vs ASD scatters + r for every pair. History: v8 had C = level heatmap (rw47), D = disorder-pair differences, E = modules; v9 replaced D
# with our two-disorder scDRS scatter (BD vs ASD), then a bubble grid on C's rows. v10: the heatmap showed the same thing (per disorder
# r 0.75-0.86 with scDRS z over the 17 cell types; between-disorder r triangles agree at r 0.97), so it moved to the supplement, the
# bubbles became C and the
# how-alike triangle became D. v11: bubble size = cell number, colour = z; E = a usage plot
# of a few risk isoforms whose expression and/or usage is highest in the target cell type;
# modules move to F. Old scripts: old_v3/build_fig5_panel_CDE_v9_variants_2026-10-29.R (scatter / broad lineages / grid).
#   C  where and when, per disorder: scDRS association z (rw38 WEIGHTED=1: isoforms weighted by genetic evidence, 1,000 control sets
#      matched on mean and variance) in the 17 cell types and 3 ages; colour = z, size = cells in the group, outline = nominal MC P < 0.05
#      (FDR: BH per grouping, as rw38b; none passes)
#   D  how the disorders compare: C's scDRS z of SCZ against BD and against ASD, one dot per cell type, Pearson r; + r for every pair
#      (v14; v13 SCZ vs ASD only, old_v3/*_v13_scatterE*; v12 every pair's r against two random matched lists, rw49, old_v3/*_v12_nullrange*;
#      v11 the r triangle, old_v3/*_v11_triangle*)
#   E  one risk isoform per disorder, up in that disorder's top scDRS cell type in C. Candidates: usage varies between cell types (rw43
#      quasibinomial GLM on organoid pseudobulks, FDR < 0.05) and is measurable in >= 10 of the 17 cell types. Tiers, best first:
#      1 usage and expression (rw30 top cell type) both highest there; 2 usage highest there; 3 expression highest there with usage above
#      the median of the other cell types. Within a tier, the largest usage gap (target minus median of the other cell types). Drawn under
#      C on the same columns: bars = mean usage over organoids (isoform / gene reads, gene >= 20 reads, >= 2 organoids), dots = organoids;
#      ages use all of an organoid's pseudobulks.
#   F  which Fig 3 lineage modules, early or late: % of each list's changing isoforms in each module, modules ordered early -> late within
#      each lineage (rw48); n = isoforms changing along that lineage; All isoforms = every isoform tested by tradeSeq
#   Supplement: the v8 level heatmap (rw47: each list's level vs its own average, minus the same for all isoforms), with its agreement with C.
# Outputs (analysis/figures/fig5/): fig5_panel_C_where_when.pdf (180 x 70), fig5_panel_D_compare.pdf (180 x 80),
#   fig5_panel_usage_examples.pdf and fig5_panel_lineage_modules.pdf (not in the figure for now),
#   fig5_supp_level_heatmap.pdf; output/risk_where_expressed/fig5_scdrs_vs_level_agreement.csv, fig5_E_usage_examples.csv.
#   Letters are drawn inside the panels.
# Run from the project root after rw38 (WEIGHTED=1), rw30, rw43, rw47 and rw48 (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- getwd(); RW <- file.path(ROOT, "output/risk_where_expressed"); FIG <- file.path(ROOT, "analysis/figures/fig5")
source(file.path(ROOT, "analysis/figures/fig5/fig5_style.R"))   # defines S (draw scale), DIS
GTF <- "data/ref_files/gencode.v47.annotation.gtf"
# groups follow the Seurat `lineage` column: Progenitors = aRG (cycling), aRG
# (+ cortical hem, "Other" in the metadata, kept here rather than as a one-column group); Neural progenitors = oRG, IPs, neuronal progenitors
# 2026-12-18: "Progenitors neurons" (*PN) is displayed "Projection neurons" and so moves from the neural
# progenitors to the neurons, after DL PNs; everything else as v31
CT_ORDER <- c("aRG (cycling)", "aRG", "CH", "oRG", "IPs", "Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs", "Progenitors neurons",
              "CFuPNs", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN", "oRG/Astroglia", "Astroglia", "Oligo progenitors")
CT_LAB <- c("aRG (cycling)" = "aRG (cycling)", "aRG" = "aRG", "oRG" = "oRG", "IPs" = "IPs", "Progenitors neurons" = "Projection neurons",
            "CH" = "Cortical hem", "Preplate/Subplate Neurons" = "Preplate/subplate", "Newborn DL PNs" = "Newborn DL PNs",
            "DL PNs" = "DL PNs", "CFuPNs" = "CFuPNs", "Newborn CPNs" = "Newborn CPNs", "CPNs" = "CPNs", "IN progenitors" = "IN progenitors",
            "Immature IN" = "Immature IN", "oRG/Astroglia" = "oRG/astroglia", "Astroglia" = "Astroglia", "Oligo progenitors" = "OPC",
            one_month = "1 month", three_month = "3 months", six_month = "6 months")
ROWS <- c(CT_ORDER, "one_month", "three_month", "six_month")
ROW_GRP <- setNames(c(rep("Progenitors", 3), rep("Neural\nprogenitors", 2), rep("Neurons", 9), rep("Glia", 3), rep("Age", 3)), ROWS)
GRP_LV <- c("Progenitors", "Neural\nprogenitors", "Neurons", "Glia", "Age")   # two lines: three narrow columns
# FIG5_CDE_GROUPS (2026-12-18): "broad" (default) = the 17 cell types that make up the 9 revised broad groups
# (code/broad_celltype_groups.R),
# boxed, barred and coloured by broad group in C and coloured by broad group in E; "old" = the v31/v32 groups above (and the usage-example,
# level-heatmap and module panels that follow). Cortical hem is not in a broad group and drops out; newborn CFuPNs (missing before) come in.
CDE_GROUPS <- Sys.getenv("FIG5_CDE_GROUPS", "broad"); stopifnot(CDE_GROUPS %in% c("broad", "old"))
if (CDE_GROUPS == "broad") {
  source(file.path(ROOT, "code/broad_celltype_groups.R"))
  CT_ORDER <- c("aRG (cycling)", "aRG", "oRG", "IPs", "Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs", "Newborn CFuPNs", "CFuPNs",
                "Progenitors neurons", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN", "oRG/Astroglia", "Astroglia", "Oligo progenitors")
  stopifnot(setequal(CT_ORDER, names(BROAD_MAP)), !is.unsorted(match(BROAD_MAP[CT_ORDER], BROAD_ORDER)))
  CT_LAB <- c(CT_LAB, "Newborn CFuPNs" = "Newborn CFuPNs")
  ROWS <- c(CT_ORDER, "one_month", "three_month", "six_month")
  BHEAD <- c(aRG = "aRG", oRG = "oRG", IP = "IP", Preplate = "Pre-\nplate", DL_PN = "Deep-layer\nPNs", UL_PN = "Upper-layer\nPNs",
             IN = "Inter-\nneurons", Astroglia = "Astro-\nglia", OPC = "OPC")
  ROW_GRP <- setNames(c(unname(BHEAD[BROAD_MAP[CT_ORDER]]), rep("Age", 3)), ROWS)
  GRP_LV <- c(unname(BHEAD[BROAD_ORDER]), "Age")
}
REF <- "All isoforms"; CAP_LEVEL <- 8; ZCAP <- 3
MIN_GENE_READS <- 20; MIN_ORG <- 2; MIN_CT_MEAS <- 10   # usage rules as rw43
SPLIT <- as.numeric(Sys.getenv("FIG5_C_SPLIT", "2"))     # C : D width ratio (also E : its note)
NOHEAD <- Sys.getenv("FIG5_NO_HEAD", "1") == "1"   # 2026-11-02 (legend carries them)
# v31c (2026-11-06): panel letters drawn here (C, D, E) use the
# assembly's letter font = LaTeX helvet (URW Nimbus Sans Bold, as Fig 3's letters) at 10 pt x 0.95 ([scaled] option) = 9.5 pt.
TAG_FONT <- Sys.getenv("FIG5_TAG_FONT", "Nimbus Sans"); TAG_PT <- as.numeric(Sys.getenv("FIG5_TAG_PT", "9.5"))
CAPS <- Sys.getenv("FIG5_PANEL_CAPTIONS", "0") == "1"   # captions go in the figure legend, not on the panels
num <- function(v) sub("^-", "−", sprintf("%.2f", v))
theme_heat <- theme_f5() + theme(axis.line = element_blank(), axis.ticks = element_blank(), plot.title = element_text(hjust = 0),
                                 axis.text.x = element_text(colour = INK, face = "bold", size = BASE - 1 * S),
                                 axis.text.y = element_text(colour = INK, size = BASE - 1 * S),
                                 strip.text.x = element_text(size = BASE - 1 * S, colour = MUTED, face = "plain"),
                                 strip.text.y = element_text(angle = 270, size = BASE - 0.5 * S, face = "bold"),
                                 panel.spacing.y = unit(0.8 * S, "mm"), panel.spacing.x = unit(1.2 * S, "mm"),
                                 legend.position = "bottom", legend.title = element_text(size = BASE - 0.5 * S), legend.key.width = unit(5 * S, "mm"),
                                 legend.key.height = unit(1.5 * S, "mm"),
                                 plot.caption = element_text(size = BASE - 1.2 * S, colour = MUTED, hjust = 0, family = FONT, lineheight = 0.95),
                                 plot.tag = element_text(size = TAG_PT * S, face = "bold", family = TAG_FONT))
note_grob <- function(txt, width) grid::textGrob(paste(strwrap(txt, width = width), collapse = "\n"), x = 0.04, y = 0.98, hjust = 0, vjust = 1,
                                                 gp = grid::gpar(fontsize = BASE - 1.2 * S, col = MUTED, fontfamily = FONT, lineheight = 0.95))

# ---- scDRS (C, D) ----
SCDRS_RUN <- Sys.getenv("SCDRS_RUN", "weighted_ctrl10000")   # 2026-11-02: 10,000 control sets; "weighted" = the 1,000-control run
# FIG5_SCDRS_FILE (2026-12-18): the
# Walker-free scores (scdrs_v2: SCZ rescored without Walker 2019, the other four unchanged; group step rerun by cell type)
R <- fread(Sys.getenv("FIG5_SCDRS_FILE", file.path(RW, file.path("scdrs", SCDRS_RUN, "scdrs_group_results.csv"))))
sd <- R[grouping == "celltype" & group %in% CT_ORDER & set %in% DIS]; st <- R[grouping == "time_point" & group %in% ROWS & set %in% DIS]
stopifnot(nrow(sd) == length(DIS) * length(CT_ORDER), nrow(st) == length(DIS) * 3)
sd[, fdr := p.adjust(assoc_mcp, "BH")]; st[, fdr := p.adjust(assoc_mcp, "BH")]   # BH per grouping, as rw38b
ga <- rbind(sd, st)[, `:=`(y = factor(set, levels = rev(DIS)), x = factor(group, levels = ROWS, labels = CT_LAB[ROWS]),
                           grp = factor(ROW_GRP[group], levels = GRP_LV), zc = pmax(pmin(assoc_mcz, ZCAP), -ZCAP), nom = assoc_mcp < 0.05)]
zr <- cor(as.matrix(dcast(sd, group ~ set, value.var = "assoc_mcz")[, ..DIS]))
n_iso <- unique(sd[, .(set, n_isoforms)])[match(DIS, set)]
cat(sprintf("C: min FDR cell types %.2f, ages %.2f; nominal %d of %d; cells per group %d-%d; r between disorders %.2f to %.2f\n",
            min(sd$fdr), min(st$fdr), sum(ga$nom), nrow(ga), min(ga$n_cell), max(ga$n_cell), min(zr[upper.tri(zr)]), max(zr[upper.tri(zr)])))

# ---- level heatmap (supplement) + its agreement with scDRS ----
pr <- fread(file.path(RW, "rw47_profiles.csv"))
stopifnot(setequal(unique(pr$set), c(DIS, REF)), CDE_GROUPS == "broad" || setequal(unique(pr$group), ROWS))   # rw47 has the old 17
pe_rng <- pr[set %in% DIS, range(pct_expressed)]
pr <- merge(pr[set %in% DIS], pr[set == REF, .(group, ref_pct = rel_pct)], by = "group")[, dev := rel_pct - ref_pct]
ag <- merge(pr[group %in% CT_ORDER, .(set, group, dev, rel_pct)], sd[, .(set, group, z = assoc_mcz)], by = c("set", "group"))
agree <- ag[, .(r_level_vs_scdrs = cor(dev, z), rho = cor(dev, z, method = "spearman"), r_raw_level_vs_scdrs = cor(rel_pct, z),
                top_level = group[which.max(dev)], top_scdrs = group[which.max(z)]), by = set][match(DIS, set)]
rl <- cor(as.matrix(dcast(ag, group ~ set, value.var = "dev")[, ..DIS])); ut <- upper.tri(rl)
tri_agree <- cor(rl[ut], zr[ut])
fwrite(agree[, triangle_agreement_r := tri_agree], file.path(RW, "fig5_scdrs_vs_level_agreement.csv"))
cat(sprintf("level vs scDRS, per disorder r %.2f-%.2f (raw level %.2f-%.2f); between-disorder triangles r %.2f\n",
            min(agree$r_level_vs_scdrs), max(agree$r_level_vs_scdrs), min(agree$r_raw_level_vs_scdrs), max(agree$r_raw_level_vs_scdrs), tri_agree))

# ---- C ----
# v14: keys under C
# (z bar, cells, outline), a first column with the number of isoforms scored per disorder, and a coloured bar over each group in the
# colours D uses for its dots.
GRP_COL <- c("Progenitors" = "#00A6FF", "Neural\nprogenitors" = "#00BFC4", "Neurons" = "#C79800", "Glia" = "#00BD5C")   # Fig 2 lineage colours
if (CDE_GROUPS == "broad") GRP_COL <- setNames(unname(BROAD_COLS[BROAD_ORDER]), BHEAD[BROAD_ORDER])   # the 9 broad-group colours (Fig 2, 5G)
N_COL <- "Risk\nisoforms"; N_X <- c(" ", "  ")                         # two blank columns so the header fits; text centred between them
gc <- copy(ga)[, `:=`(grp = factor(as.character(grp), levels = c(N_COL, GRP_LV)), x = factor(as.character(x), levels = c(N_X, CT_LAB[ROWS])))]
nc <- n_iso[, .(y = factor(set, levels = rev(DIS)), x = factor(N_X[1], levels = levels(gc$x)), grp = factor(N_COL, levels = levels(gc$grp)),
                lab = format(n_isoforms, big.mark = ",", trim = TRUE))]
nb <- nc[1:2][, x := factor(N_X, levels = levels(gc$x))]
DROP_N <- Sys.getenv("FIG5_C_NCOL", "0") != "1"   # 2026-10-30; FIG5_C_NCOL=1 restores it
if (DROP_N) gc <- copy(ga)[, `:=`(grp = factor(as.character(grp), levels = GRP_LV), x = factor(as.character(x), levels = CT_LAB[ROWS]))]
bars <- data.table(grp = factor(GRP_LV, levels = levels(gc$grp)), col = c(GRP_COL, Age = "#BDBDBD")[GRP_LV])
cap_c <- paste(strwrap(sprintf(paste(
  "scDRS association z of each disorder's risk isoforms in the 17 cell types and 3 ages (isoforms weighted by genetic evidence;",
  "1,000 control isoform sets matched on mean and variance). %s (min FDR %.2f cell types, %.2f ages). Every list has %.0f-%.0f%% of its",
  "isoforms expressed (≥ 1 CPM) in each cell type and age. Risk isoforms: number scored."),
  if (min(c(sd$fdr, st$fdr)) < 0.05) "Some values pass FDR" else "No value passes FDR", min(sd$fdr), min(st$fdr), pe_rng[1], pe_rng[2]),
  width = 130), collapse = "\n")
pC <- ggplot(gc, aes(x, y)) +
  geom_rect(data = bars, aes(xmin = -Inf, xmax = Inf), ymin = 5.72, ymax = 5.9, fill = bars$col, inherit.aes = FALSE) +
  (if (!DROP_N) geom_blank(data = nb)) +
  geom_point(aes(size = n_cell, fill = zc, colour = nom, stroke = ifelse(nom, 0.45 * S, 0.12 * S)), shape = 21) +
  (if (!DROP_N) geom_text(data = nc, aes(label = lab), size = TXT(5), family = FONT, colour = INK, nudge_x = 0.5)) +
  scale_colour_manual(values = c(`FALSE` = "white", `TRUE` = INK), breaks = "TRUE", labels = "nominal P < 0.05", name = "Outline") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-ZCAP, ZCAP), breaks = c(-ZCAP, 0, ZCAP),
                       labels = c(sprintf("≤ −%d", ZCAP), "0", sprintf("≥ +%d", ZCAP)), name = "scDRS z") +
  scale_size(trans = "log10", range = c(0.9 * S, 4.6 * S), limits = c(50, 5000), breaks = c(100, 300, 1000, 3000),
             labels = c("100", "300", "1,000", "3,000"), name = "Cells") +
  scale_y_discrete(limits = rev(DIS), expand = expansion(add = c(0.6, 1.05))) +
  facet_grid(. ~ grp, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL, tag = "C", title = if (NOHEAD) NULL else "Where and when are they expressed?", caption = if (CAPS) cap_c) +
  theme_heat + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "plain", size = BASE - 1 * S, colour = INK),
                     axis.text.y = element_text(face = "bold", size = BASE - 0.5 * S),
                     strip.text.x = element_text(size = BASE - 0.5 * S, face = "bold", colour = INK, vjust = 0, lineheight = 0.95),
                     panel.grid.major = element_line(colour = "grey92", linewidth = 0.25 * S),
                     panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3 * S),   # Fig 1F style
                     panel.spacing.x = unit(1.2 * S, "mm"),
                     legend.position = "bottom", legend.box = "horizontal", legend.direction = "horizontal",
                     legend.title.position = "top", legend.title = element_text(size = BASE - 0.5 * S, face = "bold"),
                     legend.text = element_text(size = BASE - 1 * S), legend.spacing.x = unit(6 * S, "mm"),
                     legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(t = -1 * S),
                     plot.title = element_text(hjust = 0, margin = margin(b = 2 * S))) +
  guides(fill = guide_colourbar(order = 1, theme = theme(legend.key.width = unit(14 * S, "mm"), legend.key.height = unit(1.8 * S, "mm"))),
         size = guide_legend(order = 2, nrow = 1, override.aes = list(fill = "grey60", colour = "white"),
                             theme = theme(legend.key.spacing.x = unit(0.8 * S, "mm"))),
         colour = guide_legend(order = 3, override.aes = list(size = 2.8 * S, fill = "grey85", stroke = 0.45 * S)))

# ---- compare panel (E since v15; was D) ----
# v13: the bubbles' own
# numbers, one disorder's z against another's, one dot per cell type, Pearson r; no random lists (v12, rw49, old_v3/*_v12_nullrange*).
# v14: two labelled scatters + r for every pair (old_v3/*_v14_scatters*). v15: triangle (blue-white-red, the scale of the bubbles) with the
# drawn pairs boxed, then one plot per pair,
# lollipops by default (FIG5_E_STYLE=scatter for scatters). Pairs: FIG5_E_PAIRS (default SCZ:ASD,MDD:ADHD), drawn from most to least alike.
# Same r from plain expression level (rw47, risk minus all isoforms) and from ranks (Spearman), printed in the log for the text.
E_STYLE <- Sys.getenv("FIG5_E_STYLE", "scatter"); stopifnot(E_STYLE %in% c("lollipop", "scatter"))
# v16: BD-MDD (r 0.61, most alike) and SCZ-ASD
# (r -0.75, most opposite); FIG5_E_PAIRS to swap
PAIRS <- lapply(strsplit(strsplit(Sys.getenv("FIG5_E_PAIRS", "BD:MDD,SCZ:ASD"), ",")[[1]], ":"), trimws)
# v29 (2026-11-05): no outline on
# the triangle tiles of the drawn pairs (FIG5_D_BOX=1 restores it); scatter text x FIG5_D_TEXT (default 1.25), dots FIG5_D_PT (default 2.9,
# was 2.1), and triangle : scatters width FIG5_D_WIDTHS (default "1.7,3.3", was "2,3"). Build v29 with FIG5_D_H=70.
# v30b (2026-11-06):
# defaults now text x1.45 (was 1.25), triangle : scatters 1.3 : 3.7 (was 1.7 : 3.3), triangle's r key 11 mm (was 16); build with FIG5_D_H=73.
D_BOX <- Sys.getenv("FIG5_D_BOX", "0") == "1"; DK <- as.numeric(Sys.getenv("FIG5_D_TEXT", "1.45")); D_PT <- as.numeric(Sys.getenv("FIG5_D_PT", "2.9"))
D_WIDTHS <- as.numeric(strsplit(Sys.getenv("FIG5_D_WIDTHS", "1.3,3.7"), ",")[[1]]); stopifnot(length(D_WIDTHS) == 2)
TRI_KEY_W <- as.numeric(Sys.getenv("FIG5_D_TRIKEY", "11"))
# v30c (2026-11-06): FIG5_D_ALIGN=1 puts the triangle and the
# two scatters in ONE patchwork row, so all three panels share top and bottom edges. The triangle keeps square tiles: its panel is
# FIG5_D_TRI x a scatter's width and as tall as a scatter, tiles sit at the bottom, column names are drawn just above the top row.
# "clean and ordered": default TRI_REL = 1 = three equal squares sharing top and bottom edges (0.75 = smaller triangle, bottom-aligned
# only). Build with FIG5_D_H=69.
# v31 (2026-11-06): D = triangle alone (FIG5_D_TRI = 0.62 x a scatter's width, tiles TOP-aligned with the scatters, empty space below),
# spacer FIG5_D_DEGAP, E = the two scatters (tag "E" on the first) with the room the triangle gave up; labels pulled close.
ALIGN <- Sys.getenv("FIG5_D_ALIGN", "1") == "1"; TRI_REL <- as.numeric(Sys.getenv("FIG5_D_TRI", "0.62"))
DE_GAP <- as.numeric(Sys.getenv("FIG5_D_DEGAP", "0.14")); TRI_LB <- 0.55   # label band above the tiles, in tile units
REPEL_SEED <- as.integer(Sys.getenv("FIG5_D_SEED", "3"))
REP_F <- as.numeric(Sys.getenv("FIG5_D_RFORCE", "3")); REP_PULL <- as.numeric(Sys.getenv("FIG5_D_RPULL", "1.2"))   # v31: was 6 / 0.4 (long lines)
REP_BOX <- as.numeric(Sys.getenv("FIG5_D_RBOX", "0.22"))                                                         # was 0.28
DLAB <- as.numeric(Sys.getenv("FIG5_D_LAB", "1.3"))   # cell-type labels (axes stay x DK)
stopifnot(all(lengths(PAIRS) == 2), all(unlist(PAIRS) %in% DIS))
zw <- dcast(sd, group ~ set, value.var = "assoc_mcz")[match(CT_ORDER, group)]
lv <- dcast(ag, group ~ set, value.var = "dev")[match(CT_ORDER, group)]   # rw47 level, risk minus all isoforms (supplement heatmap)
stopifnot(identical(zw$group, CT_ORDER), CDE_GROUPS == "broad" || identical(lv$group, CT_ORDER))   # level r is only printed
chk <- rbindlist(combn(DIS, 2, simplify = FALSE, FUN = function(q) data.table(
  pair = paste(q, collapse = "-"), r = cor(zw[[q[1]]], zw[[q[2]]]), spearman = cor(zw[[q[1]]], zw[[q[2]]], method = "spearman"),
  r_plain_level = cor(lv[[q[1]]], lv[[q[2]]]))))
cat("E: r of scDRS z between disorders over the 17 cell types, with Spearman and the plain-level r:\n")
print(chk[order(-r)][, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
r_of <- function(q) cor(zw[[q[1]]], zw[[q[2]]])
PAIRS <- PAIRS[order(-vapply(PAIRS, r_of, 0))]                            # most alike first
SIM_R <- 0.5                                                               # wording of the pair titles only
kind_of <- function(r) if (r >= SIM_R) "Similar profiles" else if (r <= -SIM_R) "Opposite profiles" else "No clear relation"
zd <- as.matrix(zw[, unique(unlist(PAIRS)), with = FALSE])
stopifnot(min(zd) > -2.3)                                                  # nothing near the lower edge
lim_d <- c(-2.5, max(3.1, ceiling((max(zd) + 0.15) * 10) / 10))   # axis from -2.5; tops of 2.9 keep it just above
axis_z <- function(v) sub("^-", "−", v)
theme_d <- theme_f5() + theme(plot.title = element_text(hjust = 0.5, size = BASE + 0.5 * S), plot.title.position = "panel",
                              plot.subtitle = element_text(size = BASE - 0.5 * S, colour = MUTED, hjust = 0.5, lineheight = 0.95,
                                                           margin = margin(b = 1 * S)),
                              plot.tag = element_text(size = TAG_PT * S, face = "bold", family = TAG_FONT),
                              axis.title = element_text(size = BASE - 0.5 * S, face = "bold"), axis.text = element_text(size = BASE - 1 * S),
                              plot.margin = margin(t = 1 * S, r = 3 * S, b = 1 * S, l = 3 * S))
pair_titles <- function(q) { r <- r_of(q); if (NOHEAD) return(list(title = NULL, subtitle = NULL))
  list(title = sprintf("%s vs %s", q[1], q[2]), subtitle = sprintf("%s (r = %s)", kind_of(r), num(r))) }

scatter_pair <- function(dx, dy) {
  dd <- zw[, .(group, x = get(dx), y = get(dy))][, `:=`(grp = factor(ROW_GRP[group], levels = names(GRP_COL)), lab = CT_LAB[group])]
  tt <- pair_titles(c(dx, dy))
  # reading aid: the meaning
  # of each quadrant in bold, no shading or colour. Order: top-right, top-left, bottom-left, bottom-right.
  mix <- function(cols, w = 1) { m <- rowMeans(col2rgb(cols)); rgb(t((1 - w) * 255 + w * m), maxColorValue = 255) }
  dark <- function(col, f = 0.7) rgb(t(col2rgb(col) * f), maxColorValue = 255)
  E <- 0.12
  # v30 (2026-11-06): each label centred left-right within its quadrant
  # (x = half-way between the axis and the plot edge); r centred under "Higher in both". FIG5_D_QCENTRE=0 = the old axis-hugging labels.
  QC <- Sys.getenv("FIG5_D_QCENTRE", "1") == "1"
  qx <- if (QC) c(lim_d[2], lim_d[1], lim_d[1], lim_d[2]) / 2 else c(E, -E, -E, E)
  qd <- data.table(x = qx, y = c(lim_d[2] - E, lim_d[2] - E, lim_d[1] + E, lim_d[1] + E), h = if (QC) rep(0.5, 4) else c(0, 1, 1, 0), v = c(1, 1, 0, 0),
                   lab = c("Higher in both", sprintf("Higher in %s", dy), "Lower in both", sprintf("Higher in %s", dx)),   # v29: no "only"
                   col = rep(INK, 4))
  ggplot(dd, aes(x, y)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25 * S) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.25 * S) +
    geom_text(data = qd, aes(x, y, label = lab), hjust = qd$h, vjust = qd$v, colour = qd$col, size = TXT(4.8 * min(DK, 1.1)), family = FONT,
              fontface = "bold", inherit.aes = FALSE) +
    geom_abline(slope = 1, intercept = 0, colour = "grey50", linewidth = 0.35 * S, linetype = "22") +   # y = x, same score in both
    (if (NOHEAD) annotate("text", x = qx[1], y = lim_d[2] - 0.62 * DK, label = sprintf("r = %s", num(r_of(c(dx, dy)))), hjust = qd$h[1], vjust = 1,
                          size = TXT(4.8 * DK), family = FONT, colour = INK)) +   # r moved here from the dropped subtitle
    annotate("text", x = lim_d[2] - 0.08, y = lim_d[2] - 0.32, label = "same z", angle = 45, hjust = 1, vjust = 0, size = TXT(4.4 * DK),
             family = FONT, colour = "grey45", fontface = "italic") +
    geom_point(aes(fill = grp), shape = 21, colour = "white", stroke = 0.25 * S, size = D_PT * S) +
    # v30c ("clean and ordered"): ggrepel stops at max.time (default 0.5 s) long before max.iter -> overlaps; give it time + more padding
    ggrepel::geom_text_repel(aes(label = lab), size = TXT(4.2 * DLAB), family = FONT, colour = INK, seed = REPEL_SEED, max.overlaps = Inf,
                             force = REP_F, force_pull = REP_PULL, box.padding = REP_BOX * S, point.padding = 0.3 * S * D_PT / 2.1,
                             min.segment.length = unit(1.4 * S, "mm"), segment.size = 0.12 * S, segment.colour = "grey55", max.iter = 1e6,
                             max.time = 10) +
    scale_fill_manual(values = GRP_COL, labels = function(v) sub("\n", " ", gsub("-\n", "", v)), name = NULL, drop = FALSE) +
    scale_x_continuous(breaks = -2:3, labels = axis_z) + scale_y_continuous(breaks = -2:3, labels = axis_z) +
    coord_cartesian(xlim = lim_d, ylim = lim_d, expand = FALSE) +
    # v30 (2026-11-06): a score, not "enrichment" - most points are not significant and half are negative
    labs(x = sprintf("%s risk score (scDRS z)", dx), y = sprintf("%s risk score (scDRS z)", dy), title = tt$title, subtitle = tt$subtitle) +
    guides(fill = guide_legend(nrow = if (CDE_GROUPS == "broad") 2 else 1, byrow = TRUE, override.aes = list(size = D_PT * S))) +   # 9 groups: two rows
    theme_d + theme(aspect.ratio = 1, legend.position = "bottom", legend.text = element_text(size = (BASE - 0.5 * S) * DK),
                    axis.title = element_text(size = (BASE - 0.5 * S) * DK, face = "bold"), axis.text = element_text(size = (BASE - 1 * S) * DK))
}
# lollipop: both disorders' z in every cell type, rows in the bubbles' order, a coloured bar per group on the left
rows_e <- data.table(group = CT_ORDER, yi = rev(seq_along(CT_ORDER)))
bands_e <- rows_e[, .(ymin = min(yi) - 0.45, ymax = max(yi) + 0.45), by = .(grp = ROW_GRP[group])]
lolli_pair <- function(dx, dy, show_y = TRUE) {
  tt <- pair_titles(c(dx, dy)); OFF <- 0.19
  dl <- rbind(zw[, .(group, z = get(dx), set = dx)], zw[, .(group, z = get(dy), set = dy)])
  dl <- merge(dl, rows_e, by = "group")[, `:=`(y = yi + fifelse(set == dx, OFF, -OFF), set = factor(set, levels = c(dx, dy)))]
  ggplot(dl) +
    geom_hline(yintercept = rows_e$yi, colour = "grey93", linewidth = 0.25 * S) +
    geom_rect(data = bands_e, aes(ymin = ymin, ymax = ymax), xmin = lim_d[1], xmax = lim_d[1] + 0.13, fill = GRP_COL[bands_e$grp],
              inherit.aes = FALSE) +
    geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3 * S) +
    geom_segment(aes(x = 0, xend = z, y = y, yend = y, colour = set), linewidth = 0.45 * S) +
    geom_point(aes(z, y, colour = set), size = 1.35 * S) +
    scale_colour_manual(values = DISORDER_COLS[c(dx, dy)], name = NULL) +
    scale_y_continuous(breaks = rows_e$yi, labels = if (show_y) CT_LAB[rows_e$group] else NULL) +
    scale_x_continuous(breaks = -2:3, labels = axis_z) +
    coord_cartesian(xlim = lim_d, ylim = c(0.45, length(CT_ORDER) + 0.55), expand = FALSE) +
    labs(x = "scDRS z", y = NULL, title = tt$title, subtitle = tt$subtitle) +
    guides(colour = guide_legend(override.aes = list(size = 1.8 * S, linewidth = 0))) +
    theme_d + theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(b = -1.5 * S),
                    legend.text = element_text(size = BASE - 0.5 * S, face = "bold"), legend.key.spacing.x = unit(2 * S, "mm"),
                    axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = BASE - 1 * S, colour = INK))
}
tri <- as.data.table(as.table(zr))[match(V1, DIS) > match(V2, DIS)]       # lower triangle: row V1, column V2
tri[, `:=`(x = factor(V2, levels = DIS[-length(DIS)]), y = factor(V1, levels = rev(DIS[-1])),
           shown = paste(V2, V1) %in% c(vapply(PAIRS, paste, "", collapse = " "), vapply(PAIRS, function(q) paste(rev(q), collapse = " "), "")))]
stopifnot(nrow(tri) == choose(length(DIS), 2), sum(tri$shown) == length(PAIRS))
pTri <- ggplot(tri, aes(x, y)) +
  geom_tile(aes(fill = N), colour = "white", linewidth = 0.5 * S) +
  (if (D_BOX) geom_tile(data = tri[shown == TRUE], fill = NA, colour = INK, linewidth = 0.5 * S, width = 0.95, height = 0.95)) +
  geom_text(aes(label = num(N), colour = abs(N) > 0.45), size = TXT(5.5), family = FONT, fontface = "bold") +
  scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "white"), guide = "none") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-1, 1),
                       breaks = if (TRI_KEY_W < 14) c(-1, 0, 1) else c(-1, -0.5, 0, 0.5, 1),   # narrow key: ±0.5 labels collide
                       labels = function(v) sub("^-", "−", format(v, trim = TRUE, drop0trailing = TRUE)), name = "Pearson r") +
  scale_x_discrete(position = "top") +
  (if (ALIGN && E_STYLE == "scatter") { NC <- length(DIS) - 1
    # v31b: the block (column names + tiles) centred vertically on the scatter panels;
    # FIG5_D_TRI_TOP=1 = the earlier top-aligned tiles
    xtra <- NC / TRI_REL - NC - TRI_LB; ytop <- NC + 0.5 + TRI_LB + (if (Sys.getenv("FIG5_D_TRI_TOP", "0") == "1") 0 else xtra / 2)
    list(coord_cartesian(xlim = c(0.5, NC + 0.5), ylim = c(ytop - NC / TRI_REL, ytop), expand = FALSE, clip = "off"),
         annotate("text", x = seq_len(NC), y = NC + 0.5 + 0.22, label = DIS[seq_len(NC)], vjust = 0, size = (BASE - 0.5 * S) / .pt,
                  family = FONT, fontface = "bold", colour = INK)) }) +
  labs(x = NULL, y = NULL, tag = "D", title = if (NOHEAD) NULL else "Every pair", subtitle = if (NOHEAD) NULL else "r of scDRS z over the 17 cell types") +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5, direction = "horizontal",
                                theme = theme(legend.key.width = unit(TRI_KEY_W * S, "mm"), legend.key.height = unit(1.6 * S, "mm")))) +
  theme_d + theme(aspect.ratio = if (ALIGN && E_STYLE == "scatter") 1 / TRI_REL else 1,   # aligned: same panel height as a scatter
                  axis.line = element_blank(), axis.ticks = element_blank(),
                  axis.text = element_text(size = BASE - 0.5 * S, face = "bold", colour = INK),
                  legend.position = "inside",                                                  # in the empty upper triangle (BD row)
                  legend.position.inside = if (ALIGN && E_STYLE == "scatter") c(0.66, (length(DIS) - 1.45) / ((length(DIS) - 1) / TRI_REL)) else c(0.74, 0.86),
                  legend.title = element_text(size = BASE - 0.5 * S, face = "bold"), legend.text = element_text(size = BASE - 1 * S))
if (ALIGN && E_STYLE == "scatter") {   # column names drawn as text above the tiles; r key drawn by hand (patchwork would collect it)
  rpal <- scales::div_gradient_pal("#2166AC", "#F7F7F7", "#B2182B", "Lab"); kx <- c(2.55, 3.95); ky <- c(3.98, 4.13); kt <- c(-1, 0, 1)
  pTri <- pTri + guides(fill = "none") + theme(axis.text.x = element_blank()) +
    annotation_raster(matrix(rpal(seq(0, 1, length.out = 256)), nrow = 1), xmin = kx[1], xmax = kx[2], ymin = ky[1], ymax = ky[2], interpolate = TRUE) +
    annotate("segment", x = kx[1] + (kt + 1) / 2 * diff(kx), y = ky[1], yend = ky[1] - 0.06, linewidth = 0.12 * S, colour = INK) +
    annotate("text", x = kx[1] + (kt + 1) / 2 * diff(kx), y = ky[1] - 0.1, label = sub("^-", "−", kt), vjust = 1, size = (BASE - 1 * S) / .pt,
             family = FONT, colour = INK) +
    annotate("text", x = mean(kx), y = ky[2] + 0.08, label = "Pearson r", vjust = 0, size = (BASE - 0.5 * S) / .pt, family = FONT,
             fontface = "bold", colour = INK)
}
pP <- if (E_STYLE == "lollipop") list(lolli_pair(PAIRS[[1]][1], PAIRS[[1]][2], TRUE), lolli_pair(PAIRS[[2]][1], PAIRS[[2]][2], FALSE)) else
  list(scatter_pair(PAIRS[[1]][1], PAIRS[[1]][2]), scatter_pair(PAIRS[[2]][1], PAIRS[[2]][2]))
if (ALIGN && E_STYLE == "scatter") {   # v31: the scatters are panel E; thinner side margins (spacers set the gaps)
  pP[[1]] <- pP[[1]] + labs(tag = "E"); pP <- lapply(pP, `+`, theme(plot.margin = margin(t = 1 * S, r = 1 * S, b = 1 * S, l = 1 * S)))
}
cap_e <- paste(strwrap(paste(
  "Left: Pearson r between two disorders' scDRS z over the 17 cell types of C, for every pair of disorders; boxed, the two pairs drawn.",
  if (E_STYLE == "lollipop") "Middle and right: each disorder's z in each cell type (rows in the order of C; bar on the left, C's groups)." else
    "Middle and right: each dot is a cell type of C, coloured by C's groups; dashed line, y = x (the same z in both disorders); quadrants labelled by the sign of z in each disorder.",
  sprintf("Spearman: %s.", paste(vapply(PAIRS, function(q) sprintf("%s–%s %s", q[1], q[2],
                                                                    num(chk[pair %in% c(paste(q, collapse = "-"), paste(rev(q), collapse = "-")), spearman])), ""),
                                 collapse = ", "))), width = 170), collapse = "\n")

if (CDE_GROUPS == "old") {   # usage examples (not in the figure) use the old 17 cell types
# ---- E: pick one risk isoform per disorder ----
u <- fread(file.path(RW, "rw43_risk_isoform_where_used.csv"))          # usage, % per cell type
ex <- fread(file.path(RW, "rw30_risk_isoform_where_expressed.csv"))     # expression, CPM per cell type; top = highest cell type
TIER <- c("usage and expression highest", "usage highest", "expression highest")
TIER_SHORT <- c("usage + expr. top", "usage top", "expression top")
pick <- rbindlist(lapply(DIS, function(d) {
  t <- sd[set == d][which.max(assoc_mcz), group]
  x <- u[disorder == d & class == "Varies by cell type" & n_measurable >= MIN_CT_MEAS]
  m <- as.matrix(x[, ..CT_ORDER])
  x[, `:=`(usage_target = m[, t], usage_others = apply(m[, setdiff(CT_ORDER, t), drop = FALSE], 1, median, na.rm = TRUE))]
  e <- ex[disorder == d]; em <- as.matrix(e[, ..CT_ORDER])
  e <- e[, .(feature, top_expr = top, cpm_target = em[, t], cpm_others = apply(em[, setdiff(CT_ORDER, t), drop = FALSE], 1, median, na.rm = TRUE))]
  x <- merge(x, e, by = "feature", all.x = TRUE)[, gap := usage_target - usage_others]
  x[, tier := fcase(peak == t & top_expr %in% t, 1L, peak == t, 2L, top_expr %in% t & gap > 0, 3L, default = NA_integer_)]
  x <- x[!is.na(tier) & !is.na(gap)][order(tier, -gap)]
  cat(sprintf("E %s -> %s: tier counts %s\n", d, t, paste(tabulate(x$tier, 3), collapse = "/")))
  if (!nrow(x)) return(NULL)
  x[1, .(disorder = d, target = t, feature, gene, tier, usage_target, usage_others, gap, cpm_target, cpm_others, usage_fdr = fdr)]
}))
stopifnot(nrow(pick) == length(DIS))
gt <- fread(cmd = sprintf("grep -F -e %s %s", paste(shQuote(sprintf('transcript_id "%s.', sub("\\..*$", "", pick$feature))), collapse = " -e "), GTF),
            header = FALSE, sep = "\t", select = c(3, 9), col.names = c("type", "attr"), quote = "")[type == "transcript"]
gt[, `:=`(id = sub('.*transcript_id "([^".]+).*', "\\1", attr), tx_name = sub('.*transcript_name "([^"]+)".*', "\\1", attr),
          biotype = sub('.*transcript_type "([^"]+)".*', "\\1", attr), canonical = grepl("Ensembl_canonical", attr))]
pick <- merge(pick[, id := sub("\\..*$", "", feature)], unique(gt[, .(id, tx_name, biotype, canonical)]), by = "id", all.x = TRUE)
stopifnot(!anyNA(pick$tx_name))
BIO <- c(protein_coding = "coding", retained_intron = "retained intron", nonsense_mediated_decay = "NMD", lncRNA = "lncRNA",
         processed_transcript = "processed transcript")
pick[, bio_lab := paste0(fifelse(biotype %in% names(BIO), BIO[biotype], gsub("_", " ", biotype)), fifelse(canonical, ", canonical", ""))]
pick <- pick[match(DIS, disorder)]
pick[, lab := sprintf("%s  %s\n%s\n%s: %s", disorder, tx_name, bio_lab, CT_LAB[target], TIER_SHORT[tier])]
pick[, ex := factor(lab, levels = lab)]
print(pick[, .(disorder, target, tx_name, bio_lab, tier, usage_target, usage_others, cpm_target = round(cpm_target, 1),
               cpm_others = round(cpm_others, 1), usage_fdr = signif(usage_fdr, 2))])

# ---- E: organoid usage of the picks (same rules as rw43; ages pool an organoid's pseudobulks) ----
PBC <- readRDS(file.path(RW, "rw_pseudobulk_cache.rds")); info <- PBC$pb_info
stopifnot(all(pick$feature %in% rownames(PBC$PB)), all(unique(info$time_point) %in% ROWS))
gene_of <- sub("^[^-]+-", "", rownames(PBC$PB))
rows_g <- which(gene_of %in% pick$gene)
G <- rowsum(as.matrix(PBC$PB[rows_g, , drop = FALSE]), gene_of[rows_g])   # gene reads = all its isoforms with reads
Y <- as.matrix(PBC$PB[pick$feature, , drop = FALSE]); N <- G[pick$gene, , drop = FALSE]
lng <- rbindlist(lapply(seq_len(nrow(pick)), function(i)
  data.table(feature = pick$feature[i], sample = info$sample, celltype = info$celltype, age = info$time_point, y = Y[i, ], n = N[i, ])))
uo <- rbind(lng[celltype %in% CT_ORDER, .(feature, sample, group = celltype, y, n)],
            lng[, .(y = sum(y), n = sum(n)), by = .(feature, sample, group = age)])[n >= MIN_GENE_READS][, usage := 100 * y / n]
um <- uo[, .(usage = mean(usage), n_org = .N), by = .(feature, group)][n_org >= MIN_ORG]
chk <- merge(um, pick[, .(feature, group = target, usage_target)], by = c("feature", "group"))
stopifnot(nrow(chk) == nrow(pick), all(abs(chk$usage - chk$usage_target) < 0.1))   # same numbers as rw43
setkey(pick, feature)
for (tb in list(uo, um)) tb[, `:=`(ex = pick[feature, ex], disorder = pick[feature, disorder], x = factor(group, levels = ROWS, labels = CT_LAB[ROWS]),
                                   grp = factor(ROW_GRP[group], levels = GRP_LV), target = group == pick[feature, target])]
fwrite(merge(pick[, !"ex"], dcast(um, feature ~ group, value.var = "usage"), by = "feature"), file.path(RW, "fig5_E_usage_examples.csv"))
cols_all <- data.table(x = factor(ROWS, levels = ROWS, labels = CT_LAB[ROWS]), grp = factor(ROW_GRP[ROWS], levels = GRP_LV), usage = 0)
pE <- ggplot(um, aes(x, usage)) +
  geom_blank(data = cols_all) +                                            # every column of C, even where no example is measurable
  geom_col(aes(fill = ifelse(target, disorder, "other")), width = 0.72) +
  geom_point(data = uo, size = 0.32 * S, colour = INK, alpha = 0.75, position = position_jitter(width = 0.16, height = 0, seed = 1)) +
  scale_fill_manual(values = c(DISORDER_COLS, other = "#CFCFCF"), guide = "none") +
  scale_y_continuous(limits = c(0, 100), breaks = c(0, 100), expand = expansion(mult = c(0, 0.04))) +
  facet_grid(ex ~ grp, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Usage (% of the gene's reads)", tag = "E", title = "Which risk isoforms are up there?") +
  theme_heat + theme(axis.text.x = element_blank(), strip.text.x = element_blank(),
                     axis.text.y = element_text(size = BASE - 1.5 * S, colour = MUTED), axis.title.y = element_text(size = BASE - 1 * S),
                     axis.ticks.y = element_line(linewidth = 0.2 * S, colour = MUTED), axis.ticks.length.y = unit(0.6 * S, "pt"),
                     strip.text.y = element_text(angle = 0, hjust = 0, size = BASE - 1.2 * S, face = "plain", lineheight = 0.95),
                     panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25 * S), panel.spacing.y = unit(1.6 * S, "mm"),
                     panel.background = element_rect(fill = "#FAFAFA", colour = NA))
noteE <- note_grob(paste(
  "E, one risk isoform per disorder, chosen in the cell type where the disorder scores highest in C (coloured bar). Candidates: usage",
  "varies between cell types (quasibinomial GLM on organoid pseudobulks, FDR < 0.05) and is measurable in ≥ 10 of the 17 cell types;",
  "preferred: usage and expression both highest there, then usage highest, then expression highest (with usage above the other cell",
  "types' median); within these, the largest usage gap to the other cell types. Bars, mean usage over organoids (isoform / gene reads;",
  "gene ≥ 20 reads, ≥ 2 organoids); dots, organoids; ages pool each organoid's cells."), width = 42)
writeLines(c("C:", cap_c, "", "D:", cap_e), file.path(RW, "fig5_panel_caption_notes_CD.txt"))   # caption text for the legend
}
save_pdf_scaled(pC, Sys.getenv("FIG5_C_FILE", file.path(FIG, "fig5_panel_C_where_when.pdf")), W = 180, H = as.numeric(Sys.getenv("FIG5_C_H", "56")), S = S)
cat("wrote fig5_panel_C_where_when.pdf\n")
# 2026-10-30: group key underneath the scatters; the two scatters together take 3/5 of the width, the correlation triangle 2/5
# v30b: a spacer of FIG5_D_GAP x one scatter's width between them
D_GAP <- as.numeric(Sys.getenv("FIG5_D_GAP", "0.05"))
pairs_e <- if (E_STYLE == "scatter") (pP[[1]] | plot_spacer() | pP[[2]]) + plot_layout(widths = c(1, D_GAP, 1), guides = "collect") &
  theme(legend.position = "bottom") else
  (pP[[1]] | pP[[2]]) + plot_layout(widths = c(1.25, 0.95))                # scatters share one group key; the triangle keeps its own
figE <- if (ALIGN && E_STYLE == "scatter") {
  pTri + plot_spacer() + pP[[1]] + plot_spacer() + pP[[2]] + guide_area() +
    plot_layout(design = c(area(1, 1), area(1, 2), area(1, 3), area(1, 4), area(1, 5), area(2, 3, 2, 5)), widths = c(TRI_REL, DE_GAP, 1, D_GAP, 1),
                heights = unit(c(1, if (CDE_GROUPS == "broad") 8 * S else 6), c("null", "mm")), guides = "collect")
} else (pTri | pairs_e) +
  plot_layout(widths = if (E_STYLE == "lollipop") c(1, 2.2) else D_WIDTHS)
figE <- figE +
  plot_annotation(caption = if (CAPS) cap_e, theme = theme(plot.caption = element_text(size = BASE - 1.2 * S, colour = MUTED, hjust = 0, family = FONT,
                                                                             lineheight = 0.95), legend.position = "bottom"))
OUT_E <- Sys.getenv("FIG5_D_FILE", file.path(FIG, "fig5_panel_D_compare.pdf"))
save_pdf_scaled(figE, OUT_E, W = 180, H = as.numeric(Sys.getenv("FIG5_D_H", "66")), S = S)
cat("wrote", OUT_E, "\n")
if (CDE_GROUPS == "broad") quit(save = "no")   # the panels after this (not in the figure) use the old 17 cell types
# usage examples are out of the figure for now; kept as their own PDF, with the cell-type labels they used to borrow
pE_alone <- pE + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = BASE - 1 * S, colour = INK, face = "plain"),
                       strip.text.x = element_text(size = BASE - 0.5 * S, face = "bold", colour = INK))
save_pdf_scaled(pE_alone + wrap_elements(full = noteE) + plot_layout(widths = c(SPLIT, 1)), file.path(FIG, "fig5_panel_usage_examples.pdf"),
                W = 180, H = 80, S = S)
cat("wrote fig5_panel_usage_examples.pdf (not in the figure)\n")

# ---- supplement: level heatmap ----
pr[, `:=`(x = factor(set, levels = DIS), y = factor(group, levels = rev(ROWS), labels = rev(CT_LAB[ROWS])),
          grp = factor(ROW_GRP[group], levels = GRP_LV), colgrp = "Risk isoforms vs all isoforms")]
pS <- ggplot(pr, aes(x, y)) + geom_tile(aes(fill = pmax(pmin(dev, CAP_LEVEL), -CAP_LEVEL)), colour = "white", linewidth = 0.3 * S) +
  geom_text(aes(label = sprintf("%+.0f", dev)), size = TXT(4.6), family = FONT, colour = INK) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-CAP_LEVEL, CAP_LEVEL),
                       breaks = c(-CAP_LEVEL, 0, CAP_LEVEL), labels = c(sprintf("≤ −%d", CAP_LEVEL), "0", sprintf("≥ +%d", CAP_LEVEL)),
                       name = "Points vs all isoforms") +
  scale_x_discrete(position = "top") + facet_grid(grp ~ colgrp, scales = "free", space = "free") +
  labs(x = NULL, y = NULL, title = "Expression level by cell type and age",
       caption = paste(strwrap(sprintf(paste(
         "Each isoform's level (log2 CPM + 1) vs its own average over cell types (or ages), averaged over the list, minus the same for all",
         "expressed isoforms (0 = the general organoid profile). Agrees with the scDRS z of Fig. 5C: r = %.2f-%.2f per disorder over the 17",
         "cell types; the between-disorder correlations of the two measures agree at r = %.2f."),
         min(agree$r_level_vs_scdrs), max(agree$r_level_vs_scdrs), tri_agree), width = 62), collapse = "\n")) +
  theme_heat + theme(strip.text.y = element_blank()) + guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5))
save_pdf_scaled(pS, file.path(FIG, "fig5_supp_level_heatmap.pdf"), W = 72, H = 125, S = S)
cat("wrote fig5_supp_level_heatmap.pdf\n")

# ---- F ----
ms <- fread(file.path(RW, "rw48_module_shares.csv")); LIN <- c("CFuPN", "CPN", "Astroglia", "GlialPrec")
LIN_LAB <- c(CFuPN = "CFuPN lineage", CPN = "CPN lineage", Astroglia = "Astroglia lineage", GlialPrec = "Glial precursors")
SHAPE <- c("early down" = "early↓", "mid down" = "mid↓", "late down" = "late↓", "transient down" = "dip", "transient up" = "peak",
           "mid up" = "mid↑", "late up" = "late↑")
ms[, `:=`(lin = factor(LIN_LAB[lineage], levels = LIN_LAB), y = factor(set, levels = rev(c(DIS, REF)), labels = rev(c(DIS, "All isoforms"))),
          xlab = sprintf("%s\n%s", sub("^.*-", "", module), SHAPE[trend_class]))]
stopifnot(!anyNA(ms$xlab))
XLV <- c(unique(ms[order(match(lineage, LIN), module_number), module]), paste0("n_", LIN))   # unique per lineage, early -> late, then n
XLAB <- c(setNames(ms$xlab, ms$module)[!duplicated(ms$module)], setNames(rep("n", 4), paste0("n_", LIN)))
ms[, x := factor(module, levels = XLV)]
nn <- unique(ms[, .(lineage, lin, y, n_dynamic)])[, x := factor(paste0("n_", lineage), levels = XLV)]
pF <- ggplot(ms, aes(x, y)) + geom_tile(aes(fill = pmin(pct, 50)), colour = "white", linewidth = 0.3 * S) +
  geom_text(aes(label = sprintf("%.0f", pct)), size = TXT(4.4), family = FONT, colour = INK) +
  geom_text(data = nn, aes(x, y, label = format(n_dynamic, big.mark = ",")), size = TXT(4.2), family = FONT, colour = MUTED) +
  scale_fill_gradient(low = "#FFFFFF", high = "#E6550D", limits = c(0, 50), breaks = c(0, 25, 50), labels = c("0", "25", "≥ 50%"),
                      name = "% of the list's changing isoforms in the module") +
  scale_x_discrete(position = "top", labels = function(v) XLAB[v]) +
  facet_grid(. ~ lin, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL, tag = "F", title = "Which lineage modules (Fig. 3), early or late?",
       caption = paste0("Tile = % of the list's changing isoforms in each module (darker = more). Modules ordered from early (falling, ↓) through ",
                        "transient (dip / peak) to late (rising, ↑) within each lineage;\nn = isoforms of the list that change along the ",
                        "lineage (tradeSeq association FDR < 0.05). All isoforms: every isoform tested.\n",
                        "The five disorders do not differ in their module mix in any lineage (chi-square P = 0.52-0.97).")) +
  theme_heat + theme(axis.text.x = element_text(size = BASE - 2 * S, face = "plain", lineheight = 0.9),
                     axis.text.y = element_text(face = "bold", size = BASE - 1 * S), strip.text.x = element_text(size = BASE - 0.5 * S, face = "bold", colour = INK),
                     legend.position = "none")
save_pdf_scaled(pF, file.path(FIG, "fig5_panel_lineage_modules.pdf"), W = 180, H = 46, S = S)
cat("wrote fig5_panel_lineage_modules.pdf (not in the figure)\n")
