#!/usr/bin/env Rscript
# =============================================================================
# 2026-12-23 copy of analysis/figures/figS5/s5_04_build_figS5.R: only change = panel B key
# "Splice-different only" -> "Splice-difference only". Inputs read from figS5/, output written here.
# Fig S5: novel exons, structure and where they are used. Fast; reads the stage
# 1-3 tables. Style follows Fig 2 v2 (Arial, 180 mm, 6-7 pt).
#   A  novel exon loci by position            (s5_novel_exon_loci.csv)
#   B  novel isoforms by class, per SQANTI category (s5_novel_isoform_classes.csv)
#   C  internal exon features vs annotated    (s5_internal_exon_features.csv)
#   D  peak broad cell type (9 revised groups) of each isoform type vs matched isoforms (s5_08_peak_lineage.csv)
#      old 7-lineage figure kept as FigS5_novel_exons_old_groups.pdf
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

ROOT_DIR <- "."
IN_DIR_S5  <- file.path(ROOT_DIR, "analysis/figures/figS5")
OUT_DIR_S5 <- file.path(ROOT_DIR, "analysis/figures/figS5_label_fix_2026-12-23")

BASE_FAMILY <- "Arial"
BASE_SIZE   <- 7
TXT         <- 6 / .pt
OUTLINE     <- "#4a4a4a"
LW          <- 0.25

class_cols <- c("Splice-difference only" = "#11A579", "Terminal novel exon only" = "#E68310",
                "Internal novel exon" = "#7F3C8D", "Novel microexon" = "#E73F74",
                "Microexon control" = "#555555")
locus_cols <- c("Terminal only" = "#E68310", "Internal exon" = "#7F3C8D", "Internal microexon" = "#E73F74")
feat_cols  <- c("Novel internal" = "#7F3C8D", "Annotated internal" = "#BDBDBD", "Annotated cassette" = "#737373")
LINEAGES <- c(aRG = "aRG", oRG = "oRG", IP = "IP", Preplate = "Preplate/\nsubplate", DL_PN = "Deep-\nlayer PNs",
              UL_PN = "Upper-\nlayer PNs", IN = "Inter-\nneurons", Astroglia = "Astroglia", OPC = "OPC")   # 9 revised broad groups

theme_s5 <- theme_classic(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(
    axis.line    = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks   = element_line(linewidth = 0.3, colour = "black"),
    axis.text    = element_text(size = BASE_SIZE, colour = "black"),
    axis.title   = element_text(size = BASE_SIZE, colour = "black"),
    plot.title   = element_text(size = BASE_SIZE + 0.5, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30"),
    legend.text  = element_text(size = BASE_SIZE - 0.5),
    legend.title = element_blank(),
    legend.key.size = unit(2.6, "mm"),
    panel.grid   = element_blank(),
    plot.margin  = margin(3, 6, 3, 3)
  )
theme_hbar <- theme_s5 + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

# =============================================================================
# A: novel exon loci by position
# =============================================================================
loci <- fread(file.path(IN_DIR_S5, "s5_novel_exon_loci.csv"))
a <- loci[class != "Unmatched", .N, by = class][, pct := 100 * N / sum(N)]
a[, class := factor(class, names(locus_cols))]
p_A <- ggplot(a, aes(N, class, fill = class)) +
  geom_col(width = 0.7, colour = OUTLINE, linewidth = LW) +
  geom_text(aes(label = sprintf("%s (%.1f%%)", comma(N), pct)), hjust = -0.08, size = TXT, family = BASE_FAMILY) +
  scale_fill_manual(values = locus_cols, guide = "none") +
  scale_y_discrete(limits = rev(names(locus_cols)),
                   labels = c("Terminal only" = "Terminal (first/last)",
                              "Internal exon" = "Internal (\u2265 50 nt)", "Internal microexon" = "Internal (< 50 nt)")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.85)), breaks = c(0, 3000, 6000), labels = comma) +
  labs(x = "Novel exon loci", y = NULL, title = "Novel exon position",
       subtitle = sprintf("%s loci absent from GENCODE v47", comma(sum(a$N))), tag = "A") +
  coord_cartesian(clip = "off") +
  theme_hbar +
  theme(plot.margin = margin(3, 14, 3, 3))

# =============================================================================
# B: novel isoforms by class within SQANTI category
# =============================================================================
iso <- fread(file.path(IN_DIR_S5, "s5_novel_isoform_classes.csv"))
iso[class == "Splice-different only", class := "Splice-difference only"]
b <- rbind(iso[sqanti != "Not classified", .N, by = .(sqanti, class)],
           iso[, .N, by = class][, sqanti := "All novel"])
b[, pct := 100 * N / sum(N), by = sqanti]
b_tot <- b[, .(n = sum(N)), by = sqanti]
b_levels <- c("All novel", "NIC", "NNC", "Other")
b[, `:=`(sqanti = factor(sqanti, rev(b_levels)),
         class = factor(class, rev(names(class_cols)[1:3])))]
p_B <- ggplot(b, aes(pct, sqanti, fill = class)) +
  geom_col(width = 0.72, colour = OUTLINE, linewidth = LW) +
  geom_text(data = b_tot, aes(x = 101.5, y = sqanti, label = comma(n)), inherit.aes = FALSE,
            hjust = 0, size = TXT, family = BASE_FAMILY, colour = "grey30") +
  scale_fill_manual(values = class_cols[1:3], breaks = names(class_cols)[1:3]) +
  scale_x_continuous(expand = c(0, 0), breaks = c(0, 50, 100), labels = function(x) paste0(x, "%")) +
  coord_cartesian(xlim = c(0, 100), clip = "off") +
  labs(x = "Novel isoforms", y = NULL, title = "Novel isoforms by origin",
       subtitle = "Right: number of isoforms", tag = "B") +
  guides(fill = guide_legend(nrow = 2)) +
  theme_hbar +
  theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, -4, 0),
        plot.margin = margin(3, 16, 3, 3))

# =============================================================================
# C: internal exon features (in-frame split by host gene, from s5_07)
# =============================================================================
ft <- fread(file.path(IN_DIR_S5, "s5_internal_exon_features_host.csv"))
ci <- function(k, n) { b <- binom.test(k, n)$conf.int; 100 * c(b[1], b[2]) }
c_df <- rbind(
  ft[, .(facet = "Canonical splice sites\n(all genes)", k = sum(canonical), n = .N), by = set],
  ft[host == "Protein-coding gene", .(facet = "In-frame length\n(protein-coding genes)", k = sum(in_frame), n = .N), by = set],
  ft[host == "Non-coding gene", .(facet = "In-frame length\n(non-coding genes)", k = sum(in_frame), n = .N), by = set]
)
c_df[, pct := 100 * k / n]
c_df[, c("lo", "hi") := as.list(ci(k, n)), by = .(facet, set)]
c_df[, `:=`(set = factor(set, rev(names(feat_cols))),
            facet = factor(facet, unique(facet)))]
c_ref <- data.table(facet = factor(levels(c_df$facet)[2:3], levels(c_df$facet)), x = 100 / 3)
p_C <- ggplot(c_df, aes(pct, set, fill = set)) +
  geom_col(width = 0.7, colour = OUTLINE, linewidth = LW) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.25, linewidth = 0.3) +
  geom_vline(data = c_ref, aes(xintercept = x), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_text(aes(x = hi, label = sprintf("%.1f (n = %s)", pct, comma(n))), hjust = -0.08, size = TXT,
            family = BASE_FAMILY) +
  facet_wrap(~facet, scales = "free_x") +
  scale_fill_manual(values = feat_cols, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.9)),
                     breaks = function(l) breaks_pretty(n = 3)(c(0, min(l[2], 100)))) +
  labs(x = "% of internal exons", y = NULL, title = "Internal exon features",
       subtitle = "Error bars: 95% CI; dashed: chance (33.3%)", tag = "C") +
  theme_hbar +
  theme(strip.background = element_blank(), strip.text = element_text(size = BASE_SIZE - 0.5),
        panel.spacing.x = unit(3, "mm"))

# =============================================================================
# D: peak lineage of each isoform type vs matched isoforms (s5_08_peak_lineage.R)
# =============================================================================
pk <- fread(file.path(IN_DIR_S5, "s5_08_peak_lineage.csv"))
class_order <- c("All novel isoforms", "No novel exon", "Novel first/last exon", "Novel internal exon",
                 "Novel microexon", "Annotated microexon (control)")
pk[, `:=`(row = factor(sprintf("%s (%s)", class, comma(n)),
                       rev(sprintf("%s (%s)", class_order, comma(pk[match(class_order, class), n])))),
          col = factor(LINEAGES[lineage], LINEAGES),
          grp = factor(fifelse(grepl("control", class), "Control", "Novel"), c("Novel", "Control")),
          l2r = pmax(pmin(log2(ratio), 1), -1),
          lab = sprintf("%.0f%s", observed_pct, fifelse(fdr < 0.05, "*", "")),
          sub = sprintf("exp %.0f", expected_pct))]
p_D <- ggplot(pk, aes(col, row, fill = l2r)) +
  geom_tile(aes(alpha = fdr < 0.05), colour = "white", linewidth = 0.6) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
  geom_text(aes(label = lab), size = 6.5 / .pt, family = BASE_FAMILY, vjust = -0.15) +
  geom_text(aes(label = sub), size = 5.5 / .pt, family = BASE_FAMILY, colour = "grey30", vjust = 1.3) +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#4E79A7", mid = "white", high = "#E15759", midpoint = 0, limits = c(-1, 1),
                       breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("\u2264 0.5x", "0.7x", "1x", "1.4x", "\u2265 2x"),
                       name = "Observed /\nexpected") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Where each isoform type peaks",
       subtitle = "% of isoforms most highly expressed in each broad cell type; exp: % for matched random isoforms; * FDR < 0.05 (faded: n.s.)",
       tag = "D") +
  theme_s5 +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        strip.text.y = element_blank(), strip.background = element_blank(),
        panel.spacing.y = unit(1.5, "mm"),
        legend.position = "right", legend.title = element_text(size = BASE_SIZE - 0.5),
        legend.key.height = unit(5, "mm"), legend.key.width = unit(2.5, "mm"))

# =============================================================================
# assemble
# =============================================================================
tag_theme <- theme(plot.tag = element_text(size = 10, face = "bold", family = BASE_FAMILY),
                   plot.tag.position = c(0, 1), plot.title.position = "plot",
                   plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold", hjust = 0,
                                             margin = margin(l = 12, b = 2)))
row <- function(...) wrap_elements(full = wrap_plots(...) & tag_theme)
fig <- wrap_plots(
  row(p_A, p_B, widths = c(1, 1.1)),
  row(p_C),
  row(p_D),
  ncol = 1, heights = c(0.75, 0.6, 0.8)
)
ggsave(file.path(OUT_DIR_S5, "FigS5_novel_exons.pdf"), fig, width = 180, height = 165, units = "mm",
       device = cairo_pdf)
message("written: ", file.path(OUT_DIR_S5, "FigS5_novel_exons.pdf"))
