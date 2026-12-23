#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure S6 with the REVISED broad groups (9; code/broad_celltype_groups.R): copy of ../fig2_v2/f2v2_13_supp_iso_only_markers.R.
# Characteristics of the isoform-only markers of the new Fig 2E. Run after f2b_10 (~20 s).
#   A  isoform-only markers per broad cell type: % known vs novel isoforms (n on the right)
#   B  % Ensembl canonical vs non-canonical
#   C  % by isoform biotype
#   D  biotype enrichment, isoform-only vs shared isoform markers (Fisher, unique isoforms)
# Inputs: f2b_iso_only_marker_calls.csv, f2b_iso_only_marker_features.csv (f2b_10_iso_only_marker_features.R).
# Output (PDF only): FigS6_isoform_only_markers_broad_v2.pdf
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

ROOT_DIR <- "."
OUT_DIR_F2B <- file.path(ROOT_DIR, "analysis/figures/fig2/fig2_broad_v2")
source(file.path(ROOT_DIR, "code/broad_celltype_groups.R"))

# ---- style (as Fig 2) ---------------------------------------------------------------------------
BASE_FAMILY <- "Arial"; BASE_SIZE <- 7; TXT <- 6 / .pt
OUTLINE <- "#4a4a4a"; LW <- 0.25
tableau10 <- c(blue = "#4E79A7", orange = "#F28E2B", teal = "#76B7B2", gold = "#EDC948",
               purple = "#B07AA1", red = "#E15759", lgrey = "#D3D3D3", grey = "#999999")
biotype_colours <- c(
  "Protein coding" = tableau10[["blue"]], "lncRNA" = tableau10[["orange"]],
  "Retained intron" = tableau10[["teal"]], "NMD" = tableau10[["gold"]],
  "Novel" = tableau10[["purple"]], "Pseudogene" = tableau10[["red"]],
  "Unannotated" = tableau10[["lgrey"]], "Other" = tableau10[["grey"]]
)
lineage_labels <- BROAD_LAB   # display labels, in BROAD_ORDER
theme_s <- theme_classic(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(axis.line = element_line(linewidth = 0.3, colour = "black"),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        axis.text = element_text(size = BASE_SIZE, colour = "black"),
        axis.title = element_text(size = BASE_SIZE, colour = "black"),
        plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold"),
        plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey30"),
        legend.title = element_blank(), legend.text = element_text(size = BASE_SIZE - 0.5),
        legend.key.size = unit(2.6, "mm"), plot.margin = margin(3, 6, 3, 3))
theme_hbar <- theme_s + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
                              legend.position = "top", legend.justification = "left",
                              legend.margin = margin(0, 0, -4, 0))

calls <- fread(file.path(OUT_DIR_F2B, "f2b_iso_only_marker_calls.csv"))[class == "Isoform only"]
feat  <- fread(file.path(OUT_DIR_F2B, "f2b_iso_only_marker_features.csv"))
calls[, cell_type := factor(cell_type, rev(BROAD_ORDER))]
totals <- calls[, .N, by = cell_type]

# 100% stacked horizontal bars: composition of each cell type's isoform-only markers
count_bars <- function(d, fill_col, cols, title, tag, n_labels = FALSE) {
  d <- d[, .N, by = .(cell_type, fill = get(fill_col))]
  d[, fill := factor(fill, names(cols))]
  p <- ggplot(d, aes(N, cell_type, fill = fill)) +
    geom_col(width = 0.65, colour = OUTLINE, linewidth = LW, position = position_fill(reverse = TRUE)) +
    scale_fill_manual(values = cols, breaks = names(cols)) +
    scale_y_discrete(labels = lineage_labels) +
    scale_x_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1), labels = percent) +
    coord_cartesian(xlim = c(0, 1), clip = "off") +
    labs(x = "Isoform-only markers", y = NULL, title = title, tag = tag) +
    theme_hbar
  if (n_labels) p <- p + geom_text(data = totals, aes(1.02, cell_type, label = comma(N)), inherit.aes = FALSE,
                                   hjust = 0, size = TXT, family = BASE_FAMILY, colour = "grey30") +
    theme(plot.margin = margin(3, 16, 3, 3))
  p
}

calls[, novel_lab := fifelse(is_novel, "Novel", "Known")]
calls[, canon_lab := fifelse(is_canonical, "Canonical", "Non-canonical")]
p_A <- count_bars(calls, "novel_lab", c(Known = tableau10[["blue"]], Novel = tableau10[["purple"]]),
                  "Known and novel isoforms", "A", n_labels = TRUE) +
  labs(subtitle = "Right: number of isoform-only markers")
p_B <- count_bars(calls, "canon_lab", c(Canonical = "#8C8C8C", `Non-canonical` = "#D9D9D9"),
                  "Canonical and non-canonical isoforms", "B")
bt_present <- names(biotype_colours)[names(biotype_colours) %in% calls$biotype_group]
p_C <- count_bars(calls, "biotype_group", biotype_colours[bt_present], "Isoform biotype", "C") +
  guides(fill = guide_legend(nrow = 2))

# ---- D: biotype enrichment, isoform-only vs shared isoform markers -------------------------------
bt <- feat[type == "biotype"]
bt[, biotype := factor(feature, bt[order(odds_ratio), feature])]
bt[, sig := fdr < 0.05]
bt[, lab := sprintf("%.1f%% vs %.1f%%", pct_isoform_only, pct_shared)]
n_iso <- feat[type == "biotype", sum(n_isoform_only)]
n_sh  <- feat[type == "biotype", sum(n_shared)]
p_D <- ggplot(bt, aes(odds_ratio, biotype)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.25, orientation = "y", linewidth = 0.35, colour = "grey30") +
  geom_point(aes(fill = feature, alpha = sig), shape = 21, size = 2.2, colour = OUTLINE, stroke = 0.3) +
  geom_text(aes(x = max(ci_high) * 1.6, label = lab), hjust = 0, size = TXT, family = BASE_FAMILY, colour = "grey30") +
  scale_fill_manual(values = biotype_colours, guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 30), labels = c("0.5", "1", "2", "5", "10", "30")) +
  coord_cartesian(clip = "off") +
  labs(x = "Odds ratio (isoform-only vs shared)", y = NULL, tag = "D",
       title = "Biotype enrichment of isoform-only markers",
       subtitle = sprintf("%s isoform-only vs %s shared isoforms; faded: FDR >= 0.05\nRight: %% of isoform-only vs %% of shared",
                          comma(n_iso), comma(n_sh))) +
  theme_s + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(3, 50, 3, 3))

# ---- assemble -----------------------------------------------------------------------------------
tag_theme <- theme(plot.tag = element_text(size = 10, face = "bold", family = BASE_FAMILY))
fig <- (p_A + p_B) / (p_C + p_D) & tag_theme
out_pdf <- file.path(OUT_DIR_F2B, "FigS6_isoform_only_markers_broad_v2.pdf")
ggsave(out_pdf, fig, width = 180, height = 120, units = "mm", device = cairo_pdf)
message("written: ", out_pdf)
