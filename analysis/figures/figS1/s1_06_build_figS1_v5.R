#!/usr/bin/env Rscript
# =============================================================================
# Fig S1 v5 (2026-12-21) = v4 with A-C shorter: A-C plot areas ~26 mm tall (Fig 1C ~27 mm), page 180 x 125 mm.
# v4 header follows. Fig S1 v4 (2026-12-21) = v3 with panel D redrawn: one full-width panel, genes and isoforms side by side for each cell type,
# coloured by measure.
# v3 header follows. Fig S1 v3 (2026-12-21).. Same content as v1
# (s1_02_build_figS1.R, kept): A pass reads per organoid (total, mean dashed); B genes and C isoforms per cell by organoid;
# D genes and isoforms per cell by the 22 annotated cell types. Violins + white IQR box, as v1.
# Layout changes only: ages as strips under the organoids (no floating labels between dashed lines), panel titles,
# D turned horizontal (cell types as rows, Genes | Isoforms side by side) so no label is rotated; cell-type labels as in Fig 1E.
# v2 (s1_03_build_figS1_v2.R: boxes, reads per cell, broad types) was not wanted.
# Text is drawn at S x size and scaled back with Ghostscript (cairo_pdf spaces 5-6 pt letters unevenly; fig3_pdf_helpers.R).
# Inputs: output/sups/Table_S1_sample_QC_sequencing.csv (pass reads), analysis/figures/figS1/s1_per_cell_metrics.csv
# Output: analysis/figures/figS1/FigS1_sequencing_and_detection_v5.pdf (PDF only)
# Run: cd analysis/figures/figS1 && Rscript s1_04_build_figS1_v3.R   (not from the project root: renv scan)
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})
ROOT <- "."
OUT_DIR_S1 <- file.path(ROOT, "analysis/figures/figS1")
source(file.path(ROOT, "analysis/figures/fig3/updated/fig3_pdf_helpers.R"))   # save_pdf_scaled()

S       <- 4
W_MM    <- 180; H_MM <- 124
FAM     <- "Arial"
BASE    <- 7 * S
SMALL   <- 6 * S
OUTLINE <- "#4a4a4a"
LW      <- 0.25 * S
AXLW    <- 0.3 * S
tp_cols <- c("1 month" = "#00A6FF", "3 months" = "#C79800", "6 months" = "#F8766D")
orgs    <- c("1A", "1B", "3A", "3B", "3C", "6A", "6B", "6C")

# Fig 1 cell-type colours and order (as v1); display labels as Fig 1E / Fig S2
celltype_colours <- c(
  "aRG" = "#00B2F3", "aRG (cycling)" = "#00A6FF", "Subcortical progenitors" = "#7B96FF",
  "oRG" = "#00BFC4", "IPs" = "#00BADE", "Progenitors neurons" = "#00C1A7",
  "CFuPNs" = "#DB8E00", "DL PNs" = "#C79800", "Preplate/Subplate Neurons" = "#AEA200",
  "Newborn CFuPNs" = "#8FAA00", "Newborn DL PNs" = "#64B200",
  "CPNs" = "#F8766D", "Newborn CPNs" = "#EC8239",
  "IN progenitors" = "#B385FF", "Immature IN" = "#D874FD",
  "oRG/Astroglia" = "#00B81B", "Astroglia" = "#00BD5C", "Oligo progenitors" = "#00C085",
  "Cajal-Retzius" = "#EF67EB", "CH" = "#FF6B94",
  "pre-delaminating Neural Crest" = "#8C8C8C", "Unknown" = "#C8C8C8"
)
celltype_order <- c(
  "aRG", "aRG (cycling)", "oRG", "oRG/Astroglia", "Subcortical progenitors", "IPs",
  "Progenitors neurons", "Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs",
  "Newborn CFuPNs", "CFuPNs", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN",
  "Astroglia", "Oligo progenitors", "Cajal-Retzius", "CH",
  "pre-delaminating Neural Crest", "Unknown"
)
ct_display <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest",
                "Preplate/Subplate Neurons" = "Preplate/subplate neurons", "Progenitors neurons" = "Projection neurons")

theme_s1 <- theme_classic(base_family = FAM, base_size = BASE) +
  theme(
    axis.line         = element_line(linewidth = AXLW, colour = "black"),
    axis.ticks        = element_line(linewidth = AXLW, colour = "black"),
    axis.ticks.length = unit(1 * S, "mm"),
    axis.text         = element_text(size = SMALL, colour = "black"),
    axis.title        = element_text(size = SMALL, colour = "black"),
    plot.title        = element_text(size = BASE, face = "bold", hjust = 0, margin = margin(0, 0, 0.6 * S, 0, "mm")),
    plot.subtitle     = element_text(size = SMALL, colour = "grey25", hjust = 0, margin = margin(0, 0, 1.2 * S, 0, "mm")),
    plot.title.position = "plot",
    strip.background  = element_blank(),
    strip.text        = element_text(size = SMALL, colour = "black", margin = margin(0.8 * S, 0, 0.8 * S, 0, "mm")),
    strip.placement   = "outside",
    strip.clip        = "off",
    panel.spacing.x   = unit(1.6 * S, "mm"),
    legend.position   = "none",
    plot.tag.location = "margin",
    plot.margin       = margin(1.5 * S, 2.5 * S, 1 * S, 1.5 * S, "mm")
  )

# -----------------------------------------------------------------------------
# data
# -----------------------------------------------------------------------------
t1 <- fread(file.path(ROOT, "output/sups/Table_S1_sample_QC_sequencing.csv"))[organoid %in% orgs]
cells <- fread(file.path(OUT_DIR_S1, "s1_per_cell_metrics.csv"))
stopifnot(nrow(t1) == 8, nrow(cells) == 9613, setequal(unique(cells$celltype), celltype_order))
cells[, org := factor(sub("^org_", "", sample), orgs)]
cells[, age := factor(fcase(time_point == "one_month", "1 month", time_point == "three_month", "3 months",
                            time_point == "six_month", "6 months"), names(tp_cols))]
cells[, celltype := factor(celltype, celltype_order)]
stopifnot(!anyNA(cells$org), !anyNA(cells$age), !anyNA(cells$celltype))

reads <- t1[, .(org = factor(organoid, orgs), pass = pass_reads)]
reads[, age := factor(substr(as.character(org), 1, 1), c("1", "3", "6"), names(tp_cols))]
tot_pass <- sum(reads$pass); mean_pass <- mean(reads$pass)
med_genes <- median(cells$genes); med_iso <- median(cells$isoforms)
stopifnot(round(tot_pass / 1e6) == 665, round(mean_pass / 1e6) == 83, med_genes == 5942, med_iso == 7786)

# -----------------------------------------------------------------------------
# A: pass reads per organoid
# -----------------------------------------------------------------------------
ymaxA <- max(reads$pass) / 1e6
pA <- ggplot(reads, aes(org, pass / 1e6, fill = age)) +
  geom_hline(yintercept = mean_pass / 1e6, linetype = "dashed", colour = "grey45", linewidth = AXLW) +
  geom_col(width = 0.72, colour = OUTLINE, linewidth = LW) +
  geom_label(aes(label = sprintf("%.0f", pass / 1e6), y = pass / 1e6 + 1.5), vjust = 0, size = SMALL / .pt, family = FAM,
             fill = "white", linewidth = 0, label.padding = unit(0.25 * S, "mm"), label.r = unit(0, "mm")) +
  facet_grid(. ~ age, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_manual(values = tp_cols) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, ymaxA * 1.14), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = "Pass reads (millions)", title = "Pass reads per organoid",
       subtitle = sprintf("Total %.0f M; mean %.0f M (dashed)", tot_pass / 1e6, mean_pass / 1e6)) +
  theme_s1

# -----------------------------------------------------------------------------
# B, C: per-cell violins by organoid
# -----------------------------------------------------------------------------
vln_by_org <- function(col, title, ylab, m) {
  d <- cells[, .(org, age, v = get(col))]
  ggplot(d, aes(org, v)) +
    geom_hline(yintercept = m, linetype = "dashed", colour = "grey45", linewidth = AXLW) +
    geom_violin(aes(fill = age), scale = "width", width = 0.85, trim = TRUE, colour = OUTLINE, linewidth = LW) +
    geom_boxplot(width = 0.16, coef = 0, outlier.shape = NA, fill = "white", colour = OUTLINE, linewidth = LW,
                 median.linewidth = 0.5 * S) +
    facet_grid(. ~ age, scales = "free_x", space = "free_x", switch = "x") +
    scale_fill_manual(values = tp_cols) +
    scale_y_continuous(labels = comma, limits = c(0, NA), expand = expansion(mult = c(0, 0.03))) +
    labs(x = NULL, y = ylab, title = title, subtitle = sprintf("Median %s per cell (dashed)", comma(m))) +
    theme_s1
}
pB <- vln_by_org("genes",    "Genes per cell",    "Genes detected per cell",    med_genes)
pC <- vln_by_org("isoforms", "Isoforms per cell", "Isoforms detected per cell", med_iso)

# -----------------------------------------------------------------------------
# D: genes and isoforms per cell by cell type, one full-width panel; colour = genes vs isoforms
# -----------------------------------------------------------------------------
n_ct <- cells[, .N, by = celltype]
disp <- function(x) ifelse(x %in% names(ct_display), ct_display[x], x)
ct_lab <- setNames(sprintf("%s (%s)", disp(as.character(n_ct$celltype)), comma(n_ct$N)), as.character(n_ct$celltype))
metric_cols <- c(Genes = "#BDBDBD", Isoforms = "#7B68AE")
d_long <- melt(cells[, .(celltype, Genes = genes, Isoforms = isoforms)], id.vars = "celltype", variable.name = "metric",
               value.name = "v")
d_med <- data.table(metric = factor(names(metric_cols), names(metric_cols)), m = c(med_genes, med_iso))
dodge <- position_dodge(width = 0.82)

pD <- ggplot(d_long, aes(celltype, v, fill = metric)) +
  geom_hline(data = d_med, aes(yintercept = m, colour = metric), linetype = "dashed", linewidth = AXLW, show.legend = FALSE) +
  geom_violin(position = dodge, scale = "width", width = 0.8, trim = TRUE, colour = OUTLINE, linewidth = LW) +
  geom_boxplot(aes(group = interaction(metric, celltype)), position = dodge, width = 0.13, coef = 0, outlier.shape = NA, fill = "white", colour = OUTLINE,
               linewidth = LW, median.linewidth = 0.5 * S, show.legend = FALSE) +
  scale_fill_manual(values = metric_cols, name = NULL) +
  scale_colour_manual(values = c(Genes = "grey45", Isoforms = "#4B3C80"), guide = "none") +
  scale_x_discrete(limits = celltype_order, labels = ct_lab) +
  scale_y_continuous(labels = comma, limits = c(0, NA), expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "Detected per cell", title = "By cell type",
       subtitle = sprintf("Number of cells in parentheses; dashed lines, median of all cells (%s genes, %s isoforms)",
                          comma(med_genes), comma(med_iso))) +
  theme_s1 +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = "inside", legend.position.inside = c(1, 1.13), legend.justification = c(1, 1),
        legend.direction = "horizontal", legend.text = element_text(size = SMALL),
        legend.key.size = unit(3 * S, "mm"), legend.key.spacing.x = unit(2 * S, "mm"),
        legend.background = element_blank())

# -----------------------------------------------------------------------------
# assemble + save
# -----------------------------------------------------------------------------
top <- (pA | pB | pC) + plot_layout(widths = c(1, 1.3, 1.3))
fig <- top / free(pD) +
  plot_layout(heights = c(27, 79)) +   # mm: A-C plot area ~27 (as Fig 1C); free(pD) row = plot + its labels
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 10 * S, face = "bold", family = FAM, margin = margin(0, 1.2 * S, 0, 0, "mm")),
        plot.tag.position = "topleft")
out <- file.path(OUT_DIR_S1, "FigS1_sequencing_and_detection_v5.pdf")
save_pdf_scaled(fig, out, W_MM, H_MM, S)
message(sprintf("total %s pass reads (mean %s); median %s genes, %s isoforms per cell", comma(tot_pass), comma(round(mean_pass)),
                comma(med_genes), comma(med_iso)))
message("written: ", out)
