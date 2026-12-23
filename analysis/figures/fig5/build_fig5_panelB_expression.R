#!/usr/bin/env Rscript
# =============================================================================
# Fig 5 panel B (2026-10-27, box-plot version; the earlier top-quarter bars are in old_v3/): risk isoforms are among the most expressed
# in the atlas. Expression percentile (rw22, = rw11): mean CPM over the 8 organoid pseudobulks, ranked among all 211,510 annotated
# atlas isoforms (genes among all 52,590 genes); a randomly chosen isoform has a median of 50 (dashed line).
#   left   risk isoforms per disorder (box = 25th-75th percentile, black line = median, whiskers = 10th-90th);
#          open diamond above each box = median of every other annotated isoform of the same genes
#   right  parent genes (same box plot)
# Printed number = median percentile. Violins were tried and dropped: percentiles pile up against the 100 ceiling, so they draw as wedges.
# Output: analysis/figures/fig5/fig5_panelB_expression.pdf (W x H mm, default 58 x 36).
# Run from the project root after rw22.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); source(file.path(ROOT, "analysis/figures/fig5/fig5_style.R")); RW <- file.path(ROOT, "output/risk_where_expressed")
NOHEAD <- Sys.getenv("FIG5_NO_HEAD", "1") == "1"   # 2026-11-02 (legend carries them)
W <- as.numeric(Sys.getenv("PANEL_W_MM", "58")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "36"))

FACETS <- c("Risk isoforms", "Parent genes")
dist <- fread(file.path(RW, "rw22_percentiles_long.csv.gz")); summ <- fread(file.path(RW, "rw22_percentile_summary.csv"))
for (x in list(dist, summ)) x[, `:=`(disorder = factor(disorder, rev(DIS)), facet = factor(fifelse(set == "Parent genes", FACETS[2], FACETS[1]), FACETS))]
vio <- dist[set != "Other isoforms of the same genes"]; med <- summ[set != "Other isoforms of the same genes"]
sis <- summ[set == "Other isoforms of the same genes"]
print(summ[order(set, disorder), .(set, disorder, n, median = round(median, 1), fdr_vs_atlas = signif(fdr_vs_atlas, 2), fdr_vs_others = signif(fdr_vs_others, 2))])
chance <- data.table(facet = factor(FACETS, FACETS), x = 50)
axis_seg <- data.table(facet = factor(FACETS, FACETS), x = 0, xend = 100)          # axis line to 100 only; the space beyond holds the medians

box <- vio[, .(p10 = quantile(pct, 0.1), q1 = quantile(pct, 0.25), med = median(pct), q3 = quantile(pct, 0.75), p90 = quantile(pct, 0.9)),
           by = .(facet, disorder)]
BOX_W <- 0.5; DIAMOND_DY <- BOX_W / 2 + 0.17                                   # diamond sits just above the top edge of its box
p <- ggplot(vio, aes(y = disorder)) +
  geom_vline(data = chance, aes(xintercept = x), linetype = "22", colour = MUTED, linewidth = 0.3 * S) +
  geom_boxplot(data = box, aes(y = disorder, xmin = p10, xlower = q1, xmiddle = med, xupper = q3, xmax = p90, fill = disorder),
               stat = "identity", orientation = "y", width = BOX_W, colour = OUTLINE, linewidth = LW, staplewidth = 0.4,
               median.colour = "black", median.linewidth = 0.45 * S) +
  geom_point(data = sis, aes(x = median, y = as.numeric(disorder) + DIAMOND_DY), shape = 23, fill = "white", colour = INK,
             size = 1.1 * S, stroke = 0.35 * S) +
  geom_text(data = med, aes(x = 104, label = sprintf("%.0f", median)), hjust = 0, size = TXT(5), family = FONT, colour = INK) +
  geom_segment(data = axis_seg, aes(x = x, xend = xend, y = -Inf, yend = -Inf), linewidth = 0.3 * S, inherit.aes = FALSE) +
  facet_wrap(~facet, nrow = 1) +
  scale_fill_manual(values = DISORDER_COLS, guide = "none") +
  scale_x_continuous(limits = c(0, 117), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Expression percentile in the atlas", y = NULL, title = if (NOHEAD) NULL else "Expression in the atlas",
       subtitle = if (NOHEAD) NULL else "◇ other isoforms of the same genes;  dashed line, atlas median") +
  theme_f5() +
  theme(axis.text.y = element_text(face = "bold", size = BASE), axis.line = element_blank(), axis.ticks.y = element_blank(),
        panel.spacing.x = unit(1.5 * S, "mm"),
        plot.subtitle = element_text(size = BASE - 1.2 * S, colour = MUTED, hjust = 0.5, margin = margin(b = 0.5 * S)),
        plot.margin = margin(0.5 * S, 0.5 * S, 0.5 * S, 0.5 * S))
out <- file.path(ROOT, "analysis/figures/fig5/fig5_panelB_expression.pdf")
save_pdf_scaled(p, out, W, H, S); cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", out, W, H))
