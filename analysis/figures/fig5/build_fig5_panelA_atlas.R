#!/usr/bin/env Rscript
# =============================================================================
# Fig 5 panel A (2026-10-27, restyled to Figs 2-3): risk transcripts of each disorder (All tabs) found in the organoid atlas.
# Numbers = output/risk_isoform_all_tab_universe/risk_universe_counts.csv (build_risk_isoform_all_tab_universe.R, the earlier fig5a panel).
# One bar per disorder = list length; disorder colour = found in the atlas, pale = not found; label "found of listed (%)".
# Output: analysis/figures/fig5/fig5_panelA_atlas.pdf (W x H mm, default 58 x 36). Run from the project root.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); source(file.path(ROOT, "analysis/figures/fig5/fig5_style.R"))
NOHEAD <- Sys.getenv("FIG5_NO_HEAD", "1") == "1"   # 2026-11-02 (legend carries them)
W <- as.numeric(Sys.getenv("PANEL_W_MM", "58")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "36"))

cn <- fread(file.path(ROOT, "output/risk_isoform_all_tab_universe/risk_universe_counts.csv"))[tab == "All" & disorder %in% DIS]
cn[, disorder := factor(disorder, rev(DIS))]
bars <- rbind(cn[, .(disorder, status = "Found in atlas", n = n_atlas)], cn[, .(disorder, status = "Not found", n = n_transcripts - n_atlas)])
bars[, status := factor(status, c("Not found", "Found in atlas"))]
lab <- cn[, .(disorder, x = n_transcripts, label = sprintf("%s of %s (%.1f%%)", format(n_atlas, big.mark = ",", trim = TRUE), format(n_transcripts, big.mark = ",", trim = TRUE), pct_atlas))]
print(cn[, .(disorder, n_transcripts, n_atlas, pct_atlas)])

p <- ggplot(bars, aes(y = disorder, x = n)) +
  geom_col(aes(fill = disorder, alpha = status), width = 0.68, colour = OUTLINE, linewidth = LW) +
  geom_text(data = lab, aes(x = x + 60, y = disorder, label = label), hjust = 0, size = TXT(5.2), family = FONT, colour = INK) +
  scale_fill_manual(values = DISORDER_COLS, guide = "none") +
  scale_alpha_manual(values = c(`Found in atlas` = 1, `Not found` = 0.25), breaks = c("Found in atlas", "Not found"), name = NULL) +
  scale_x_continuous(limits = c(0, 5900), breaks = c(0, 1000, 2000, 3000), labels = c("0", "1,000", "2,000", "3,000"), expand = c(0, 0)) +
  annotate("segment", x = 0, xend = 3300, y = -Inf, yend = -Inf, linewidth = 0.3 * S) +   # axis line to the longest bar only
  guides(alpha = guide_legend(override.aes = list(fill = "grey35", colour = OUTLINE))) +
  labs(x = "Risk transcripts", y = NULL, title = if (NOHEAD) NULL else "Risk transcripts in the atlas") +
  theme_f5() +
  theme(axis.text.y = element_text(face = "bold", size = BASE), axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.line.x = element_blank(),
        legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, -1.5 * S, -8 * S),
        axis.title.x = element_text(hjust = 0.3), legend.key.spacing.x = unit(2 * S, "mm"), plot.margin = margin(0.5 * S, 1 * S, 0.5 * S, 0.5 * S))
out <- file.path(ROOT, "analysis/figures/fig5/fig5_panelA_atlas.pdf")
save_pdf_scaled(p, out, W, H, S); cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", out, W, H))
