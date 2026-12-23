#!/usr/bin/env Rscript
# Fig 3 panel F, revision 2 (2026-10-21). Same numbers as before (exploration script 60, 60b_structure_vs_chance_8.csv; no SQANTI
# coding calls); the point is that same-module sisters are structurally alike and divergent sisters are not.
#   one facet per pair class (grey strip, as IsoformSwitchAnalyzeR's comparison strip): same module | different module, not
#   divergent | divergent; shared x scale so the facets compare directly;
#   one row per structural difference, ordered by the divergent effect (largest at the top);
#   dot + 95% bootstrap CI = observed minus the within-gene chance rate (random sister pairs of the same genes), in percentage
#   points; dashed line = chance; filled dot = Holm-adjusted p < 0.05, open dot = not significant. (geom_errorbarh is deprecated in
#   ggplot2 4.0 but still draws correctly.)
# Revision 3 (2026-12-17):
#   no colour at all. Pair class = plain grey facet header; dots grey (#9E9E9E) when
#   Holm-adjusted p < 0.05 and open when not, the same in every facet. The middle facet is labelled "(not divergent)" because,
#   unlike panel E's different-module bar, it excludes the divergent pairs. Old version: *_classcolour_dots_2026-12-17.R/.pdf.
# Revision 1 (consequence-summary bars) replaced. Built to its assembly slot (PANEL_W_MM x PANEL_H_MM).
# Output (PDF only): fig3_panelF_structure_consequences.pdf
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- "."
source(file.path(ROOT, "analysis/figures/fig3/updated/fig3_pdf_helpers.R"))
SIS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis",
                 "exploration/sister_isoforms")
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
W <- as.numeric(Sys.getenv("PANEL_W_MM", "110")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "52"))
S <- 4
FONT <- "Arial"; BASE <- 6 * S; INK <- "#1A1A1A"; MUTED <- "#5A5A5A"
GROUPS <- c("same-module", "different-module", "divergent")
SIG_FILL <- "#9E9E9E"   # significant dots: mid grey
COL <- c(`same-module` = "#9E9E9E", `different-module` = "#E8907C", divergent = "#B2182B")   # E's grey / rose / deep red, darkened for dots
SHORT <- c(alt_3end = "Alternative 3′ end", alt_tss = "Alternative TSS", utr5_differs = "5′UTR length",
           utr3_differs = "3′UTR length", exon_differs = "Exon number", diff_protein = "Protein sequence",
           diff_protein_or_coding = "Protein or coding potential", productive_vs_nmd = "Productive vs NMD")

res <- fread(file.path(SIS, "60b_structure_vs_chance_8.csv"))
stopifnot(setequal(res$group, GROUPS), setequal(res$feature, names(SHORT)))
p49 <- fread(file.path(SIS, "49a_pair_structure_all_pairs.csv"), select = c("pair_type", "divergent"))   # same counts as panel E
n_lab <- p49[, .N, by = .(group = fifelse(divergent, "divergent", pair_type))]
strip <- setNames(sprintf("%s\n%s pairs", c("Same module", "Different module\n(not divergent)", "Divergent"),
                          format(n_lab$N[match(GROUPS, n_lab$group)], big.mark = ",")), GROUPS)
ord <- res[group == "divergent"][order(effect_pp), feature]                       # bottom -> top
res[, `:=`(feature = factor(feature, ord), group = factor(group, GROUPS), sig = p_holm < 0.05)]

p <- ggplot(res, aes(y = feature)) +
  geom_vline(xintercept = 0, linetype = "22", linewidth = 0.3 * S, colour = MUTED) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.32, linewidth = 0.3 * S, colour = INK) +
  geom_point(aes(x = effect_pp, fill = sig), shape = 21, size = 1.25 * S, stroke = 0.3 * S, colour = INK) +
  scale_fill_manual(values = c(`TRUE` = SIG_FILL, `FALSE` = "white"), guide = "none") +
  scale_y_discrete(labels = SHORT) +
  scale_x_continuous(breaks = c(-2, 0, 2, 4, 6, 8), limits = c(-3, 8.6), expand = c(0, 0)) +
  facet_wrap(~ group, nrow = 1, labeller = as_labeller(strip)) +
  labs(x = "Difference from chance (percentage points)\n← more alike        less alike →",
       y = "Structural difference between sisters") +
  theme_bw(base_family = FONT, base_size = BASE) +
  theme(panel.grid = element_blank(), panel.border = element_rect(colour = "grey35", linewidth = 0.3 * S),
        strip.background = element_rect(fill = "grey85", colour = "grey35", linewidth = 0.3 * S),
        strip.text = element_text(size = BASE - 0.8 * S, colour = INK, lineheight = 0.95, margin = margin(0.8 * S, 0, 0.8 * S, 0)),
        axis.text.y = element_text(size = BASE - 0.5 * S, colour = INK), axis.text.x = element_text(size = BASE - 1.2 * S, colour = INK),
        axis.title.x = element_text(size = BASE - S, colour = INK, lineheight = 1.05, margin = margin(t = S)),
        axis.title.y = element_text(size = BASE - S, colour = INK, margin = margin(r = S)),
        axis.ticks = element_line(linewidth = 0.3 * S, colour = "grey35"), axis.ticks.length = unit(1.2 * S, "pt"),
        panel.spacing.x = unit(1.6 * S, "mm"), plot.margin = margin(S, 2 * S, S, S))
# key, one row above the facets, laid out in mm
KEY_H_MM <- 5; KY <- KEY_H_MM / 2
kx <- c(1, 31, 51, 65)                                                           # filled dot | open dot | CI | chance
key <- ggplot() +
  annotate("point", x = kx[1] + 1, y = KY, shape = 21, size = 1.25 * S, stroke = 0.3 * S, colour = INK, fill = SIG_FILL) +
  annotate("text", x = kx[1] + 2.8, y = KY, label = "Holm-adjusted p < 0.05", hjust = 0, size = (BASE - S) / .pt, family = FONT, colour = INK) +
  annotate("point", x = kx[2] + 1, y = KY, shape = 21, size = 1.25 * S, stroke = 0.3 * S, colour = INK, fill = "white") +
  annotate("text", x = kx[2] + 2.8, y = KY, label = "not significant", hjust = 0, size = (BASE - S) / .pt, family = FONT, colour = INK) +
  annotate("segment", x = kx[3], xend = kx[3] + 4, y = KY, yend = KY, linewidth = 0.3 * S, colour = INK) +
  annotate("segment", x = kx[3] + c(0, 4), xend = kx[3] + c(0, 4), y = KY - 0.6, yend = KY + 0.6, linewidth = 0.3 * S, colour = INK) +
  annotate("text", x = kx[3] + 5.5, y = KY, label = "95% CI", hjust = 0, size = (BASE - S) / .pt, family = FONT, colour = INK) +
  annotate("segment", x = kx[4] + 1, xend = kx[4] + 1, y = KY - 1.3, yend = KY + 1.3, linetype = "22", linewidth = 0.3 * S, colour = MUTED) +
  annotate("text", x = kx[4] + 2.6, y = KY, label = "chance (random sister pairs)", hjust = 0, size = (BASE - S) / .pt,
           family = FONT, colour = INK) +
  coord_cartesian(xlim = c(0, W), ylim = c(0, KEY_H_MM), expand = FALSE, clip = "off") + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
p <- p / wrap_elements(full = key) + plot_layout(heights = c(H - KEY_H_MM, KEY_H_MM))   # key below
out <- file.path(OUT, "fig3_panelF_structure_consequences.pdf")
save_pdf_scaled(p, out, W, H, S)
cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", out, W, H))
print(dcast(res, feature ~ group, value.var = "effect_pp"))
