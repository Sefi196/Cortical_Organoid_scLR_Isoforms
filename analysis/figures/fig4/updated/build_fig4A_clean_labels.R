#!/usr/bin/env Rscript
# =============================================================================
# Fig. 4A rebuilt without label boxes (2026-12-16). In our assembled Figure 4 the ggrepel label boxes no longer fitted their text
# (the panel went through a layout program in a different font), so boxes sat off their genes. Here:
#   * same data, filter and tails as create_figure4_updated.R (pct_detecting >= 5, mean_expr_detecting >= 0.2, tails at +/-0.2;
#     32,115 isoforms: 340 / 29,847 / 1,928), same 0.01 bins, zone colours and our 10 labelled isoforms;
#   * each label is plain coloured text placed RIGHT NEXT TO ITS OWN POINT (no box, no leader line), with a thin white halo; points are
#     staggered in height so that no stem passes through another label (left tail: labels to the right, the rightmost point lowest;
#     right tail: labels to the left, the leftmost point lowest);
#   * drawn at the size panel A occupies in our Figure 4 (129 x 69.5 mm), y-axis title and tick labels inside the page;
#   * novel isoform labelled "BambuTx9799 / HIKESHI" (was "BambuTx9799-HIKESHI / HIKESHI").
# 2026-12-18: zone heads "Reduced specificity" / "Follows gene" / "Increased specificity"
#   (were "Constitutive isoforms" / "Follows gene-level" / "Lineage-specific isoforms"); x axis "Relative specificity (isoform τ − gene τ)"
#   (was "Specificity advantage (isoform Tau - gene Tau)").
# Output (PDF only): analysis/figures/fig4/updated/fig4_panelA_clean_labels.pdf. Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
ROOT <- getwd(); OUT_DIR_F4A <- file.path(ROOT, "analysis/figures/fig4/updated")
W <- as.numeric(Sys.getenv("PANEL_W_MM", "129")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "69.5"))

save_pdf_scaled <- function(p, out, W, H, S) {        # draw at S x size, then shrink with Ghostscript (cairo_pdf mangles 5-6 pt text)
  big <- tempfile(fileext = ".pdf")
  ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}

a <- as.data.table(readRDS(file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/atlas_phase2_no_mt_iso_renormalized.rds")))
d <- a[pct_detecting >= 5 & mean_expr_detecting >= 0.2 & !is.na(specificity_advantage)]
TH <- 0.2
n_left <- sum(d$specificity_advantage <= -TH); n_right <- sum(d$specificity_advantage >= TH); n_mid <- nrow(d) - n_left - n_right
stopifnot(nrow(d) == 32115, n_left == 340, n_right == 1928)
X_MIN <- -0.6; X_MAX <- 0.9; BIN <- 0.01
brk <- seq(X_MIN, X_MAX, by = BIN)
h <- hist(d[specificity_advantage >= X_MIN & specificity_advantage <= X_MAX, specificity_advantage], breaks = brk, plot = FALSE,
          right = FALSE, include.lowest = TRUE)
hist_df <- data.table(xmin = head(h$breaks, -1), xmax = tail(h$breaks, -1), count = h$counts)[
  , side := fifelse(xmax <= -TH + 1e-9, "left", fifelse(xmin >= TH - 1e-9, "right", "middle"))]
Y_MAX <- 6000; stopifnot(max(hist_df$count) < Y_MAX * 0.8)

# our labelled isoforms (Figure 4 as assembled, 2026-12-16); y = point height (count units); lab_side = where the text sits
LAB <- data.table(
  tid  = c("ENST00000689690", "ENST00000638782", "ENST00000777158", "ENST00000700187", "ENST00000361758", "ENST00000640552",
           "BambuTx9799", "ENST00000645440", "ENST00000464716", "ENST00000360830"),
  y    = c(700, 1500, 2300, 3100, 3900, 3000, 700, 1500, 2300, 3100),
  lab_side = c("right", "right", "right", "right", "left", "left", "left", "left", "left", "left"))
d[, tid := sub("\\.[0-9]+$", "", sub("-[^-]*$", "", transcript_id))]
LAB <- merge(LAB, d[, .(tid, transcript_id, gene_symbol, adv = specificity_advantage)], by = "tid", sort = FALSE)
stopifnot(nrow(LAB) == 10)
LAB[, side := fifelse(adv <= -TH, "left", fifelse(adv >= TH, "right", "middle"))]
LAB[, label := paste0(tid, "\n", gene_symbol)]
print(LAB[order(adv), .(tid, gene_symbol, adv = round(adv, 3), y, lab_side)])
# the GFAP label (left of its point at y = 3,000) must sit above the bars it crosses
gfap <- LAB[gene_symbol == "GFAP"]
stopifnot(hist_df[xmax > gfap$adv - 0.21 & xmin < gfap$adv - 0.01, max(count)] < gfap$y - 350)

COL <- c(left = "#4E79A7", middle = "grey30", right = "#E15759"); BG <- c(left = "#EAF3FA", middle = "grey97", right = "#FDECEC")
S <- 4; FONT <- "Arial"; PT <- function(pt) pt / .pt * S; OFF <- 0.012
zones <- data.table(xmin = c(X_MIN, -TH, TH), xmax = c(-TH, TH, X_MAX), side = c("left", "middle", "right"),
                    head = c(sprintf("Reduced specificity\n%s isoforms (%.1f%%)", format(n_left, big.mark = ","), 100 * n_left / nrow(d)),
                             sprintf("Follows gene\n%s isoforms (%.1f%%)", format(n_mid, big.mark = ","), 100 * n_mid / nrow(d)),
                             sprintf("Increased specificity\n%s isoforms (%.1f%%)", format(n_right, big.mark = ","), 100 * n_right / nrow(d))))
p <- ggplot() +
  geom_rect(data = zones, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = Y_MAX, fill = I(BG[side]))) +
  geom_vline(xintercept = c(-TH, TH), colour = "grey45", linewidth = 0.3 * S / 2.13, linetype = "dotted") +
  geom_rect(data = hist_df, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = count, fill = I(COL[side]))) +
  geom_text(data = zones, aes(x = (xmin + xmax) / 2, y = Y_MAX * 0.955, label = head), vjust = 1, size = PT(6.3), fontface = "bold",
            colour = "grey20", family = FONT, lineheight = 0.95) +
  geom_segment(data = LAB, aes(x = adv, xend = adv, y = 0, yend = y, colour = I(COL[side])), linewidth = 0.35 * S / 2.13) +
  geom_point(data = LAB, aes(x = adv, y = y, colour = I(COL[side])), size = 1.25 * S) +
  geom_text_repel(data = LAB, aes(x = adv + fifelse(lab_side == "right", OFF, -OFF), y = y, label = label, colour = I(COL[side]),
                                  hjust = fifelse(lab_side == "right", 0, 1)),
                  vjust = 0.5, size = PT(5), family = FONT, lineheight = 0.9, bg.colour = "white", bg.r = 0.12,
                  force = 0, force_pull = 0, max.iter = 0, max.time = 0, max.overlaps = Inf, min.segment.length = Inf, seed = 1) +
  scale_x_continuous(breaks = seq(-0.6, 0.8, 0.2), labels = function(x) sub("^0\\.0$|^-0\\.0$", "0", sprintf("%.1f", x)),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(0, Y_MAX, 2000), labels = scales::comma, expand = expansion(mult = 0)) +
  coord_cartesian(xlim = c(X_MIN, X_MAX), ylim = c(0, Y_MAX), clip = "off") +
  labs(x = "Relative specificity (isoform \u03c4 \u2212 gene \u03c4)", y = "Number of isoforms") +
  theme_classic(base_family = FONT, base_size = 7 * S) +
  theme(axis.line = element_line(linewidth = 0.4 * S / 2.13, colour = "black"), axis.ticks = element_line(linewidth = 0.4 * S / 2.13, colour = "black"),
        axis.ticks.length = unit(1 * S, "mm"),
        axis.text = element_text(size = 6.2 * S, colour = "black"), axis.title = element_text(size = 7 * S, colour = "black"),
        axis.title.x = element_text(margin = margin(t = 1.2 * S, unit = "mm")), axis.title.y = element_text(margin = margin(r = 1.2 * S, unit = "mm")),
        plot.margin = margin(2.2 * S, 2 * S, 1 * S, 1 * S, "mm"))
out <- file.path(OUT_DIR_F4A, "fig4_panelA_clean_labels.pdf")
save_pdf_scaled(p, out, W, H, S)
cat(sprintf("Wrote %s (%g x %g mm)\n", out, W, H))
