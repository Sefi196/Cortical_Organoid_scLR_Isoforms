#!/usr/bin/env Rscript
# Fig 3 panel E: how sister isoforms of the same gene behave along each lineage. Every pair of temporally associated
# isoforms of a gene (49a) is a same-module pair or a different-module pair; the divergent pairs (42a set: weakly or negatively
# correlated curves, >= 2-fold divergence) are a SUBSET of the different-module pairs (all 2,494 are different-module).
# Built to its assembly slot (PANEL_W_MM x PANEL_H_MM), Fig 2 / Fig 4 style. Output (PDF only): fig3_panelE_sister_classes.pdf
# Revision history: 2 (2026-10-20) wide/short for the single-column-D layout; 3 (2026-10-21) numbers on every segment, pair
#   totals; 4 divergent drawn as a hatched slice inside the different-module segment (hand-drawn hatching, no ggpattern).
# Revision 6 (key as one row, not a stack; palette = option 3 of the swatch sheet, grey / rose / deep red, with the divergent
#   slice hatched): the key is its own strip above the bars, laid out
#   in mm; the hatch slope is set from the panel's physical size so it stays ~55 degrees at any slot size. Shared with F and G.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(file.path(".",
                 "analysis/figures/fig3/updated/fig3_pdf_helpers.R"))
ROOT <- "."
SIS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis",
                 "exploration/sister_isoforms")
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
W <- as.numeric(Sys.getenv("PANEL_W_MM", "62")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "52"))
S <- 4
FONT <- "Arial"; BASE <- 6 * S; TXT <- function(pt) pt * S / .pt; OUTLINE <- "#4a4a4a"; LW <- 0.25 * S; INK <- "#1A1A1A"
COL_SAME <- "#D4D4D4"; COL_DIFF <- "#F2B8A8"; COL_DIV <- "#B2182B"           # as panels F and G
LIN <- c(CFuPN = "CFuPN", CPN = "CPN", Astroglia = "Astroglia", GlialPrec = "OPC")   # 2026-12-16: GlialPrec branch shown as "OPC"
BAR_H <- 0.62; KEY_H_MM <- 5.5

p49 <- fread(file.path(SIS, "49a_pair_structure_all_pairs.csv"), select = c("lineage", "pair_type", "divergent"))
stopifnot(!any(p49$divergent & p49$pair_type == "same-module"))           # divergent is a subset of different-module
d <- p49[, .(n = .N, same = 100 * mean(pair_type == "same-module"), div = 100 * mean(divergent)), by = lineage]
d[, `:=`(diff = 100 - same, y = length(LIN) + 1 - match(lineage, names(LIN)))]
d[, lab := sprintf("%s\n%s pairs", LIN[lineage], format(n, big.mark = ","))]

# hatch lines inside a rectangle (data units); k = rise per x unit, sp = spacing along x
hatch <- function(x0, x1, y0, y1, k, sp) {
  h <- y1 - y0; cs <- seq(x0 - h / k, x1, by = sp)
  rbindlist(lapply(cs, function(c) { xs <- max(c, x0); xe <- min(c + h / k, x1); if (xs >= xe) return(NULL)
    data.table(x = xs, xend = xe, y = y0 + (xs - c) * k, yend = y0 + (xe - c) * k) }))
}
# physical scale of the bar plot: x 0-100 over ~(W - 24) mm, y 0.5-4.5 over ~(H - KEY_H_MM - 9) mm
mm_x <- (W - 24) / 100; mm_y <- (H - KEY_H_MM - 9) / 4
K <- tan(55 * pi / 180) * mm_x / mm_y; SP <- 0.75 / mm_x
H_LINES <- rbindlist(lapply(seq_len(nrow(d)), function(i) hatch(100 - d$div[i], 100, d$y[i] - BAR_H / 2, d$y[i] + BAR_H / 2, K, SP)))

bars <- ggplot() +
  geom_rect(data = d, aes(xmin = 0, xmax = same, ymin = y - BAR_H / 2, ymax = y + BAR_H / 2), fill = COL_SAME, colour = OUTLINE, linewidth = LW) +
  geom_rect(data = d, aes(xmin = same, xmax = 100, ymin = y - BAR_H / 2, ymax = y + BAR_H / 2), fill = COL_DIFF, colour = OUTLINE, linewidth = LW) +
  geom_segment(data = H_LINES, aes(x = x, xend = xend, y = y, yend = yend), colour = COL_DIV, linewidth = 0.25 * S) +
  geom_rect(data = d, aes(xmin = 100 - div, xmax = 100, ymin = y - BAR_H / 2, ymax = y + BAR_H / 2), fill = NA, colour = COL_DIV, linewidth = LW * 1.2) +
  geom_text(data = d[same >= 12], aes(x = same / 2, y = y, label = sprintf("%.0f%%", same)), size = TXT(5.5), family = FONT, colour = INK) +
  geom_text(data = d[diff >= 12], aes(x = same + (diff - div) / 2, y = y, label = sprintf("%.0f%%", diff)), size = TXT(5.5), family = FONT, colour = INK) +
  geom_text(data = d, aes(x = 101.5, y = y, label = sprintf("%.0f%%", div)), hjust = 0, size = TXT(5.5), family = FONT, colour = COL_DIV, fontface = "bold") +
  scale_y_continuous(breaks = d$y, labels = d$lab, expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0), breaks = c(0, 50, 100), labels = function(x) paste0(x, "%")) +
  coord_cartesian(xlim = c(0, 100), ylim = c(0.5, length(LIN) + 0.5), clip = "off") +
  labs(x = "Sister isoform pairs", y = NULL) +
  theme_classic(base_family = FONT, base_size = BASE) +
  theme(axis.text = element_text(size = BASE - 0.5 * S, colour = "black", lineheight = 0.9), axis.text.x = element_text(size = BASE - S),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.x = element_line(linewidth = 0.3 * S), axis.ticks.x = element_line(linewidth = 0.3 * S),
        axis.ticks.length = unit(1.4 * S, "pt"), axis.title.x = element_text(size = BASE - S, margin = margin(t = S)),
        plot.margin = margin(S, 14 * S, 0, S))

# key: one row, laid out in mm across the whole panel width
items <- data.table(label = c("Same module", "Different module", "Divergent"), fill = c(COL_SAME, COL_DIFF, COL_DIFF),
                    hatched = c(FALSE, FALSE, TRUE))
items[, w := 2.8 + 0.9 + nchar(label) * 1.12 + 2.6]                       # key + gap + text + spacing (mm, 5.5 pt Arial)
items[, x0 := 0.5 + cumsum(c(0, head(w, -1)))]
if (max(items$x0 + items$w) > W) warning("key wider than the panel")
KY <- KEY_H_MM / 2
key_h <- items[hatched == TRUE, hatch(x0, x0 + 2.8, KY - 1.1, KY + 1.1, tan(55 * pi / 180), 0.7)]
key <- ggplot(items) +
  geom_rect(aes(xmin = x0, xmax = x0 + 2.8, ymin = KY - 1.1, ymax = KY + 1.1, fill = fill), colour = OUTLINE, linewidth = LW) +
  geom_segment(data = key_h, aes(x = x, xend = xend, y = y, yend = yend), colour = COL_DIV, linewidth = 0.25 * S) +
  geom_rect(data = items[hatched == TRUE], aes(xmin = x0, xmax = x0 + 2.8, ymin = KY - 1.1, ymax = KY + 1.1), fill = NA, colour = COL_DIV, linewidth = LW * 1.2) +
  geom_text(aes(x = x0 + 2.8 + 0.9, y = KY, label = label), hjust = 0, size = TXT(5.5), family = FONT, colour = INK) +
  scale_fill_identity() + coord_cartesian(xlim = c(0, W), ylim = c(0, KEY_H_MM), expand = FALSE, clip = "off") +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
p <- bars / wrap_elements(full = key) + plot_layout(heights = c(H - KEY_H_MM, KEY_H_MM))   # key below; full width
out <- file.path(OUT, "fig3_panelE_sister_classes.pdf")
save_pdf_scaled(p, out, W, H, S)
cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", out, W, H))
print(d[, .(lineage, n, same = round(same, 1), different = round(diff, 1), divergent_within_different = round(div, 1))])
