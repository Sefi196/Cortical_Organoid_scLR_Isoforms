#!/usr/bin/env Rscript
# =============================================================================
# Fig. S2, REVISED 2026-12-10 (reviewer revision).
#   A how the annotated cell types were grouped into the broad cell types: one row per group (colour chip + name, then its cell
#      types), no cell numbers (the faceted cell-number version is kept as FigS2_replicate_composition_layout2_cellbars.pdf)
#   B  broad-group proportions per organoid (circle legend keys as Fig. 1F; cells per organoid are in Fig. 1C, so not repeated)
#   C  Jensen-Shannon divergence between every pair of the 8 organoids, broad cell types (left) and the 22 cell types of Fig. 1F (right;
#      the numbers in the text); same-age blocks outlined. Numbers: fig1E_replicate_composition_stats.R
#      (analysis/figures/fig1/fig1E_replicate_jsd_pairs.csv; base-2 JSD, 0-1). Layout 1 (A JSD | B bars / C brackets | D cells) is kept
#      as FigS2_replicate_composition_layout1.pdf.
# Replaces build_figS2_S3.R's S2 (merged-object UMAPs | grouping | cells per cell type; that PDF is kept as
# FigS2_celltypes_merged_umaps_2026-12-10.pdf). Data: figS2_S3_cache.rds (build_figS2_S3.R; 9,613 cells, = Fig 1 objects).
# Output (PDF only, one per panel): analysis/figures/figS2_S3/FigS2_celltype_grouping.pdf, FigS2_broad_celltypes_per_organoid.pdf,
#   FigS2_organoid_similarity_jsd.pdf (the combined FigS2_replicate_composition*.pdf are earlier layouts).
# Run from the project root (~20 s):  Rscript analysis/figures/figS2_S3/build_figS2_replicate_composition.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- getwd(); OUT_DIR_S2 <- file.path(ROOT, "analysis/figures/figS2_S3")
source(file.path(ROOT, "code/broad_celltype_groups.R"))
save_pdf_scaled <- function(p, out, W, H, S) {                     # draw at S x, shrink with Ghostscript (as build_figS2_S3.R, no auto-rotate)
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}
S <- 4; FONT <- "Arial"; BASE <- 6.5 * S; LW <- 0.25 * S; TXT <- function(pt) pt * S / .pt

celltype_colours <- c("aRG" = "#00B2F3", "aRG (cycling)" = "#00A6FF", "Subcortical progenitors" = "#7B96FF", "oRG" = "#00BFC4", "IPs" = "#00BADE",
  "Progenitors neurons" = "#00C1A7", "CFuPNs" = "#DB8E00", "DL PNs" = "#C79800", "Preplate/Subplate Neurons" = "#AEA200", "Newborn CFuPNs" = "#8FAA00",
  "Newborn DL PNs" = "#64B200", "CPNs" = "#F8766D", "Newborn CPNs" = "#EC8239", "IN progenitors" = "#B385FF", "Immature IN" = "#D874FD",
  "oRG/Astroglia" = "#00B81B", "Astroglia" = "#00BD5C", "Oligo progenitors" = "#00C085", "Cajal-Retzius" = "#EF67EB", "CH" = "#FF6B94",
  "pre-delaminating Neural Crest" = "#8C8C8C", "Unknown" = "#C8C8C8")
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")   # *PN: "Projection neurons"
lab_of <- function(x) ifelse(x %in% names(ct_lab), ct_lab[x], x)
broad_lab <- c(BROAD_LAB, Other = "Other")

C <- readRDS(file.path(OUT_DIR_S2, "figS2_S3_cache.rds")); md <- C$md
md[, org := sub("^org[_-]", "", sample)]; md[, age := paste(substr(org, 1, 1), fifelse(substr(org, 1, 1) == "1", "month", "months"))]
md[, broad := broad_group(celltype)]
ORG <- c("1A", "1B", "3A", "3B", "3C", "6A", "6B", "6C"); stopifnot(setequal(unique(md$org), ORG), nrow(md) == 9613)

theme_s <- function() theme_classic(base_family = FONT, base_size = BASE) +
  theme(axis.text = element_text(size = BASE - 0.8 * S, colour = "black"), axis.title = element_text(size = BASE - 0.5 * S),
        axis.line = element_line(linewidth = LW), axis.ticks = element_line(linewidth = LW),
        plot.title = element_text(size = BASE, face = "bold"), plot.subtitle = element_text(size = BASE - 1 * S, colour = "#4D4D4D"),
        legend.text = element_text(size = BASE - 1 * S), legend.title = element_text(size = BASE - 0.8 * S),
        strip.background = element_blank(), strip.text = element_text(size = BASE - 0.8 * S, face = "bold"))

# ---- C: JSD heatmaps ----------------------------------------------------------------------------------------------------------
P <- fread(file.path(ROOT, "analysis/figures/fig1/fig1E_replicate_jsd_pairs.csv"))
# sanity: the stats file was computed from the same 9,613 cells (fig1E counts) -> recompute two pairs from this cache
jsd <- function(a, b) { H <- function(p) { p <- p[p > 0]; -sum(p * log2(p)) }; p <- a / sum(a); q <- b / sum(b); H((p + q) / 2) - (H(p) + H(q)) / 2 }
tab <- dcast(md[, .N, by = .(org, celltype)], org ~ celltype, value.var = "N", fill = 0); M <- as.matrix(tab[, -1]); rownames(M) <- tab$org
stopifnot(abs(jsd(M["3A", ], M["3C", ]) - P[level == "celltype" & a == "3A" & b == "3C", jsd_bits]) < 1e-9,
          abs(jsd(M["1A", ], M["6C", ]) - P[level == "celltype" & a == "1A" & b == "6C", jsd_bits]) < 1e-9)
ix <- setNames(seq_along(ORG), ORG)
P[, `:=`(ia = ix[a], ib = ix[b])]
blocks <- data.table(lo = c(0.5, 2.5, 5.5), hi = c(2.5, 5.5, 8.5))
# one plot, two facets (broad | 22 cell types): fixed-aspect facets size and centre properly (two separate fixed-aspect plots did not)
LEVL <- c(broad = "Broad cell types", celltype = "22 cell types")
dd <- rbind(P[, .(level, col = ia, row = ib, v = jsd_bits)], P[, .(level, col = ib, row = ia, v = jsd_bits)])
dd[, `:=`(txt = ifelse(v < 0.01, "<0.01", sprintf("%.2f", v)), lev = factor(LEVL[level], levels = LEVL))]
dg <- CJ(lev = factor(LEVL, levels = LEVL), col = seq_along(ORG))[, row := col]
pC <- ggplot() +
  geom_tile(data = dd, aes(col, row, fill = v), colour = "white", linewidth = 0.3 * S) +
  geom_tile(data = dg, aes(col, row), fill = "#F2F2F2", colour = "white", linewidth = 0.3 * S) +
  geom_text(data = dd, aes(col, row, label = txt, colour = v > 0.55), size = TXT(4.3), family = FONT) +   # 2026-12-16: compact (was 5 pt, 165 x 72 mm)
  geom_rect(data = blocks, aes(xmin = lo, xmax = hi, ymin = lo, ymax = hi), fill = NA, colour = "black", linewidth = 0.35 * S) +
  facet_wrap(~lev, nrow = 1) +
  scale_fill_gradient(low = "#F7FBFF", high = "#08306B", limits = c(0, 1), breaks = c(0, 0.5, 1), name = "JSD") +
  scale_colour_manual(values = c(`FALSE` = "#1A1A1A", `TRUE` = "white"), guide = "none") +
  scale_x_continuous(breaks = seq_along(ORG), labels = ORG, position = "top", expand = c(0, 0)) +
  scale_y_reverse(breaks = seq_along(ORG), labels = ORG, expand = c(0, 0)) +
  coord_fixed() + labs(x = NULL, y = NULL, title = "Similarity of organoid compositions",
                       subtitle = "Jensen-Shannon divergence; 0 = identical, 1 = no shared cell types") +
  theme_void(base_family = FONT, base_size = BASE) +
  theme(plot.title = element_text(size = BASE, face = "bold", hjust = 0, margin = margin(b = 0.6 * S, unit = "mm")), plot.title.position = "plot",
        plot.subtitle = element_text(size = BASE - 1 * S, hjust = 0, margin = margin(b = 1.5 * S, unit = "mm")),
        strip.text = element_text(size = BASE - 0.5 * S, face = "bold", margin = margin(b = 1 * S, unit = "mm")), strip.placement = "outside",
        panel.spacing.x = unit(5 * S, "mm"), plot.margin = margin(0.5 * S, 0.5 * S, 0.5 * S, 0.5 * S, "mm"),
        axis.text = element_text(size = BASE - 1 * S, face = "bold"), axis.text.y = element_text(hjust = 1, margin = margin(r = 0.6 * S, unit = "mm")),
        axis.text.x.top = element_text(margin = margin(b = 0.6 * S, unit = "mm")),
        legend.title = element_text(size = BASE - 0.8 * S), legend.text = element_text(size = BASE - 1 * S),
        legend.key.width = unit(1.6 * S, "mm"), legend.key.height = unit(5 * S, "mm"), legend.box.spacing = unit(2 * S, "mm"))

# ---- B: broad-group proportions per organoid ---------------------------------------------------------------------------------------
LV <- c(BROAD_ORDER, "Other")
comp <- md[, .N, by = .(age, org, broad)][, pct := 100 * N / sum(N), by = org]
comp[, broad := factor(broad, levels = LV)]
ncell <- md[, .N, by = .(age, org)]
pB <- ggplot(comp, aes(org, pct, fill = broad)) +
  geom_col(width = 0.78, colour = "white", linewidth = 0.08 * S, key_glyph = "point") +
  facet_grid(~age, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = BROAD_COLS, labels = broad_lab, name = NULL) +
  scale_y_continuous(limits = c(0, 100.01), breaks = seq(0, 100, 25), expand = c(0, 0)) +   # cells per organoid: Fig. 1C
  labs(x = NULL, y = "% of cells", title = "Broad cell types per organoid") +
  guides(fill = guide_legend(ncol = 1, keyheight = unit(2.4 * S, "mm"), keywidth = unit(2.4 * S, "mm"),
                             override.aes = list(shape = 21, colour = NA, size = 2.4 * S, stroke = 0))) +
  theme_s() + theme(panel.spacing.x = unit(1.2 * S, "mm"), legend.key.spacing.y = unit(0.15 * S, "mm"),
                    legend.margin = margin(0, 0, 0, -1 * S, "mm"), axis.ticks.x = element_blank())

# ---- A: how the cell types were grouped ----
# one row per broad cell type: colour chip + name, then its annotated cell types (no cell numbers)
rows <- data.table(celltype = c(names(BROAD_MAP), BROAD_EXCLUDED))[celltype %in% md$celltype]
rows[, broad := broad_group(celltype)]
gtab <- rows[, .(members = paste(lab_of(celltype), collapse = ", ")), by = broad]
# FIGS2_COMBINED=1 (2026-12-15): narrower versions of this panel (B) and the broad bars (C) so they sit side by side under the marker
# dot plot (A) in the combined Fig. S2 (assemble_figS2_S3.R); writes FigS2B_/FigS2C_ files, the default outputs are unchanged.
COMB <- Sys.getenv("FIGS2_COMBINED") == "1"
gtab[, members := vapply(members, function(m) paste(strwrap(m, width = if (COMB) 38 else 46), collapse = "\n"), "")]
gtab[, nl := lengths(regmatches(members, gregexpr("\n", members))) + 1L]
GAPL <- 0.6                                                  # y: centre of each group's block of member lines (1 unit = 1 line)
gtab[, top := -(cumsum(c(0, head(nl, -1))) + (seq_len(.N) - 1) * GAPL)][, y := top - (nl - 1) / 2]
X_NAME <- 0.3; X_MEM <- if (COMB) 3.95 else 3.75
pA <- ggplot(gtab) +
  geom_rect(aes(xmin = 0, xmax = 0.17, ymin = y - 0.32, ymax = y + 0.32, fill = broad)) +
  geom_text(aes(X_NAME, y, label = broad_lab[broad]), hjust = 0, vjust = 0.5, size = TXT(6), family = FONT, fontface = "bold") +
  geom_text(aes(X_MEM, y, label = members), hjust = 0, vjust = 0.5, size = TXT(6), family = FONT, lineheight = 0.95) +
  scale_fill_manual(values = BROAD_COLS, guide = "none") +
  scale_x_continuous(limits = c(0, 10), expand = c(0, 0)) +
  scale_y_continuous(limits = c(min(gtab$top - gtab$nl) + 0.3, 0.6), expand = c(0, 0)) +
  labs(title = "Cell types grouped into broad cell types") +
  theme_void(base_family = FONT, base_size = BASE) +
  theme(plot.title = element_text(size = BASE, face = "bold", margin = margin(b = 1.5 * S, unit = "mm")), plot.title.position = "plot",
        plot.margin = margin(1 * S, 1 * S, 1 * S, 1 * S, "mm"))

# ---- output: every panel its own figure; names describe content until the manuscript numbering is set ----------------------------
pB <- pB + theme(plot.margin = margin(1 * S, 1 * S, 1 * S, 1 * S, "mm"))
pC <- pC + theme(plot.margin = margin(1 * S, 1 * S, 1 * S, 1 * S, "mm"))
OUTS <- list(list(pA, "FigS2_celltype_grouping.pdf", 95, 7 + 3.05 * (sum(gtab$nl) + GAPL * (nrow(gtab) - 1))),
             list(pB, "FigS2_broad_celltypes_per_organoid.pdf", 110, 62),
             list(pC, "FigS2_organoid_similarity_jsd.pdf", 104, 52))
H_A <- 7 + 3.05 * (sum(gtab$nl) + GAPL * (nrow(gtab) - 1))
if (COMB) OUTS <- list(list(pA, "FigS2B_celltype_grouping.pdf", 80, H_A), list(pB, "FigS2C_broad_celltypes_per_organoid.pdf", 100, max(62, H_A)))
for (o in OUTS) { out <- file.path(OUT_DIR_S2, o[[2]]); save_pdf_scaled(o[[1]], out, W = o[[3]], H = round(o[[4]], 1), S = S)
  cat("Wrote", out, sprintf("(%g x %.1f mm)\n", o[[3]], o[[4]])) }
