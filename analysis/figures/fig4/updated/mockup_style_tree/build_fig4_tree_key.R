#!/usr/bin/env Rscript
# =============================================================================
# One key for all Fig. 4 tree panels (D-F: QKI, RPS24, HIKESHI), 2026-12-18.
# Replaces the hand-made legend on our Affinity page, which still said "Constitutive / Lineage-specific (adv ...)" and
# had "Follows gene (adv >= +0.2)" (wrong range). Everything here mirrors build_gene_showcase.R:
#   * colour = mean expression in each pseudotime bin, scaled to the feature's highest bin (EXPR_PALETTE);
#   * dot size = % of cells in the bin expressing the feature; ggplot's area scale over DOT_SIZE_RANGE c(0.35, 3.3), drawn at the
#     scale the trees have on the page (titles 6.9 pt in the source, 5.3-5.8 pt on the page -> x 0.82);
#   * panel shading = the tints the page actually uses (sampled from the PDF): increased #FBEBEB, follows gene #FAF9F9, reduced #F0F2F8,
#     with the badge each panel carries (left-pointing triangle = reduced, "=" = follows gene, right-pointing triangle + tip = increased);
#   * star = novel (Bambu) isoform; tau and relative specificity defined as in the text.
# Output (PDF only): analysis/figures/fig4/updated/mockup_style_tree/fig4_tree_key.pdf (172 x 19 mm). Run from the project root (<1 min).
# Drawn at 4x and shrunk with Ghostscript (cairo_pdf mangles 5-6 pt text).
# =============================================================================
suppressPackageStartupMessages(library(grid))
ROOT <- getwd(); OUT_DIR_KEY <- file.path(ROOT, "analysis/figures/fig4/updated/mockup_style_tree")
W <- 172; H <- 19; S <- 4                      # mm; drawing scale
FONT <- "Arial"; SYM <- "DejaVu Sans"          # Arial (= Liberation Sans here) has no right-pointing triangle or star
PAGE_SCALE <- 0.82                             # source tree panels -> page
EXPR_PALETTE <- c("#FFF7EC", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000")
DOT_SIZE_RANGE <- c(0.35, 3.3)
TINT <- c(increased = "#FBEBEB", follows = "#FAF9F9", reduced = "#F0F2F8")
BADGE_COL <- c(increased = "#8E1C1C", follows = "#828080", reduced = "#214E86")
INK <- "#2C2C2C"; GREY <- "#5A5A5A"
HEAD_PT <- 6.5; ITEM_PT <- 6; NOTE_PT <- 5.4

save_pdf_scaled <- function(draw, out, W, H, S) {
  big <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(big, width = W * S / 25.4, height = H * S / 25.4, family = FONT)
  draw(); invisible(dev.off())
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}

txt <- function(label, x, y, pt = ITEM_PT, face = "plain", col = INK, hjust = 0, vjust = 0.5, family = FONT)
  grid.text(label, x = unit(x, "native"), y = unit(y, "native"), hjust = hjust, vjust = vjust,
            gp = gpar(fontsize = pt * S, fontface = face, col = col, fontfamily = family))
# ggplot's geom_point(shape = 21) at a given ggplot size / stroke, so the key dots are the tree dots
ggdot <- function(x, y, size, fill, stroke = 0.12) {
  size <- size * PAGE_SCALE * S; stroke <- stroke * PAGE_SCALE * S
  grid.points(x = unit(x, "native"), y = unit(y, "native"), pch = 21,
              gp = gpar(fontsize = size * ggplot2::.pt + stroke * ggplot2::.stroke / 2, lwd = stroke * ggplot2::.stroke / 2,
                        col = "grey30", fill = fill))
}
area_size <- function(pct) DOT_SIZE_RANGE[1] + sqrt(pct / 100) * diff(DOT_SIZE_RANGE)   # scale_size_continuous (area palette)

draw_key <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, W), yscale = c(0, H)))
  Y_HEAD <- H - 2.2; ROW <- 3.55

  # 1. colour
  x1 <- 1
  txt("Mean expression", x1, Y_HEAD, HEAD_PT, "bold")
  grid.raster(matrix(colorRampPalette(EXPR_PALETTE)(256), nrow = 1), x = unit(x1, "native"), y = unit(Y_HEAD - 5.2, "native"),
              width = unit(26, "native"), height = unit(2.6, "native"), hjust = 0, interpolate = TRUE)
  grid.rect(x = unit(x1, "native"), y = unit(Y_HEAD - 5.2, "native"), width = unit(26, "native"), height = unit(2.6, "native"),
            hjust = 0, gp = gpar(fill = NA, col = "grey65", lwd = 0.25 * S))
  txt("low", x1, Y_HEAD - 8.6, ITEM_PT, col = GREY); txt("high", x1 + 26, Y_HEAD - 8.6, ITEM_PT, col = GREY, hjust = 1)
  txt("scaled to each panel's highest bin", x1, Y_HEAD - 12.4, NOTE_PT, col = GREY)

  # 2. size
  x2 <- 38
  txt("% of cells expressing", x2, Y_HEAD, HEAD_PT, "bold")
  pcts <- c(25, 50, 75, 100); xs <- x2 + 2.2 + c(0, 7.2, 14.4, 21.6)
  for (i in seq_along(pcts)) {
    ggdot(xs[i], Y_HEAD - 5.2, area_size(pcts[i]), "#D7301F")
    txt(paste0(pcts[i], "%"), xs[i], Y_HEAD - 8.6, ITEM_PT, col = GREY, hjust = 0.5)
  }
  txt("each dot is one pseudotime bin", x2, Y_HEAD - 12.4, NOTE_PT, col = GREY)

  # 3. shading = relative specificity group
  x3 <- 76
  txt("Relative specificity (isoform \u03c4 \u2212 gene \u03c4)", x3, Y_HEAD, HEAD_PT, "bold")
  grp <- data.frame(key = c("increased", "follows", "reduced"), glyph = c("\u25B6", "=", "\u25C4"),
                    lab = c("Increased specificity (\u2265 0.2)", "Follows gene (\u22120.2 to 0.2)", "Reduced specificity (\u2264 \u22120.2)"))
  for (i in seq_len(nrow(grp))) {
    y <- Y_HEAD - 4.1 - (i - 1) * ROW
    grid.rect(x = unit(x3, "native"), y = unit(y, "native"), width = unit(8, "native"), height = unit(3.0, "native"), hjust = 0,
              gp = gpar(fill = TINT[[grp$key[i]]], col = "grey72", lwd = 0.25 * S))
    txt(grp$glyph[i], x3 + 4, y, if (grp$glyph[i] == "=") 7.5 else 5.2, "bold", BADGE_COL[[grp$key[i]]], hjust = 0.5,
        family = if (grp$glyph[i] == "=") FONT else SYM)
    txt(grp$lab[i], x3 + 9.6, y, ITEM_PT)
  }

  # 4. symbols and abbreviations
  x4 <- 127
  txt("Symbols", x4, Y_HEAD, HEAD_PT, "bold")
  sym <- data.frame(g = c("\u25B6", "\u2605", "\u03c4", ""),
                    fam = c(SYM, SYM, FONT, FONT),
                    col = c(BADGE_COL[["increased"]], INK, INK, INK),
                    lab = c("Tip where the isoform is highest", "Novel isoform",
                            "Specificity across the 7 segments", "Tips: CFu, CFuPN; Ast, astroglia"))
  for (i in seq_len(nrow(sym))) {
    y <- Y_HEAD - 4.1 - (i - 1) * ROW * 0.92
    if (nzchar(sym$g[i])) txt(sym$g[i], x4 + 1.4, y, if (sym$g[i] == "\u03c4") ITEM_PT + 0.6 else 5.6, "bold", sym$col[i], hjust = 0.5,
                              family = sym$fam[i])
    txt(sym$lab[i], x4 + if (nzchar(sym$g[i])) 4 else 0, y, ITEM_PT)
  }
  popViewport()
}

out <- file.path(OUT_DIR_KEY, "fig4_tree_key.pdf")
save_pdf_scaled(draw_key, out, W, H, S)
cat(sprintf("Wrote %s (%g x %g mm)\n", out, W, H))
