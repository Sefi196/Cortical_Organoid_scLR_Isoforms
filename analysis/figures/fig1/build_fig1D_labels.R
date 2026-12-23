#!/usr/bin/env Rscript
# =============================================================================
# Fig 1D labels on our own UMAPs (2026-12-10). fig1D_strip_user_umaps.py made Figure1_user_D_base.pdf (our panel D with all text and
# the old leader lines removed) and fig1D_user_points.csv (the 9,613 dots: centre in page pt, fill colour).
# Here: (1) register the dots to the cell coordinates (fig1DE_cache.rds, per-stage umap.harm): page x = a + s u1, page y = b - s u2, fitted
# per time point from the ranges and CHECKED (every cell within 0.05 pt of a dot; one fill colour per cell type); (2) one label per cell
# type at its densest point (2-D kernel density peak), names as Fig. S2 ("Projection neurons"); labels
# pushed off the dots with ggrepel (thin leader line when a label sits away from its cluster); (3) titles and UMAP 1 / UMAP 2 redrawn
# at our positions and sizes (Arial = Liberation Sans). Output: a transparent overlay, exactly the size of the panel-D band
# (595.44 x 168 pt, page y 302-470 pt), laid over the base by build_figure1_assembly.R.
# Output: analysis/figures/fig1/Fig1D_label_overlay.pdf, fig1D_label_positions.csv. Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
ROOT <- getwd(); D <- file.path(ROOT, "analysis/figures/fig1")
pts <- fread(file.path(D, "fig1D_user_points.csv")); cc <- readRDS(file.path(D, "fig1DE_cache.rds"))
D_TOP <- 302; D_BOTTOM <- 470; PW <- 595.44                 # panel-D band shown in the figure (pt from the top): titles to "UMAP 1"
S <- 4; FONT <- "Arial"; TXT <- function(pt) pt * S / .pt
save_pdf_scaled <- function(p, out, W, H, S) {        # draw at S x, shrink with Ghostscript (cairo_pdf mangles small text otherwise)
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf, bg = "transparent")
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")
lab_of <- function(x) unname(ifelse(x %in% names(ct_lab), ct_lab[x], x))

# ---- (1) register dots <-> cells, per time point ----
pts[, age := fifelse(x_pt < 200, "1 month", fifelse(x_pt < 430, "3 months", "6 months"))]
stopifnot(identical(pts[, .N, keyby = age]$N, cc[, .N, keyby = age]$N))
REG <- rbindlist(lapply(c("1 month", "3 months", "6 months"), function(a) {
  p <- pts[age == a]; d <- cc[age == a]
  sx <- diff(range(p$x_pt)) / diff(range(d$u1)); sy <- diff(range(p$y_pt_top)) / diff(range(d$u2))
  data.table(age = a, sx = sx, sy = sy, ax = min(p$x_pt) - sx * min(d$u1), by = max(p$y_pt_top) + sy * min(d$u2)) }))
print(REG)
stopifnot(all(abs(REG$sx / REG$sy - 1) < 0.002))                                # same scale on both axes (coord_equal), as expected
cc <- merge(cc, REG, by = "age"); cc[, `:=`(X = ax + sx * u1, Y = by - sy * u2)]
chk <- rbindlist(lapply(unique(cc$age), function(a) {                          # every cell on a dot; dot colour = cell type
  p <- pts[age == a]; d <- cc[age == a]
  nn <- vapply(seq_len(nrow(d)), function(i) { k <- which.min((p$x_pt - d$X[i])^2 + (p$y_pt_top - d$Y[i])^2)
    c(sqrt((p$x_pt[k] - d$X[i])^2 + (p$y_pt_top[k] - d$Y[i])^2), k) }, c(0, 0))
  data.table(age = a, celltype = d$celltype, dist = nn[1, ], cmyk = p$cmyk[nn[2, ]]) }))
cat(sprintf("registration: max distance cell -> nearest dot %.3f pt (median %.3f)\n", max(chk$dist), median(chk$dist)))
col_per_ct <- chk[, .(n_colours = uniqueN(cmyk), main_share = max(table(cmyk)) / .N), by = celltype]
print(col_per_ct[order(main_share)][1:5])
stopifnot(max(chk$dist) < 0.05, all(col_per_ct$main_share > 0.95))

# ---- (2) label positions: densest point of each cell type, in page pt ----
lp <- cc[, {
  if (.N < 5) { i <- which.min((u1 - median(u1))^2 + (u2 - median(u2))^2) } else {
    bw <- c(MASS::bandwidth.nrd(u1), MASS::bandwidth.nrd(u2)); bw[!is.finite(bw) | bw <= 0] <- 0.5
    k <- MASS::kde2d(u1, u2, h = bw, n = 60); m <- which(k$z == max(k$z), arr.ind = TRUE)[1, ]
    i <- which.min((u1 - k$x[m[1]])^2 + (u2 - k$y[m[2]])^2) }
  .(X = X[i], Y = Y[i], n = .N) }, by = .(age, celltype)][, lab := lab_of(celltype)]
fwrite(lp, file.path(D, "fig1D_label_positions.csv"))

# ---- (3) overlay: page pt, y up (= -y from the top), panel band only ----
TITLE <- data.table(x = c(109.3, 313.4, 507.0), y = -317.25, lab = c("1 month", "3 months", "6 months"))   # our title centres
AX1 <- data.table(x = c(36.2, 219.2, 441.5), y = -463.0)                                                       # "UMAP 1": left, centre y
AX2 <- data.table(x = c(30.1, 207.0, 437.7), y = -457.9)                                                       # "UMAP 2": centre x, bottom
XL <- list("1 month" = c(18, 198), "3 months" = c(200, 428), "6 months" = c(430, 594))                       # each panel's label area
p <- ggplot() + coord_fixed(xlim = c(0, PW), ylim = c(-D_BOTTOM, -D_TOP), expand = FALSE, clip = "off") +
  annotate("text", x = TITLE$x, y = TITLE$y, label = TITLE$lab, size = TXT(9.2), fontface = "bold", family = FONT) +
  annotate("text", x = AX1$x, y = AX1$y, label = "UMAP 1", hjust = 0, size = TXT(5.9), fontface = "bold", family = FONT) +
  annotate("text", x = AX2$x, y = AX2$y, label = "UMAP 2", hjust = 0, angle = 90, size = TXT(5.9), fontface = "bold", family = FONT)
# Labels placed by hand (page pt from the top): each label beside its own cluster on white
# space, no leader lines; long names on two lines; Newborn CFuPNs (enclosed by other cells) on its cluster, readable through the white halo.
# Positions were read off a pt grid of the registered dots (fig1D_user_points.csv); hj = 0 left-aligned at x, 1 right-aligned, 0.5 centred.
MAN <- fread(text = "
age|celltype|x|y|hj|text
1 month|DL PNs|46|347|1|DL PNs
1 month|Newborn DL PNs|64|329|1|Newborn DL PNs
1 month|IPs|110|346|0.5|IPs
1 month|aRG|165|341|0.5|aRG
1 month|aRG (cycling)|184|392|0|aRG\\n(cycling)
1 month|Unknown|104|361|1|Unknown
1 month|Cajal-Retzius|62|377|1|Cajal-Retzius
1 month|Preplate/Subplate Neurons|78|440|0.5|Preplate/subplate\\nneurons
1 month|CH|130|412|0.5|Cortical hem
1 month|Subcortical progenitors|128|450|0.5|Subcortical\\nprogenitors
1 month|pre-delaminating Neural Crest|168|446|0|Neural\\ncrest
3 months|aRG (cycling)|232|395|0.5|aRG\\n(cycling)
3 months|oRG|252|364|1|oRG
3 months|CH|289|352|0.5|Cortical hem
3 months|IPs|266|425|1|IPs
3 months|Progenitors neurons|316|370|0.5|Projection\\nneurons
3 months|CFuPNs|396|342|0|CFuPNs
3 months|Newborn CFuPNs|358|412|0.5|Newborn\\nCFuPNs
3 months|Newborn CPNs|335|452|0.5|Newborn CPNs
3 months|CPNs|395|452|0.5|CPNs
6 months|Immature IN|486|340|1|Immature IN
6 months|IN progenitors|556|343|0.5|IN progenitors
6 months|Oligo progenitors|530|386|1|Oligo\\nprogenitors
6 months|IPs|476|383|1|IPs
6 months|Newborn CPNs|458|413|0.5|Newborn CPNs
6 months|Astroglia|562|393|0|Astroglia
6 months|oRG|568|410|0|oRG
6 months|oRG/Astroglia|536|420|1|oRG/Astroglia
6 months|aRG|542|433|0|aRG
6 months|CPNs|488|443|1|CPNs
", sep = "|")
MAN[, text := gsub("\\\\n", "\n", text)]
stopifnot(nrow(MAN) == nrow(lp), nrow(merge(MAN, lp, by = c("age", "celltype"))) == nrow(lp))   # every cell type of every panel, once
stopifnot(all(gsub("\n", " ", MAN$text) == lab_of(MAN$celltype)))                              # same names as Fig. S2 / panel E
p <- p + geom_text_repel(data = MAN, aes(x, -y, label = text, hjust = hj), size = TXT(7), family = FONT, colour = "black", lineheight = 0.9,
                         bg.colour = "white", bg.r = 0.12, force = 0, force_pull = 0, max.iter = 0, box.padding = 0, point.size = NA,
                         min.segment.length = Inf, max.overlaps = Inf, seed = 1)
p <- p + theme_void() + theme(plot.margin = margin(0, 0, 0, 0), plot.background = element_blank(), panel.background = element_blank())
out <- file.path(D, "Fig1D_label_overlay.pdf"); save_pdf_scaled(p, out, W = PW / 72 * 25.4, H = (D_BOTTOM - D_TOP) / 72 * 25.4, S = S)
cat("Wrote", out, "\n")
