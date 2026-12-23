#!/usr/bin/env Rscript
# =============================================================================
# Fig 1 D (UMAPs per time point) and E (cell-type composition per organoid), rebuilt 2026-12-10 for the reviewer revision
#   D  one UMAP per time point (per-stage Harmony UMAP, umap.harm, = the embedding of the old Fig 1D), cells coloured by annotated cell
#      type (Fig 1 palette), EVERY cell type present at that time point labelled. The old panel (analysis/figures/make_umaps_for_publish.qmd)
#      labelled condensed groups only and called "Progenitors neurons" deep-layer excitatory neurons.
#   E  cell-type composition of each organoid (stacked bars, % of cells), all 22 cell types; legend and stacking in the order of the
#      revised broad groups (code/broad_celltype_groups.R), then the cell types outside them.
# Labels: "Progenitors neurons" -> "Projection neurons"; CH -> Cortical hem; pre-delaminating Neural
# Crest -> Neural crest; Preplate/Subplate Neurons -> Preplate/subplate neurons; others as annotated (same labels as Fig. S2).
# Label position: the densest point of the cell type (2-D kernel density peak, snapped to the nearest cell of that type), so labels
# sit on the cluster rather than at a median that can fall between two islands; ggrepel moves them apart, with a leader line.
# Data: the per-stage Fig 1 objects (memory: = no-MT objects; 2,498 / 4,320 / 2,795 cells). First run caches coordinates + labels
# (fig1DE_cache.rds, ~10 min); later runs ~30 s.
# Output (PDF only): analysis/figures/fig1/Fig1D_umaps.pdf (200 mm wide, height from the UMAP aspect ratios), Fig1E_celltype_composition.pdf (200 x 54 mm).
# Run from the project root:  Rscript analysis/figures/fig1/build_fig1DE_umaps_composition.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ggrepel) })
ROOT <- getwd(); OUT_DIR_F1 <- file.path(ROOT, "analysis/figures/fig1")
source(file.path(ROOT, "code/broad_celltype_groups.R"))
CACHE <- file.path(OUT_DIR_F1, "fig1DE_cache.rds")
OBJ <- c("1 month" = "output/seurat_objects/one_month/harm_iso_one_month.with_meta.qs",
         "3 months" = "output/seurat_objects/three_month/harm_iso_three_month.with_meta.qs",
         "6 months" = "output/seurat_objects/six_month/harm_iso_six_month.with_meta_upadted_subclsutering.qs")

S <- 4; FONT <- "Arial"; BASE <- 6.5 * S; LW <- 0.25 * S
TXT <- function(pt) pt * S / .pt
save_pdf_scaled <- function(p, out, W, H, S) {        # draw at S x, shrink with Ghostscript (cairo_pdf mangles 5-6 pt text otherwise)
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}

# Fig 1 cell-type palette (figure1.qmd; same as Fig. S2)
celltype_colours <- c("aRG" = "#00B2F3", "aRG (cycling)" = "#00A6FF", "Subcortical progenitors" = "#7B96FF", "oRG" = "#00BFC4", "IPs" = "#00BADE",
  "Progenitors neurons" = "#00C1A7", "CFuPNs" = "#DB8E00", "DL PNs" = "#C79800", "Preplate/Subplate Neurons" = "#AEA200", "Newborn CFuPNs" = "#8FAA00",
  "Newborn DL PNs" = "#64B200", "CPNs" = "#F8766D", "Newborn CPNs" = "#EC8239", "IN progenitors" = "#B385FF", "Immature IN" = "#D874FD",
  "oRG/Astroglia" = "#00B81B", "Astroglia" = "#00BD5C", "Oligo progenitors" = "#00C085", "Cajal-Retzius" = "#EF67EB", "CH" = "#FF6B94",
  "pre-delaminating Neural Crest" = "#8C8C8C", "Unknown" = "#C8C8C8")
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")
lab_of <- function(x) unname(ifelse(x %in% names(ct_lab), ct_lab[x], x))
CT_ORDER <- c(names(BROAD_MAP), BROAD_EXCLUDED)                     # revised broad-group order, then the cell types outside the groups
stopifnot(setequal(CT_ORDER, names(celltype_colours)))

# ---- cache: per-stage UMAP coordinates, cell type, organoid ----
if (!file.exists(CACHE)) {
  suppressPackageStartupMessages({ library(Seurat); library(qs) })
  cc <- rbindlist(lapply(names(OBJ), function(a) {
    obj <- qread(file.path(ROOT, OBJ[[a]])); stopifnot("umap.harm" %in% Reductions(obj))
    md <- as.data.table(obj@meta.data, keep.rownames = "cell")
    um <- as.data.table(Embeddings(obj, "umap.harm")[, 1:2], keep.rownames = "cell"); setnames(um, c("cell", "u1", "u2"))
    x <- merge(md[, .(cell, orig.ident = as.character(orig.ident), celltype = as.character(celltype))], um, by = "cell")
    rm(obj); invisible(gc()); x[, age := a] }))
  saveRDS(cc, CACHE)
}
cc <- readRDS(CACHE)
stopifnot(nrow(cc) == 9613, all(cc$celltype %in% CT_ORDER))
cc[, org := sub("^org[_-]?", "", orig.ident)]
print(cc[, .N, by = .(age, org)][order(org)])
print(dcast(cc[, .N, by = .(celltype, age)], celltype ~ age, value.var = "N", fill = 0)[order(match(celltype, CT_ORDER))])

# ============================ D: UMAPs, every cell type labelled ============================
label_pos <- function(d) {               # densest point of each cell type, snapped to a cell of that type
  d[, {
    if (.N < 5) { i <- which.min((u1 - median(u1))^2 + (u2 - median(u2))^2) } else {
      bw <- c(MASS::bandwidth.nrd(u1), MASS::bandwidth.nrd(u2)); bw[!is.finite(bw) | bw <= 0] <- 0.5
      k <- MASS::kde2d(u1, u2, h = bw, n = 60); m <- which(k$z == max(k$z), arr.ind = TRUE)[1, ]
      i <- which.min((u1 - k$x[m[1]])^2 + (u2 - k$y[m[2]])^2) }
    .(x = u1[i], y = u2[i], n = .N) }, by = celltype]
}
# Layout (2026-12-10): bigger, more opaque dots (as the old make_umaps_for_publish.qmd, size 1.4 on a 6-in panel ~ 0.65 here); each
# panel as wide as its UMAP's aspect ratio, so all three
# share one height and fill the 200-mm row; labels repelled away from the cells (ggrepel also avoids a subsample of the points) into the
# white space next to their cluster, with thin leader lines.
PADX <- 0.10; PADY <- 0.07; PT <- 0.65; ML <- 4; MR <- 1
LABEL_MODE <- Sys.getenv("FIG1D_LABELS", "edge"); stopifnot(LABEL_MODE %in% c("edge", "on", "off"))
# edge (default) = callout: label just outside its own cluster, on the side facing away from the UMAP centre, short leader line from the
#                  cluster edge; on = label on the cluster (white halo); off = repelled from all cells (long leaders)
edge_pos <- function(d, lp) {            # per cell type: cluster-edge anchor (e) and label position (L) along the ray centre -> density peak
  cx <- mean(range(d$u1)); cy <- mean(range(d$u2)); R <- max(diff(range(d$u1)), diff(range(d$u2)))
  rbindlist(lapply(seq_len(nrow(lp)), function(i) {
    p <- c(lp$x[i], lp$y[i]); v <- p - c(cx, cy); if (sqrt(sum(v^2)) < 0.02 * R) v <- c(0, 1); v <- v / sqrt(sum(v^2))
    q <- d[celltype == lp$celltype[i], .(u1 - p[1], u2 - p[2])]
    t <- q[[1]] * v[1] + q[[2]] * v[2]; w <- abs(q[[1]] * v[2] - q[[2]] * v[1])           # along / across the ray
    ok <- w < 0.06 * R & t >= 0; tt <- if (any(ok)) quantile(t[ok], 0.97) else 0
    e <- p + tt * v; L <- e + 0.055 * R * v
    data.table(celltype = lp$celltype[i], lab = lp$lab[i], ex = e[1], ey = e[2], lx = L[1], ly = L[2],
               hj = if (v[1] > 0.35) 0 else if (v[1] < -0.35) 1 else 0.5) }))
}      # pads as fractions of the UMAP range; left/right panel margins (mm)
umap_axes <- function(xr, yr) {          # UMAP 1 / UMAP 2 arrows at the lower left (as Fig. S2 and Fig 2H)
  ax <- xr[1] - 0.045 * diff(xr); ay <- yr[1] - 0.045 * diff(yr); al <- 0.17 * min(diff(xr), diff(yr))
  list(annotate("segment", x = ax, xend = ax + al, y = ay, yend = ay, linewidth = 0.3 * S, arrow = arrow(length = unit(0.8 * S, "mm"), type = "closed")),
       annotate("segment", x = ax, xend = ax, y = ay, yend = ay + al, linewidth = 0.3 * S, arrow = arrow(length = unit(0.8 * S, "mm"), type = "closed")),
       annotate("text", x = ax, y = ay - 0.025 * diff(yr), label = "UMAP 1", hjust = 0, vjust = 1, size = TXT(5), family = FONT),
       annotate("text", x = ax - 0.025 * diff(xr), y = ay, label = "UMAP 2", angle = 90, hjust = 0, vjust = 0, size = TXT(5), family = FONT))
}
umap_panel <- function(a) {
  d <- cc[age == a]; set.seed(1); d <- d[sample(.N)]
  lp <- label_pos(d)[, lab := lab_of(celltype)]
  xr <- range(d$u1); yr <- range(d$u2); px <- PADX * diff(xr); py <- PADY * diff(yr)
  ep <- edge_pos(d, lp)
  rp <- if (LABEL_MODE == "off") { set.seed(2); rbind(lp[, .(x, y, lab)], d[sample(.N, min(.N, 1500)), .(x = u1, y = u2, lab = "")]) } else
    lp[, .(x, y, lab)]                       # "on": labels on their cluster (white halo); only overlapping labels move
  ggplot(d, aes(u1, u2)) +
    geom_point(aes(colour = celltype), size = PT * S, stroke = 0, alpha = 0.75) +
    { if (LABEL_MODE == "edge")
        geom_text_repel(data = ep, aes(ex, ey, label = lab, hjust = hj), nudge_x = ep$lx - ep$ex, nudge_y = ep$ly - ep$ey,
                        size = TXT(6.5), family = FONT, colour = "black", seed = 7, bg.colour = "white", bg.r = 0.12, point.size = NA,
                        box.padding = unit(0.3 * S, "mm"), min.segment.length = 0, segment.size = 0.12 * S, segment.colour = "grey35",
                        max.overlaps = Inf, force = 0.6, force_pull = 3, direction = "both", max.iter = 1e5, max.time = 3,
                        xlim = c(xr[1] - px, xr[2] + px), ylim = c(yr[1] - 0.02 * diff(yr), yr[2] + py)) else
    geom_text_repel(data = rp, aes(x, y, label = lab), size = TXT(6.5), family = FONT, colour = "black", seed = 7,
                    bg.colour = "white", bg.r = if (LABEL_MODE == "on") 0.16 else 0.1, point.size = if (LABEL_MODE == "on") NA else PT * S,
                    box.padding = unit((if (LABEL_MODE == "on") 0.25 else 0.7) * S, "mm"), point.padding = unit(0.25 * S, "mm"),
                    min.segment.length = unit((if (LABEL_MODE == "on") 2.5 else 0.8) * S, "mm"),
                    segment.size = 0.12 * S, segment.colour = "grey35", max.overlaps = Inf, force = if (LABEL_MODE == "on") 1 else 1.5,
                    force_pull = if (LABEL_MODE == "on") 2 else 0.4,
                    max.iter = 1e5, max.time = 5, xlim = c(xr[1] - px, xr[2] + px), ylim = c(yr[1] - 0.02 * diff(yr), yr[2] + py)) } +
    scale_colour_manual(values = celltype_colours, guide = "none") +
    umap_axes(xr, yr) + labs(title = a) +
    coord_fixed(xlim = c(xr[1] - px, xr[2] + px), ylim = c(yr[1] - py, yr[2] + py), expand = FALSE, clip = "off") +
    theme_void(base_family = FONT, base_size = BASE) +
    theme(plot.title = element_text(size = 7.5 * S, face = "bold", hjust = 0.5, margin = margin(b = 0.8 * S, unit = "mm")),
          plot.margin = margin(0, MR * S, 2 * S, ML * S, "mm"))
}
asp <- cc[, .(r = diff(range(u1)) * (1 + 2 * PADX) / (diff(range(u2)) * (1 + 2 * PADY))), by = age][match(names(OBJ), age), r]
H_PLOT <- (200 - length(asp) * (ML + MR)) / sum(asp)                     # common plot height that fills the 200-mm row
H_D <- ceiling(H_PLOT + 6 + 2)                                            # + title + bottom margin
cat(sprintf("D: panel aspect %s -> plot height %.1f mm, panel %d mm\n", paste(round(asp, 2), collapse = " / "), H_PLOT, H_D))
pD <- wrap_plots(lapply(names(OBJ), umap_panel), nrow = 1, widths = asp)
outD <- file.path(OUT_DIR_F1, if (LABEL_MODE == "edge") "Fig1D_umaps.pdf" else paste0("Fig1D_umaps_labels_", LABEL_MODE, ".pdf")); save_pdf_scaled(pD, outD, W = 200, H = H_D, S = S)
cat("Wrote", outD, "\n")

# ============================ E: cell-type composition per organoid ============================
comp <- cc[, .N, by = .(age, org, celltype)][, pct := 100 * N / sum(N), by = org]
comp[, celltype := factor(celltype, levels = rev(CT_ORDER))]          # first in CT_ORDER at the bottom of each bar
present <- CT_ORDER[CT_ORDER %in% comp$celltype]
pE <- ggplot(comp, aes(org, pct, fill = celltype)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.1 * S, key_glyph = "point") +   # circle legend keys
  facet_grid(. ~ age, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = celltype_colours, breaks = present, labels = lab_of(present), name = "Cell type") +
  scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%"), limits = c(0, 100.01)) +
  labs(x = "Organoid", y = "Cell-type composition") +
  guides(fill = guide_legend(ncol = 3, byrow = FALSE, override.aes = list(shape = 21, colour = NA, size = 3.2 * S, stroke = 0))) +
  theme_classic(base_family = FONT, base_size = BASE) +
  theme(axis.text = element_text(size = 6 * S, colour = "black"), axis.title = element_text(size = 6.5 * S),
        axis.line = element_line(linewidth = LW), axis.ticks = element_line(linewidth = LW),
        strip.background = element_blank(), strip.text = element_text(size = 6.5 * S, face = "bold"),
        panel.spacing.x = unit(2.5 * S, "mm"),
        # bigger legend, narrower bars
        legend.title = element_text(size = 7.5 * S, face = "bold"), legend.text = element_text(size = 7 * S),
        legend.key.size = unit(3.4 * S, "mm"), legend.key.spacing.y = unit(0.7 * S, "mm"), legend.key.spacing.x = unit(1 * S, "mm"),
        legend.box.spacing = unit(5 * S, "mm"),
        plot.margin = margin(1 * S, 1 * S, 1 * S, 1 * S, "mm"))
outE <- file.path(OUT_DIR_F1, "Fig1E_celltype_composition.pdf"); save_pdf_scaled(pE, outE, W = 200, H = 48, S = S)
cat("Wrote", outE, "\n")

# ---- optional variant (FIG1_COMP_JSD=1; 2026-12-15): a bracket over each
# age's organoids with the JSD between them (range over the same-age pairs, 22 cell types), and the exact PERMANOVA for age underneath
# (fig1F_replicate_permanova.R; run it first). One test for the whole panel, not a star per pair: the per-pair test against cell-sampling
# noise finds replicate pairs DIFFERENT (they are not identical, only far more alike than organoids of different ages).
# Output: Fig1F_celltype_composition_jsd.pdf (the panel is now Fig 1F; the plain file name above is kept for the old assembly).
if (Sys.getenv("FIG1_COMP_JSD") == "1") {
  PM <- fread(file.path(OUT_DIR_F1, "fig1F_replicate_permanova.csv"))[level == "celltype"]
  fmt <- function(v) ifelse(v < 0.01, sprintf("%.3f", v), sprintf("%.2f", v))
  rng <- function(s) { v <- as.numeric(strsplit(as.character(s), ";")[[1]]); if (length(v) == 1) fmt(v) else paste0(fmt(min(v)), "–", fmt(max(v))) }
  br <- comp[, .(n_org = uniqueN(org)), by = age][, `:=`(lab = paste("JSD", c("1 month" = rng(PM$jsd_1m), "3 months" = rng(PM$jsd_3m),
                                                                                  "6 months" = rng(PM$jsd_6m))[age]),
                                                       x0 = 0.75, x1 = n_org + 0.25)]
  Y_BR <- 104; Y_TIP <- 101.5; Y_TXT <- 106.5
  pJ <- pE +
    geom_segment(data = br, aes(x = x0, xend = x1, y = Y_BR, yend = Y_BR), inherit.aes = FALSE, linewidth = LW) +
    geom_segment(data = br, aes(x = x0, xend = x0, y = Y_TIP, yend = Y_BR), inherit.aes = FALSE, linewidth = LW) +
    geom_segment(data = br, aes(x = x1, xend = x1, y = Y_TIP, yend = Y_BR), inherit.aes = FALSE, linewidth = LW) +
    geom_text(data = br, aes(x = (x0 + x1) / 2, y = Y_TXT, label = lab), inherit.aes = FALSE, vjust = 0, family = FONT, size = TXT(5.5)) +
    scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%"), limits = c(0, 113), breaks = seq(0, 100, 25)) +
    guides(y = guide_axis(cap = "upper"))                                     # axis line stops at 100%
  # 2026-12-19: PERMANOVA caption line removed
  # (the number stays in the Results text and fig1F_replicate_permanova.csv); panel 56 -> 52 mm tall.
  # Old version: Fig1F_celltype_composition_jsd_2026-12-19_with_caption.pdf
  outJ <- file.path(OUT_DIR_F1, "Fig1F_celltype_composition_jsd.pdf"); save_pdf_scaled(pJ, outJ, W = 200, H = 52, S = S)
  cat("Wrote", outJ, "\n")
}
fwrite(dcast(comp[, .(age, org, celltype = as.character(celltype), N, pct = round(pct, 2))], age + org ~ celltype, value.var = "N", fill = 0),
       file.path(OUT_DIR_F1, "fig1E_cells_per_celltype_organoid.csv"))
