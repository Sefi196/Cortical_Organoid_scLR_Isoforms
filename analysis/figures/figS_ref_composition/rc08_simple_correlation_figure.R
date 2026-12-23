#!/usr/bin/env Rscript
# =============================================================================
# rc08 - SIMPLE supplementary figure: the three rc04 correlation heatmaps only
# (our long-read cell types x published PGP1 short-read cell types), stacked in ONE COLUMN (1, 3, 6 months), each
# panel headed by this study's and the reference's details (paper, cell line, age, organoids, cells).
# Values from rc04_correlation.csv (pseudobulk log2 CPM over reference markers, z-scored per gene within each dataset, Pearson r);
# boxes = corresponding published type (rc04: matching name, with the 1-month/3-month overrides of 2026-12-16). The fuller panels (label transfer, marker overlap, dot plot, composition) stay
# available from rc02/rc04/rc06/rc07 if a reviewer asks.
# Output (PDF only): FigS_reference_correlation.pdf. Run from the project root (seconds).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- getwd(); OUT_DIR_RC <- file.path(ROOT, "analysis/figures/figS_ref_composition")
COR <- fread(file.path(OUT_DIR_RC, "rc04_correlation.csv"))
OUR_ORDER <- c("aRG", "aRG (cycling)", "oRG", "oRG/Astroglia", "Astroglia", "Oligo progenitors", "IPs", "Subcortical progenitors", "CH",
  "Cajal-Retzius", "pre-delaminating Neural Crest", "Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs", "Progenitors neurons",
  "Newborn CFuPNs", "CFuPNs", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN")
# 2026-12-16: Cortical Hem before Subcortical, so the 1-month boxes run as a straight diagonal (cortical hem row above preplate row)
REF_ORDER <- c("aRG", "Cycling Progenitors", "oRG", "oRG II", "oRG/Astroglia", "Astroglia", "Glial precursors", "IP", "IPCs", "Cortical Hem",
  "Subcortical", "Cajal Retzius", "Newborn PNs", "Newborn DL PNs", "Unspecified PN", "Newborn CFuPN", "CFuPN", "Newborn CPN", "CPN",
  "IN progenitors", "Immature IN", "GABAergic Neurons 1")
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")
ref_lab <- c("Cortical Hem" = "Cortical hem", "Cycling Progenitors" = "Cycling progenitors", "Newborn PNs" = "Newborn PNs",
             "Unspecified PN" = "Unspecified PNs", "IP" = "IPs", "IPCs" = "IPs", "CFuPN" = "CFuPNs", "CPN" = "CPNs")
lab_of <- function(x, map) unname(ifelse(x %in% names(map), map[x], x))
REF_NAME <- c("1 month" = "Paulsen et al., 2022", "3 months" = "Uzquiano et al., 2022", "6 months" = "Uzquiano et al., 2022")

S <- 4; FONT <- "Arial"; BASE <- 6.5 * S; TXT <- function(pt) pt * S / .pt; TILE <- 5
save_pdf_scaled <- function(p, out, W, H, S) {
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}
th <- theme_minimal(base_family = FONT, base_size = BASE) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, size = 6 * S, colour = "black"),
        axis.text.y = element_text(size = 6 * S, colour = "black"), axis.title = element_text(size = 6.5 * S),
        plot.title = element_text(size = 6.5 * S, face = "bold", hjust = 0), legend.title = element_text(size = 6 * S),
        legend.text = element_text(size = 5.5 * S), legend.key.height = unit(4 * S, "mm"), legend.key.width = unit(2 * S, "mm"),
        plot.margin = margin(1 * S, 3 * S, 1 * S, 1 * S, "mm"))
# ---- panel headers: this study + reference (paper, line, age, organoids, cells), counted from the data used in rc04 ----
suppressPackageStartupMessages(library(qs))
ours_n <- rbindlist(lapply(c("1 month", "3 months", "6 months"), function(a)
  fread(file.path(OUT_DIR_RC, sprintf("rc04_transfer_%s.csv", sub(" ", "_", a))))[celltype != "pre-delaminating Neural Crest",
    .(age = a, org = uniqueN(organoid), cells = .N)]))   # 2026-12-16: neural crest left out of the comparison (rc04 OUR_DROP)
refn <- function(md) { md <- md[celltype != "Unknown"]; md <- md[celltype %in% md[, .N, by = celltype][N >= 50, celltype]]
  list(org = uniqueN(md$organoid), cells = nrow(md)) }
R1 <- qread(file.path(ROOT, "data/external/Paulson/pgp1_ref_1m_counts_paulsen_labels.qs"))$meta
R36 <- qread(file.path(ROOT, "data/external/velasco_GSE129519/pgp1_ref_3m_6m_counts_uzquiano_labels.qs"))$meta
REFN <- list("1 month" = refn(R1), "3 months" = refn(R36[age == "3 months"]), "6 months" = refn(R36[age == "6 months"]))
REF_SRC <- c("1 month" = "Paulsen et al., 2022", "3 months" = "Velasco et al., 2019 (annotation: Uzquiano et al., 2022)",
             "6 months" = "Velasco et al., 2019 (annotation: Uzquiano et al., 2022)")
REF_ORG <- c("1 month" = "PGP1 control organoids, 35 days", "3 months" = "PGP1 organoids, 3 months", "6 months" = "PGP1 organoids, 6 months")
fmt <- function(x) format(x, big.mark = ",")
header <- function(a) { o <- ours_n[age == a]; r <- REFN[[a]]
  sprintf("This study (rows): PGP1 organoids, long-read; %d organoids, %s cells\nReference (columns): %s\n%s, short-read; %d organoids, %s cells",
          o$org, fmt(o$cells), REF_SRC[[a]], REF_ORG[[a]], r$org, fmt(r$cells)) }

# REFCOR_GRID=1 (2026-12-15): panel B of the combined Fig. S3 (assemble_figS2_S3.R) - one PDF per age with a shorter header (cell line,
# protocol and the Uzquiano annotation source go in the legend), so 1 and 3 months sit side by side with 6 months below.
GRID <- Sys.getenv("REFCOR_GRID") == "1"
REF_SHORT <- c("1 month" = "Paulsen et al., 2022", "3 months" = "Velasco et al., 2019; annotation: Uzquiano et al., 2022",
               "6 months" = "Velasco et al., 2019; annotation: Uzquiano et al., 2022")
header_grid <- function(a) { o <- ours_n[age == a]; r <- REFN[[a]]
  sprintf("This study (rows): long-read; %d organoids, %s cells\nReference (columns): %s\nshort-read; %d organoids, %s cells",
          o$org, fmt(o$cells), REF_SHORT[[a]], r$org, fmt(r$cells)) }
# 2026-12-16: rows with no boxed published counterpart at that age (1 month: subcortical progenitors, Cajal-Retzius; 3 months: aRG
# (cycling), cortical hem) are drawn as a separate block below a gap, labelled on the right, so every row of the main block
# has its box and the diagonal is unbroken.
GAP_MM <- 2.2
no_match <- function(a) { d <- COR[age == a]; setdiff(unique(d$ours), d[expected == TRUE, unique(ours)]) }
heat <- function(a, legend) {
  d <- COR[age == a]; ro <- intersect(OUR_ORDER, d$ours); rr <- intersect(REF_ORDER, d$ref)
  nm <- no_match(a); ro <- c(setdiff(ro, nm), intersect(ro, nm))
  d[, `:=`(y = factor(lab_of(ours, ct_lab), rev(lab_of(ro, ct_lab))), x = factor(ref, rr),
           block = factor(ifelse(ours %in% nm, "none", "main"), c("main", "none")))]
  p <- ggplot(d, aes(x, y, fill = r)) + geom_tile(colour = "white", linewidth = 0.2 * S) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y",
               labeller = as_labeller(c(main = "", none = "No published\ncounterpart"))) +
    geom_tile(data = d[expected == TRUE], fill = NA, colour = "black", linewidth = 0.35 * S) +
    geom_text(aes(label = sub("^(-?)0\\.", "\\1.", sprintf("%.2f", r))), size = TXT(4.8), family = FONT,
              colour = ifelse(abs(d$r) > 0.6, "white", "black")) +
    scale_x_discrete(labels = function(x) lab_of(x, ref_lab)) +
    scale_fill_gradient2(low = "#2C6BB0", mid = "white", high = "#C0392B", limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1),
                         name = "Pearson r", guide = if (legend) "colourbar" else "none") +
    labs(x = "Published cell type", y = "This study cell type", title = a, subtitle = if (GRID) header_grid(a) else header(a)) +
    th + theme(plot.title.position = "plot", plot.subtitle = element_text(size = 5.5 * S, hjust = 0, lineheight = 1.1,
                                                                          margin = margin(0, 0, 1.5 * S, 0, "mm")),
               strip.text.y = element_text(angle = 0, hjust = 0, size = 5.5 * S, colour = "grey30", lineheight = 1.05),
               panel.spacing.y = unit(GAP_MM * S, "mm"))
  wrap_plots(p, plot_spacer()) + plot_layout(widths = unit(c(length(rr) * TILE * S, 1), c("mm", "null")),   # panel left-anchored
                                             heights = unit((length(ro) * TILE + if (length(nm)) GAP_MM else 0) * S, "mm"))
}
TILE <- 4.6
# REFCOR_ROW=1 (2026-12-16): the three ages side by side across the 188 mm page.
# Compact version of the GRID panels: tile 4.2 mm, short two-line headers (reference details go in the legend), y title on the first
# panel only, two-line row labels where long, unmatched rows below a one-tile gap labelled "No published counterpart" in the gap, and
# one colour key (on the 6-month panel). Each PDF is sized to its content (row-label widths measured with the Arial metrics), so the
# assembly can place them edge to edge. Output: FigS3A_reference_correlation_row_<age>.pdf
if (Sys.getenv("REFCOR_ROW") == "1") {
  T_R <- 4.0; FS_Y <- 5.5; FS_X <- 5.5; FS_N <- 4.3; KEY_W <- 13
  row_lab <- ct_lab; row_lab["Preplate/Subplate Neurons"] <- "Preplate/subplate\nneurons"; row_lab["Subcortical progenitors"] <- "Subcortical\nprogenitors"
  sub_row <- function(a) { o <- ours_n[age == a]; r <- REFN[[a]]
    sprintf("%s\nThis study: %d organoids, %s cells\nPublished: %d organoids, %s cells",
            c("1 month" = "Paulsen et al., 2022", "3 months" = "Velasco et al., 2019; Uzquiano et al., 2022",
              "6 months" = "Velasco et al., 2019; Uzquiano et al., 2022")[[a]], o$org, fmt(o$cells), r$org, fmt(r$cells)) }
  grDevices::cairo_pdf(tempfile(fileext = ".pdf")); on.exit(grDevices::dev.off(), add = TRUE)
  text_w <- function(x, pt) max(vapply(x, function(l) grid::convertWidth(grid::grobWidth(grid::textGrob(l, gp = grid::gpar(
    fontsize = pt, fontfamily = FONT, lineheight = 0.9))), "mm", valueOnly = TRUE), 0))
  heat_row <- function(a, first, key) {
    d <- copy(COR[age == a]); rr <- intersect(REF_ORDER, d$ref); nm <- no_match(a)
    ro <- intersect(OUR_ORDER, d$ours); main <- setdiff(ro, nm); low <- intersect(ro, nm)
    pos <- c(setNames(-seq_along(main), main), if (length(low)) setNames(-(length(main) + 1 + seq_along(low)), low))
    n_rows <- length(main) + if (length(low)) 1 + length(low) else 0
    d[, `:=`(y = pos[ours], x = factor(ref, rr))]
    labs_y <- lab_of(names(pos), row_lab)
    p <- ggplot(d, aes(x, y, fill = r)) + geom_tile(colour = "white", linewidth = 0.2 * S, height = 1) +
      geom_tile(data = d[expected == TRUE], fill = NA, colour = "black", linewidth = 0.35 * S, height = 1) +
      geom_text(aes(label = sub("^(-?)0\\.", "\\1.", sprintf("%.2f", r))), size = TXT(FS_N), family = FONT,
                colour = ifelse(abs(d$r) > 0.6, "white", "black")) +
      (if (length(low)) annotate("text", x = 0.55, y = -(length(main) + 1), label = "No published counterpart", hjust = 0, vjust = 0.5,
                                 size = TXT(4.8), family = FONT, fontface = "italic", colour = "grey35")) +
      scale_x_discrete(labels = function(x) lab_of(x, ref_lab), expand = c(0, 0)) +
      scale_y_continuous(breaks = unname(pos), labels = labs_y, limits = c(-n_rows - 0.5, -0.5), expand = c(0, 0)) +
      scale_fill_gradient2(low = "#2C6BB0", mid = "white", high = "#C0392B", limits = c(-1, 1), breaks = c(-1, 0, 1),
                           name = "Pearson r", guide = if (key) "colourbar" else "none") +
      labs(x = "Published cell type", y = if (first) "This study cell type" else NULL, title = a, subtitle = sub_row(a)) +
      th + theme(axis.text.y = element_text(size = FS_Y * S, colour = "black", lineheight = 0.9),
                 axis.text.x = element_text(angle = 45, hjust = 1, size = FS_X * S, colour = "black"),
                 axis.title = element_text(size = 6 * S), plot.title.position = "plot",
                 plot.title = element_text(size = 6.5 * S, face = "bold", hjust = 0, margin = margin(0, 0, 0.6 * S, 0, "mm")),
                 plot.subtitle = element_text(size = 5 * S, hjust = 0, lineheight = 1.05, margin = margin(0, 0, 1.2 * S, 0, "mm")),
                 legend.title = element_text(size = 5.5 * S), legend.text = element_text(size = 5 * S),
                 legend.key.height = unit(5 * S, "mm"), legend.key.width = unit(1.6 * S, "mm"), legend.box.margin = margin(0, 0, 0, -1 * S, "mm"),
                 plot.margin = margin(0.5 * S, 0.5 * S, 0.5 * S, 0.5 * S, "mm"))
    lab_w <- text_w(labs_y, FS_Y)
    W <- 1 + (if (first) 3.6 else 0) + lab_w + 1.4 + length(rr) * T_R + (if (key) KEY_W else 1)
    H <- 1 + 12.5 + n_rows * T_R + 1.2 + text_w(lab_of(rr, ref_lab), FS_X) * sin(pi / 4) + 1.5
    # top-anchored: spacer column right and spacer row below absorb the slack, so titles and first rows line up across the three PDFs
    list(p = wrap_plots(A = p, B = plot_spacer(), C = plot_spacer(), design = "AB\nCC") +
           plot_layout(widths = unit(c(length(rr) * T_R * S, 1), c("mm", "null")), heights = unit(c(n_rows * T_R * S, 1), c("mm", "null"))),
         W = ceiling(W * 2) / 2, H = H)
  }
  PL <- list(heat_row("1 month", TRUE, FALSE), heat_row("3 months", FALSE, FALSE), heat_row("6 months", FALSE, TRUE))
  Hmax <- ceiling(max(sapply(PL, `[[`, "H")))
  for (i in 1:3) {
    a <- c("1 month", "3 months", "6 months")[i]
    out_a <- file.path(OUT_DIR_RC, sprintf("FigS3A_reference_correlation_row_%s.pdf", sub(" ", "_", a)))
    save_pdf_scaled(PL[[i]]$p, out_a, W = PL[[i]]$W, H = Hmax, S = S); cat(sprintf("Wrote %s (%g x %g mm)\n", out_a, PL[[i]]$W, Hmax))
  }
  cat(sprintf("row width: %.1f mm (+ gaps)\n", sum(sapply(PL, `[[`, "W"))))
  quit(save = "no")
}
if (GRID) {
  for (a in c("1 month", "3 months", "6 months")) {
    W_a <- if (a == "6 months") 104 else 88; H_a <- 37 + TILE * uniqueN(COR[age == a, ours]) + if (length(no_match(a))) GAP_MM else 0
    out_a <- file.path(OUT_DIR_RC, sprintf("FigS3B_reference_correlation_%s.pdf", sub(" ", "_", a)))
    save_pdf_scaled(heat(a, a == "6 months"), out_a, W = W_a, H = H_a, S = S); cat(sprintf("Wrote %s (%g x %.0f mm)\n", out_a, W_a, H_a))
  }
  quit(save = "no")
}
fig <- wrap_plots(heat("1 month", FALSE), heat("3 months", FALSE), heat("6 months", TRUE), ncol = 1)
H <- sum(sapply(c("1 month", "3 months", "6 months"), function(a) 33 + TILE * uniqueN(COR[age == a, ours])))
save_pdf_scaled(fig, file.path(OUT_DIR_RC, "FigS_reference_correlation.pdf"), W = 118, H = H, S = S)
cat(sprintf("Wrote %s (118 x %.0f mm)\n", file.path(OUT_DIR_RC, "FigS_reference_correlation.pdf"), H))
