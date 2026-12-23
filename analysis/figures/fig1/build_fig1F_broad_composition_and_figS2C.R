#!/usr/bin/env Rscript
# =============================================================================
# Fig 1F = broad cell-type composition + mean JSD; the all-cell-type composition moves to Fig. S2C (2026-12-22).
#   Fig 1F   cell-type composition of each organoid in the 9 broad cell types (+ Other = cell types outside the groups, Fig. S2B), same
#            colours as every later figure (BROAD_COLS). Bracket over each age = MEAN Jensen-Shannon divergence (bits) of that age's
#            organoid pairs, broad level (1 month: the single pair 1A-1B, so no mean; 3 and 6 months: mean of 3 pairs).
#            -> analysis/figures/fig1/Fig1F_broad_composition_mean_jsd.pdf (200 x 52 mm, the footprint of the old panel F)
#   Fig S2C  the old Fig 1F content (22 cell types, bracket = JSD RANGE over the same-age pairs, cell-type level), redrawn 104 mm wide so
#            it sits right of the grouping panel S2B (it replaces the broad bars, which are now Fig 1F).
#            -> analysis/figures/figS2_S3/FigS2C_celltype_composition_jsd.pdf (104 x 63.1 mm, the old S2C footprint)
# JSD = base-2 Jensen-Shannon divergence between two organoids' composition vectors (0 = identical, 1 = no shared cell types), the same
# function and numbers as fig1E_replicate_composition_stats.R (checked against fig1E_replicate_jsd_pairs.csv below). Broad level = 9
# groups + Other (10 categories), as in that file.
# Input: fig1E_cells_per_celltype_organoid.csv (cells per organoid x cell type, written by build_fig1DE_umaps_composition.R).
# Outputs also: fig1F_mean_jsd_by_age.csv. Old panels kept: Fig1F_celltype_composition_jsd.pdf, figS2_S3/FigS2C_broad_celltypes_per_organoid.pdf.
# Then: build_figure1_assembly.R (-> Figure1_broad_v5.pdf) and figS2_S3/assemble_figS2_S3.R. Run from the project root (seconds).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); D1 <- file.path(ROOT, "analysis/figures/fig1"); D2 <- file.path(ROOT, "analysis/figures/figS2_S3")
source(file.path(ROOT, "code/broad_celltype_groups.R"))

S <- 4; FONT <- "Arial"; LW <- 0.25 * S; TXT <- function(pt) pt * S / .pt
save_pdf_scaled <- function(p, out, W, H, S) {        # draw at S x, shrink with Ghostscript (cairo_pdf mangles 5-6 pt text otherwise)
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}

# Fig 1 cell-type palette and labels (= build_fig1DE_umaps_composition.R)
celltype_colours <- c("aRG" = "#00B2F3", "aRG (cycling)" = "#00A6FF", "Subcortical progenitors" = "#7B96FF", "oRG" = "#00BFC4", "IPs" = "#00BADE",
  "Progenitors neurons" = "#00C1A7", "CFuPNs" = "#DB8E00", "DL PNs" = "#C79800", "Preplate/Subplate Neurons" = "#AEA200", "Newborn CFuPNs" = "#8FAA00",
  "Newborn DL PNs" = "#64B200", "CPNs" = "#F8766D", "Newborn CPNs" = "#EC8239", "IN progenitors" = "#B385FF", "Immature IN" = "#D874FD",
  "oRG/Astroglia" = "#00B81B", "Astroglia" = "#00BD5C", "Oligo progenitors" = "#00C085", "Cajal-Retzius" = "#EF67EB", "CH" = "#FF6B94",
  "pre-delaminating Neural Crest" = "#8C8C8C", "Unknown" = "#C8C8C8")
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")
lab_of <- function(x) unname(ifelse(x %in% names(ct_lab), ct_lab[x], x))
CT_ORDER <- c(names(BROAD_MAP), BROAD_EXCLUDED); stopifnot(setequal(CT_ORDER, names(celltype_colours)))
broad_lab <- c(BROAD_LAB, Other = "Other")

# ---- counts -> long table, both levels ----
W <- fread(file.path(D1, "fig1E_cells_per_celltype_organoid.csv"), check.names = FALSE)
long <- melt(W, id.vars = c("age", "org"), variable.name = "celltype", value.name = "N", variable.factor = FALSE)
stopifnot(sum(long$N) == 9613, setequal(unique(long$celltype), CT_ORDER))
long[, broad := broad_group(celltype)]
ORG <- c("1A", "1B", "3A", "3B", "3C", "6A", "6B", "6C"); stopifnot(setequal(unique(long$org), ORG))

# ---- JSD, checked against the stats file ----
H <- function(p) { p <- p[p > 0]; -sum(p * log2(p)) }
jsd <- function(a, b) { p <- a / sum(a); q <- b / sum(b); H((p + q) / 2) - (H(p) + H(q)) / 2 }
vec <- function(lev, o) { x <- if (lev == "celltype") long[org == o, .(k = celltype, N)] else long[org == o, .(N = sum(N)), by = .(k = broad)]
  setNames(x$N, x$k)[if (lev == "celltype") CT_ORDER else c(BROAD_ORDER, "Other")] }
pairs <- rbindlist(lapply(c("celltype", "broad"), function(lev) rbindlist(lapply(combn(ORG, 2, simplify = FALSE), function(pr)
  data.table(level = lev, a = pr[1], b = pr[2], same_age = substr(pr[1], 1, 1) == substr(pr[2], 1, 1), jsd = jsd(vec(lev, pr[1]), vec(lev, pr[2])))))))
REF <- fread(file.path(D1, "fig1E_replicate_jsd_pairs.csv"))
chk <- merge(pairs, REF[, .(level, a, b, jsd_bits)], by = c("level", "a", "b")); stopifnot(nrow(chk) == 56, max(abs(chk$jsd - chk$jsd_bits)) < 1e-9)
AGE_OF <- c("1" = "1 month", "3" = "3 months", "6" = "6 months")
same <- pairs[same_age == TRUE][, age := AGE_OF[substr(a, 1, 1)]]
byage <- same[, .(n_pairs = .N, mean_jsd = mean(jsd), min_jsd = min(jsd), max_jsd = max(jsd),
                  pairs = paste(sprintf("%s-%s %.4f", a, b, jsd), collapse = "; ")), by = .(level, age)]
diffage <- pairs[same_age == FALSE, .(age = "different ages", n_pairs = .N, mean_jsd = mean(jsd), min_jsd = min(jsd), max_jsd = max(jsd), pairs = ""), by = level]
out_tab <- rbind(byage, diffage); fwrite(out_tab, file.path(D1, "fig1F_mean_jsd_by_age.csv"))
print(out_tab[, .(level, age, n_pairs, mean = round(mean_jsd, 4), min = round(min_jsd, 4), max = round(max_jsd, 4))])

# bracket geometry shared by both panels (y in % units above the 100% bar top; the y axis line stops at 100%)
Y_BR <- 104; Y_TIP <- 101.5; Y_TXT <- 106.5
add_brackets <- function(p, br, txt_pt) p +
  geom_segment(data = br, aes(x = x0, xend = x1, y = Y_BR, yend = Y_BR), inherit.aes = FALSE, linewidth = LW) +
  geom_segment(data = br, aes(x = x0, xend = x0, y = Y_TIP, yend = Y_BR), inherit.aes = FALSE, linewidth = LW) +
  geom_segment(data = br, aes(x = x1, xend = x1, y = Y_TIP, yend = Y_BR), inherit.aes = FALSE, linewidth = LW) +
  geom_text(data = br, aes(x = (x0 + x1) / 2, y = Y_TXT, label = lab), inherit.aes = FALSE, vjust = 0, family = FONT, size = TXT(txt_pt)) +
  scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%"), limits = c(0, 113), breaks = seq(0, 100, 25)) +
  guides(y = guide_axis(cap = "upper"))
n_org <- long[, .(n_org = uniqueN(org)), by = age][, `:=`(x0 = 0.75, x1 = n_org + 0.25)]

# ============================ Fig 1F: broad cell types, mean JSD ============================
LVB <- c(BROAD_ORDER, "Other")
compB <- long[, .(N = sum(N)), by = .(age, org, broad)][, pct := 100 * N / sum(N), by = org]
compB[, broad := factor(broad, levels = rev(LVB))]                       # first group at the bottom of each bar
mB <- byage[level == "broad"]
brB <- merge(n_org, mB[, .(age, n_pairs, mean_jsd)], by = "age")
brB[, lab := ifelse(n_pairs == 1, sprintf("JSD %.3f", mean_jsd), sprintf("mean JSD %.3f", mean_jsd))]
BASE <- 6.5 * S
pF <- ggplot(compB, aes(org, pct, fill = broad)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.1 * S, key_glyph = "point") +
  facet_grid(. ~ age, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = BROAD_COLS, breaks = LVB, labels = broad_lab[LVB], name = "Broad cell type") +
  labs(x = "Organoid", y = "Cell-type composition") +
  guides(fill = guide_legend(ncol = 2, byrow = FALSE, override.aes = list(shape = 21, colour = NA, size = 3.2 * S, stroke = 0))) +
  theme_classic(base_family = FONT, base_size = BASE) +
  theme(axis.text = element_text(size = 6 * S, colour = "black"), axis.title = element_text(size = 6.5 * S),
        axis.line = element_line(linewidth = LW), axis.ticks = element_line(linewidth = LW),
        strip.background = element_blank(), strip.text = element_text(size = 6.5 * S, face = "bold"),
        panel.spacing.x = unit(2.5 * S, "mm"),
        legend.title = element_text(size = 7.5 * S, face = "bold"), legend.text = element_text(size = 7 * S),
        legend.key.size = unit(3.4 * S, "mm"), legend.key.spacing.y = unit(0.7 * S, "mm"), legend.key.spacing.x = unit(1 * S, "mm"),
        legend.box.spacing = unit(5 * S, "mm"),
        plot.margin = margin(1 * S, 1 * S, 1 * S, 1 * S, "mm"))
pF <- add_brackets(pF, brB, 5.5)
outF <- file.path(D1, "Fig1F_broad_composition_mean_jsd.pdf"); save_pdf_scaled(pF, outF, W = 200, H = 52, S = S); cat("Wrote", outF, "\n")

# ============================ Fig S2C: all cell types, JSD range (old Fig 1F) ============================
compC <- long[N > 0][, pct := 100 * N / sum(N), by = org]
compC[, celltype := factor(celltype, levels = rev(CT_ORDER))]
present <- CT_ORDER[CT_ORDER %in% compC$celltype]
fmt <- function(v) ifelse(v < 0.01, sprintf("%.3f", v), sprintf("%.2f", v))
mC <- byage[level == "celltype"]
brC <- merge(n_org, mC[, .(age, n_pairs, min_jsd, max_jsd)], by = "age")
brC[, lab := ifelse(n_pairs == 1, paste("JSD", fmt(min_jsd)), paste0("JSD ", fmt(min_jsd), "–", fmt(max_jsd)))]
BASE2 <- 6.5 * S                                                          # Fig. S2 panel style (build_figS2_replicate_composition.R)
pC <- ggplot(compC, aes(org, pct, fill = celltype)) +
  geom_col(width = 0.78, colour = "white", linewidth = 0.08 * S, key_glyph = "point") +
  facet_grid(. ~ age, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = celltype_colours, breaks = present, labels = lab_of(present), name = NULL) +
  labs(x = NULL, y = "% of cells", title = "Cell types per organoid") +
  guides(fill = guide_legend(ncol = 2, byrow = FALSE, keyheight = unit(2.2 * S, "mm"), keywidth = unit(2.2 * S, "mm"),
                             override.aes = list(shape = 21, colour = NA, size = 2.2 * S, stroke = 0))) +
  theme_classic(base_family = FONT, base_size = BASE2) +
  theme(axis.text = element_text(size = BASE2 - 0.8 * S, colour = "black"), axis.title = element_text(size = BASE2 - 0.5 * S),
        axis.line = element_line(linewidth = LW), axis.ticks = element_line(linewidth = LW), axis.ticks.x = element_blank(),
        plot.title = element_text(size = BASE2, face = "bold"),
        legend.text = element_text(size = BASE2 - 1 * S), legend.key.spacing.y = unit(0.1 * S, "mm"), legend.key.spacing.x = unit(0.6 * S, "mm"),
        legend.margin = margin(0, 0, 0, -1 * S, "mm"), legend.box.spacing = unit(2 * S, "mm"),
        strip.background = element_blank(), strip.text = element_text(size = BASE2 - 0.8 * S, face = "bold"),
        panel.spacing.x = unit(1.2 * S, "mm"), plot.margin = margin(1 * S, 1 * S, 1 * S, 1 * S, "mm"))
pC <- add_brackets(pC, brC, 5)
outC <- file.path(D2, "FigS2C_celltype_composition_jsd.pdf"); save_pdf_scaled(pC, outC, W = 104, H = 63.1, S = S); cat("Wrote", outC, "\n")
