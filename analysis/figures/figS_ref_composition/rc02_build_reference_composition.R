#!/usr/bin/env Rscript
# =============================================================================
# rc02 - cell-type composition of our long-read organoids vs published PGP1 short-read organoids (same line, same protocol),
# per time point (2026-12-11). Answers the manuscript comment asking for a direct comparison with published short-read data for
# "Clustering and cell-type identification using only long-read reads identified the expected cell-types at each timepoint".
#
# References (PGP1 only; no 1-month PGP1 data in Velasco 2019 / Uzquiano 2022, so 1 month comes from Paulsen 2022):
#   1 month : Paulsen et al. 2022 Nature (SCP1129), PGP1 SUV420H1 experiment, CONTROL organoids only, 35 d.i.v.
#             data/external/Paulson/meta_all.txt (CellType per cell)
#   3, 6 mo : Uzquiano et al. 2022 Cell (SCP1756), PGP1 organoids; cell types from rc01 (public portal API)
#             data/external/uzquiano/uzquiano_PGP1_3m_6m_celltypes.tsv
# Ours      : analysis/figures/figS1/s1_per_cell_metrics.csv (9,613 final cells, annotated cell types).
# Labels are harmonised at the cell-type level (not the 9 broad groups); merges only where a dataset does not split a type
# (newborn + mature CFuPN / CPN; cycling progenitors into aRG). 'Unknown' cells are dropped from every dataset before computing %.
# Cell types are shown at an age if their mean % is >= 0.5 in either dataset (MIN_PCT). Bars = mean of organoids; points = organoids.
# Outputs (this folder): FigS_reference_composition.pdf (PDF only), rc02_composition_per_organoid.csv, rc02_composition_summary.csv,
#                        rc02_label_harmonisation.csv. Run from the project root (seconds).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); OUT_DIR_RC <- file.path(ROOT, "analysis/figures/figS_ref_composition")

# ---- label harmonisation (source label -> shared cell type) ----
HARM_ORDER <- c("aRG (incl. cycling)", "oRG", "oRG/Astroglia", "Astroglia", "Glial precursors/OPC", "IPs", "Subcortical progenitors",
                "Cortical hem", "Cajal-Retzius", "Neural crest", "Preplate/subplate neurons", "Newborn PNs", "Newborn DL PNs", "DL PNs",
                "Projection neurons", "CFuPNs", "CPNs", "IN progenitors", "Immature IN")
MAP <- rbindlist(list(
  data.table(source = "This study", label = c("aRG", "aRG (cycling)", "oRG", "oRG/Astroglia", "Astroglia", "Oligo progenitors", "IPs",
             "Subcortical progenitors", "CH", "Cajal-Retzius", "pre-delaminating Neural Crest", "Preplate/Subplate Neurons", "Newborn DL PNs",
             "DL PNs", "Progenitors neurons", "Newborn CFuPNs", "CFuPNs", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN"),
             harm = c("aRG (incl. cycling)", "aRG (incl. cycling)", "oRG", "oRG/Astroglia", "Astroglia", "Glial precursors/OPC", "IPs",
             "Subcortical progenitors", "Cortical hem", "Cajal-Retzius", "Neural crest", "Preplate/subplate neurons", "Newborn DL PNs",
             "DL PNs", "Projection neurons", "CFuPNs", "CFuPNs", "CPNs", "CPNs", "IN progenitors", "Immature IN")),
  data.table(source = "Paulsen 2022", label = c("aRG", "Cycling Progenitors", "IPCs", "Subcortical", "Cortical Hem", "Newborn PNs",
             "Newborn DL PNs", "GABAergic Neurons 1"),
             harm = c("aRG (incl. cycling)", "aRG (incl. cycling)", "IPs", "Subcortical progenitors", "Cortical hem", "Newborn PNs",
             "Newborn DL PNs", "Immature IN")),
  data.table(source = "Uzquiano 2022", label = c("aRG", "oRG", "oRG II", "oRG/Astroglia", "Astroglia", "Glial precursors", "IP",
             "Cajal Retzius", "Unspecified PN", "CFuPN", "Newborn CFuPN", "CPN", "Newborn CPN", "IN progenitors", "Immature IN"),
             harm = c("aRG (incl. cycling)", "oRG", "oRG", "oRG/Astroglia", "Astroglia", "Glial precursors/OPC", "IPs", "Cajal-Retzius",
             "Projection neurons", "CFuPNs", "CFuPNs", "CPNs", "CPNs", "IN progenitors", "Immature IN"))))
stopifnot(all(MAP$harm %in% HARM_ORDER))
DROP <- c("Unknown")

# ---- per-cell tables: dataset, age, organoid, label ----
ours <- fread(file.path(ROOT, "analysis/figures/figS1/s1_per_cell_metrics.csv"))
ours <- ours[, .(source = "This study", age = c(one_month = "1 month", three_month = "3 months", six_month = "6 months")[time_point],
                 organoid = sub("^org_", "", sample), label = celltype)]
pau <- fread(file.path(ROOT, "data/external/Paulson/meta_all.txt"), skip = 2, header = FALSE,
             col.names = names(fread(file.path(ROOT, "data/external/Paulson/meta_all.txt"), nrows = 0)))
pau <- pau[donor_id == "PGP1" & Condition == "wt"]
stopifnot(nrow(pau) == 23237, all(pau$dataset == "SUV_PGP1_1m"))
pau <- pau[, .(source = "Paulsen 2022", age = "1 month", organoid = biosample_id, label = CellType)]
uzq <- fread(file.path(ROOT, "data/external/uzquiano/uzquiano_PGP1_3m_6m_celltypes.tsv"))
stopifnot(nrow(uzq) == 45420 + 35967)
uzq <- uzq[, .(source = "Uzquiano 2022", age, organoid, label = celltype)]
cells <- rbind(ours, pau, uzq)

unmapped <- cells[!label %in% DROP][!MAP, on = .(source, label)][, .N, by = .(source, label)]
if (nrow(unmapped)) { print(unmapped); stop("unmapped labels") }
dropped <- cells[label %in% DROP, .N, by = .(source, age)]
cells <- cells[!label %in% DROP][MAP, harm := i.harm, on = .(source, label)]
cells[, dataset := ifelse(source == "This study", "This study", "Reference")]

# ---- composition per organoid and summary ----
per_org <- cells[, .N, by = .(dataset, source, age, organoid, harm)]
per_org <- per_org[CJ(organoid = unique(organoid), harm = HARM_ORDER), on = .(organoid, harm)]  # complete zeros per organoid
per_org[, `:=`(dataset = dataset[!is.na(dataset)][1], source = source[!is.na(source)][1], age = age[!is.na(age)][1]), by = organoid]
per_org[is.na(N), N := 0L][, pct := 100 * N / sum(N), by = organoid]
summ <- per_org[, .(n_organoids = .N, cells = sum(N), mean_pct = mean(pct), min_pct = min(pct), max_pct = max(pct)),
                by = .(dataset, source, age, harm)]
summ[, pooled_pct := 100 * cells / sum(cells), by = .(dataset, age)]
MIN_PCT <- 0.5   # show a cell type at an age if its mean % is >= 0.5 in either dataset (drops e.g. 4 Paulsen GABAergic cells at 1 month)
keep <- summ[, .(show = any(mean_pct >= MIN_PCT)), by = .(age, harm)][show == TRUE]
summ <- summ[keep, on = .(age, harm)][, show := NULL]; per_org <- per_org[keep, on = .(age, harm)][, show := NULL]

fwrite(per_org[order(age, dataset, organoid, match(harm, HARM_ORDER))][, pct := round(pct, 2)],
       file.path(OUT_DIR_RC, "rc02_composition_per_organoid.csv"))
fwrite(summ[order(age, match(harm, HARM_ORDER), dataset)][, c("mean_pct", "min_pct", "max_pct", "pooled_pct") :=
       lapply(.SD, round, 2), .SDcols = c("mean_pct", "min_pct", "max_pct", "pooled_pct")],
       file.path(OUT_DIR_RC, "rc02_composition_summary.csv"))
fwrite(MAP[order(source, match(harm, HARM_ORDER))], file.path(OUT_DIR_RC, "rc02_label_harmonisation.csv"))

# ---- console summary ----
cat("Unknown cells dropped:\n"); print(dropped)
cat("\nOrganoids and cells per dataset x age:\n")
print(cells[, .(organoids = uniqueN(organoid), cells = .N), by = .(source, age)][order(age, source)])
w <- dcast(summ, age + harm ~ dataset, value.var = "mean_pct")[order(age, match(harm, HARM_ORDER))]
w[, `:=`(`This study` = round(`This study`, 1), Reference = round(Reference, 1))]; print(w)

# ---- figure (Fig 1 style: Arial, draw at 4x and shrink with Ghostscript) ----
S <- 4; FONT <- "Arial"; BASE <- 6.5 * S
save_pdf_scaled <- function(p, out, W, H, S) {
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}
AGE_COL <- c("1 month" = "#00A6FF", "3 months" = "#C79800", "6 months" = "#F8766D"); REF_COL <- "#A6A6A6"
n_lab <- cells[, .(o = uniqueN(organoid), n = .N), by = .(dataset, source, age)]
facet_lab <- sapply(names(AGE_COL), function(a) {
  r <- n_lab[age == a & dataset == "Reference"]; t <- n_lab[age == a & dataset == "This study"]
  sprintf("%s  |  this study: %d organoids, %s cells  |  reference: %s, PGP1%s, %d organoids, %s cells", a, t$o, format(t$n, big.mark = ","),
          sub(" (\\d{4})", " et al., \\1", r$source), if (a == "1 month") " controls, 35 days" else "", r$o, format(r$n, big.mark = ","))
})
lv_key <- c(paste("This study,", names(AGE_COL)), "Published PGP1 short-read reference")
summ[, key := ifelse(dataset == "This study", paste("This study,", age), lv_key[4])]
per_org[, key := ifelse(dataset == "This study", paste("This study,", age), lv_key[4])]
for (d in list(summ, per_org)) d[, `:=`(harm = factor(harm, HARM_ORDER), key = factor(key, lv_key), facet = factor(facet_lab[age], facet_lab))]
key_col <- setNames(c(AGE_COL, REF_COL), lv_key)

p <- ggplot(summ, aes(harm, mean_pct, fill = key)) +
  geom_col(position = position_dodge(width = 0.8, preserve = "single"), width = 0.75) +
  geom_point(data = per_org, aes(y = pct, group = key), position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.8, seed = 7),
             shape = 21, fill = "white", colour = "black", size = 0.95 * S, stroke = 0.25 * S, show.legend = FALSE) +
  facet_wrap(~ facet, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = key_col, breaks = lv_key, name = NULL, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
  labs(x = NULL, y = "% of cells") +
  guides(fill = guide_legend(nrow = 1, override.aes = list(colour = NA))) +
  theme_classic(base_family = FONT, base_size = BASE) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6 * S, colour = "black"), axis.text.y = element_text(size = 6 * S, colour = "black"),
        axis.title.y = element_text(size = 6.5 * S), strip.background = element_blank(),
        strip.text = element_text(size = 6.5 * S, face = "bold", hjust = 0), legend.position = "top", legend.text = element_text(size = 6 * S),
        legend.key.size = unit(2.6 * S, "mm"), axis.line = element_line(linewidth = 0.25 * S), axis.ticks = element_line(linewidth = 0.25 * S),
        panel.spacing.y = unit(3 * S, "mm"), plot.margin = margin(2 * S, 2 * S, 2 * S, 2 * S, "mm"))
save_pdf_scaled(p, file.path(OUT_DIR_RC, "FigS_reference_composition.pdf"), W = 180, H = 175, S = S)
cat("\nWrote", file.path(OUT_DIR_RC, "FigS_reference_composition.pdf"), "\n")
