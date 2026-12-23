# Fig 3D, revision 10 (2026-10-21). A Fig S9-like Herring panel
# with a few main modules per lineage (cell states, sizes and other Herring-style information), the mRNA-splicing (G04)
# result, and which modules are enriched for RBPs, TFs and other key gene classes.
# One row per selected module (D_MODULES; default 4 per lineage, GlialPrec's 3), in Fig S9's within-lineage order:
#   module id + trend | size (isoforms, genes) | trajectory (median + 25-75th percentile band of member curves, as in S9) |
#   cell-state make-up (S9's percentage, stacked in trajectory order, colours as in panel C) |
#   gene-class enrichment (module_gene_class_compute.R: Mantel-Haenszel OR stratified by isoform number x expression; coloured
#   only at FDR < 0.05) | top two GO terms (first = strongest; second = strongest from another ontology; generic terms skipped;
#   equal FDR -> the more specific term) with -log10(FDR) bars (length capped at 30; colour = Fig S9's white -> red scale, saturating at 20). The neuronal G04 (mRNA splicing) rows are shaded.
# Inputs: the GO_valid_tested_background plot checkpoint (same as S9) and module_gene_class_enrichment.csv.
# Built at its assembly slot (PANEL_W_MM x PANEL_H_MM), drawn S x larger and scaled back (fig3_pdf_helpers.R). Output (PDF only):
# fig3_panelD_module_programs.pdf + _values.csv
# Revision 14: significance stars inside the gene-class tiles (* < 0.05, ** < 0.01, *** < 0.001, BH);
#   "Cell states" -> "Cell types". D_SUPP=1 draws the complete supplementary version (all 26 modules, three GO terms, 180 mm wide,
#   height from the row count) to FigS9_temporal_modules.pdf, replacing the older Herring-style S9 pages.
# Revision 15. Main panel only (D_LIGHT=1, the default; S9 keeps the full detail): one GO term per module, the strongest
#   biological process. Tried and rejected: cell-type stacks collapsed
#   to five groups, gene-class tiles showing enrichments only (D keeps the depletions), and size as isoforms only (genes are back).
# D_GO=text (then adopted as the main panel): the GO column is
#   the term alone, left-aligned beside the gene-class tiles, with no bars and no -log10 FDR key. The freed width goes into wider gaps
#   between the columns (COL_GAP), and the cell-type bars are thinner. D_GO=bars keeps the bar version ->
#   fig3_panelD_module_programs_GObars.pdf. S9 (D_SUPP=1) is unchanged.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(ggplot2) })
ROOT <- "."
UPD <- file.path(ROOT, "analysis/figures/fig3/updated")
source(file.path(UPD, "fig3_pdf_helpers.R"))
INPUTS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis",
                    "GO_valid_tested_background/herring_style_lineage_specific_isoform_trends/checkpoints/lineage_specific_plot_inputs.rds")
W <- as.numeric(Sys.getenv("PANEL_W_MM", "110.4")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "90")); S <- 4
SUPP <- Sys.getenv("D_SUPP") == "1"
LIGHT <- !SUPP && Sys.getenv("D_LIGHT", "1") == "1"                              # rev 15
N_GO <- if (SUPP) 3L else if (LIGHT) 1L else 2L; SUPP_ROW_MM <- 6.6
GO_TEXT <- !SUPP && Sys.getenv("D_GO", "text") == "text"                          # term only, no bars (default for D)
COL_GAP <- if (GO_TEXT) 2 else 0                                                  # extra mm between columns when the bars are gone
if (SUPP) W <- 180
SEL <- trimws(strsplit(Sys.getenv("D_MODULES", paste(
  "CFuPN-G01,CFuPN-G05,CFuPN-G04,CFuPN-G08,CPN-G02,CPN-G03,CPN-G04,CPN-G08,",
  "Astroglia-G01,Astroglia-G02,Astroglia-G06,Astroglia-G07,GlialPrec-G01,GlialPrec-G02,GlialPrec-G03", sep = "")), ",")[[1]])
if (SUPP) SEL <- character(0)                                                     # filled with every module below
HIGHLIGHT <- c("CFuPN-G04", "CPN-G04")
LINEAGES <- c("CFuPN", "CPN", "Astroglia", "GlialPrec")
LIN_COL <- c(CFuPN = "#377EB8", CPN = "#4DAF4A", Astroglia = "#E41A1C", GlialPrec = "#984EA3")
LIN_DISP <- c(CFuPN = "CFuPN", CPN = "CPN", Astroglia = "Astroglia", GlialPrec = "OPC")   # 2026-12-16: GlialPrec branch shown as "OPC"
CLASS_COL <- c("transient up" = "#B2182B", "early up" = "#F4A261", "mid up" = "#E76F51", "late up" = "#D95F02",
               "transient down" = "#B39B00", "early down" = "#67A9CF", "mid down" = "#2C7FB8", "late down" = "#2166AC")
source(file.path(UPD, "fig3_celltype_palette.R"))                                # 2026-12-16: shared with panel C and Fig S8A
CT_GROUPS <- FIG3_CT_GROUPS; CT_COL <- FIG3_CT_COL
GENE_CLASSES <- c("TF", "RBP", "Splicing", "Ribosomal", "Cell cycle", "Synapse")
GO_SKIP <- c("structural molecule activity")                                     # generic terms never shown
GO_SHORT <- c("structural constituent of ribosome" = "ribosome constituent",
              "RNA splicing, via transesterification reactions" = "RNA splicing",
              "RNA polymerase II transcription regulatory region sequence-specific DNA binding" = "Pol II regulatory DNA binding",
              "DNA-binding transcription factor activity, RNA polymerase II-specific" = "Pol II TF activity",
              "response to topologically incorrect protein" = "response to misfolded protein",
              "proton motive force-driven mitochondrial ATP synthesis" = "mitochondrial ATP synthesis",
              "active monoatomic ion transmembrane transporter activity" = "active ion transporter activity")
GO_MAX_CHARS <- if (SUPP) 44 else 29
FONT <- "Arial"; INK <- "#1A1A1A"; MUTED <- "#5A5A5A"; FAINT <- "#9A9A9A"; HAIR <- "#D9D9D9"
PT <- function(p) p * S / .pt                                                    # font size in pt at final size -> geom size

inp <- readRDS(INPUTS)
if (SUPP) SEL <- inp$summary_all$module
stopifnot(all(SEL %in% inp$summary_all$module))
# ── rows: lineage blocks, S9 order (curve maximum) inside a lineage ──
peak <- unlist(lapply(LINEAGES, function(l) { ce <- inp$lineage_results[[l]]$centres
  setNames((max.col(ce, ties.method = "first") - 1) / (ncol(ce) - 1), rownames(ce)) }))
rows <- inp$summary_all |> filter(module %in% SEL) |>
  transmute(lineage, module, id = sub("^.*-", "", module), trend_class, n_iso = n_isoforms, n_gene = n_annotated_genes,
            timing = centre_expression_timing, peak = unname(peak[module])) |>
  mutate(lineage = factor(lineage, LINEAGES)) |> arrange(lineage, peak, timing, module)

# ── vertical geometry (mm from the top) ──
HEAD <- 10.5; FOOT <- 8.5; GAP <- 1.3
# 2026-12-19: main panel only,
# gene-class column labels 5.2 -> 5.5 pt and every footer key 4.8 -> 5.5 pt (= D's column headers and the E/F keys), footer
# line spacing 2.1 -> 2.4 mm. S9 (D_SUPP=1) keeps 5.2 / 4.8 / 2.1. Old panel: backup_2026-12-19_panelD/.
CLS_PT <- if (SUPP) 5.2 else 5.5; KEY_PT <- if (SUPP) 4.8 else 5.5; KEY_DY <- if (SUPP) 2.1 else 2.4
n_gap <- n_distinct(rows$lineage) - 1
if (SUPP) H <- HEAD + FOOT + n_gap * GAP + nrow(rows) * SUPP_ROW_MM
ROW <- (H - HEAD - FOOT - n_gap * GAP) / nrow(rows)
rows <- rows |> mutate(block = as.integer(droplevels(lineage)), k = row_number(),
                       yc = HEAD + (k - 0.5) * ROW + (block - 1) * GAP, y = H - yc)   # y = plot coordinate (up)
cat(sprintf("%d modules, row height %.2f mm\n", nrow(rows), ROW))

# ── horizontal geometry (mm) ──
EXTRA <- max(0, W - 110.4)                                                       # rev 12: a wider slot widens the plots, not just the GO text
TRAJ_W <- 11.8 + 0.22 * EXTRA; CELL_W <- 12 + 0.20 * EXTRA; CLS_W <- 2.75 + 0.02 * EXTRA; GOB_W <- 8.3 + 0.10 * EXTRA
X <- list(strip = c(0, 2.4), label_r = 15.2, size = c(16.2, 23.2))
X$traj <- 29.6 + COL_GAP + c(0, TRAJ_W); X$cells <- X$traj[2] + 1.8 + COL_GAP + c(0, CELL_W); X$cls0 <- X$cells[2] + 1.8 + COL_GAP; X$cls_w <- CLS_W
X$go_bar <- c(W - 0.6 - GOB_W, W - 0.6); X$go_text_r <- X$go_bar[1] - 0.7
X$cls <- X$cls0 + (seq_along(GENE_CLASSES) - 0.5) * X$cls_w
X$go_text_l <- X$cls0 + length(GENE_CLASSES) * X$cls_w + 3 + COL_GAP            # GO_TEXT: terms start here, left-aligned
GO_CAP <- 30                                                                     # -log10(FDR) bar length cap
GO_COL_CAP <- 20                                                                 # colour: Fig S9's white -> red scale, saturating at 20
GO_RAMP <- colorRampPalette(c("#FFFFFF", "#B2182B"))(101)

# ── trajectories (S9: median + 25-75th percentile of member curves, 0-1 scaled) ──
TRAJ_H <- ROW * 0.78
curves <- bind_rows(lapply(seq_len(nrow(rows)), function(i) {
  res <- inp$lineage_results[[as.character(rows$lineage[i])]]
  mat <- res$curves[res$metadata$module == rows$module[i], , drop = FALSE]
  stopifnot(nrow(mat) == rows$n_iso[i])
  tibble(module = rows$module[i], t = (seq_len(ncol(mat)) - 1) / (ncol(mat) - 1), med = apply(mat, 2, median),
         lo = apply(mat, 2, quantile, 0.25), hi = apply(mat, 2, quantile, 0.75))
})) |> left_join(rows |> dplyr::select(module, y, trend_class), by = "module") |>
  mutate(x = X$traj[1] + t * diff(X$traj), y_med = y - TRAJ_H / 2 + TRAJ_H * med,
         y_lo = y - TRAJ_H / 2 + TRAJ_H * lo, y_hi = y - TRAJ_H / 2 + TRAJ_H * hi,
         band = colorRampPalette(c("white", CLASS_COL[trend_class][1]))(101)[43])
curves$band <- vapply(curves$trend_class, function(tc) colorRampPalette(c("white", CLASS_COL[[tc]]))(101)[43], "")

# ── cell-state stack ──
ct_order <- inp$composition_all |> group_by(cell_type) |> summarise(o = mean(cell_type_mean_relative_pseudotime), .groups = "drop") |>
  arrange(o) |> pull(cell_type)
stopifnot(all(ct_order %in% names(CT_COL)))
cells <- inp$composition_all |> filter(module %in% rows$module) |> mutate(cell_type = factor(cell_type, ct_order)) |>
  arrange(module, cell_type) |> group_by(module) |>
  mutate(f = module_expression_fraction / sum(module_expression_fraction), x1 = X$cells[1] + diff(X$cells) * cumsum(f),
         x0 = x1 - diff(X$cells) * f) |> ungroup() |> left_join(rows |> dplyr::select(module, y), by = "module")
CELL_H <- ROW * if (SUPP) 0.46 else 0.30   # thinner in D

# ── gene classes ──
gc <- read_csv(file.path(UPD, "module_gene_class_enrichment.csv"), show_col_types = FALSE) |> filter(module %in% rows$module) |>
  mutate(class = factor(class, GENE_CLASSES), sig = !is.na(fdr_mh) & fdr_mh < 0.05,
         l2 = pmax(pmin(log2(pmax(or_mh, 1e-3)), 2), -2)) |>
  left_join(rows |> dplyr::select(module, y), by = "module") |> mutate(x = X$cls[as.integer(class)])
div <- colorRampPalette(c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"))(201)
gc$fill <- ifelse(gc$sig, div[round((gc$l2 + 2) / 4 * 200) + 1], "#F2F2F2")
gc$stars <- ifelse(!gc$sig, "", ifelse(gc$fdr_mh < 0.001, "***", ifelse(gc$fdr_mh < 0.01, "**", "*")))
gc$star_ink <- ifelse(abs(gc$l2) > 1.1, "white", INK)                           # white on the dark tiles

# ── GO: strongest term, then the strongest from each other ontology, then the next strongest, up to N_GO ──
pick_go <- function(d) {
  d <- d |> filter(!Description %in% GO_SKIP) |> arrange(p.adjust, Count)
  if (LIGHT && any(d$source == "BP")) d <- d |> filter(source == "BP")            # rev 15: one term, a biological process
  if (!nrow(d)) return(d)
  out <- d[1, ]
  for (o in setdiff(unique(d$source), out$source)) if (nrow(out) < N_GO) out <- bind_rows(out, d |> filter(source == o) |> slice_head(n = 1))
  rest <- d |> filter(!ID %in% out$ID)
  if (nrow(out) < N_GO && nrow(rest)) out <- bind_rows(out, rest |> slice_head(n = N_GO - nrow(out)))
  out |> arrange(p.adjust, Count)
}
SP_T <- NA_real_                                                                  # set once ROW is known (below)
go <- inp$functional_selected |> filter(module %in% rows$module) |> group_by(module) |> group_modify(~ pick_go(.x)) |>
  mutate(slot = row_number(), n_terms = n()) |> ungroup() |>
  mutate(term = ifelse(Description %in% names(GO_SHORT), GO_SHORT[Description], Description),
         nl10 = -log10(p.adjust)) |>
  left_join(rows |> dplyr::select(module, y), by = "module") |>
  mutate(y_t = y + (n_terms - 1) * (ROW * 0.96 / N_GO) / 2 - (slot - 1) * (ROW * 0.96 / N_GO),
         x_end = X$go_bar[1] + diff(X$go_bar) * pmin(nl10, GO_CAP) / GO_CAP,
         fill = GO_RAMP[round(100 * pmin(nl10, GO_COL_CAP) / GO_COL_CAP) + 1])
too_long <- go$term[nchar(go$term) > GO_MAX_CHARS]
if (length(too_long)) stop("Add GO_SHORT entries for: ", paste(unique(too_long), collapse = "; "))
no_go <- rows |> filter(!module %in% go$module)                                 # e.g. CFuPN-G06 has no enriched term
if (!SUPP) stopifnot(nrow(no_go) == 0)

# ── draw (final-size mm coordinates; the device is S x larger) ──
blocks <- rows |> group_by(lineage) |> summarise(top = max(y) + ROW / 2, bot = min(y) - ROW / 2, .groups = "drop")
hl <- rows |> filter(module %in% HIGHLIGHT)
size_max <- max(inp$summary_all$n_isoforms)
sz <- bind_rows(rows |> transmute(module, y = y + ROW * 0.17, n = n_iso, fill = "#4D4D4D"),
                rows |> transmute(module, y = y - ROW * 0.17, n = n_gene, fill = "#B3B3B3")) |>
  mutate(x1 = X$size[1] + diff(X$size) * n / size_max)
BAR_T <- ROW * 0.26
yh <- H - HEAD + 1.2                                                             # header baseline
yf <- FOOT - 1.3                                                                 # first footer line
lw <- function(v) v * S
p <- ggplot() +
  geom_rect(data = hl, aes(xmin = X$strip[2] + 0.4, xmax = W, ymin = y - ROW / 2, ymax = y + ROW / 2), fill = "#F6F0CF") +
  geom_rect(data = blocks, aes(xmin = X$strip[1], xmax = X$strip[2], ymin = bot, ymax = top, fill = LIN_COL[as.character(lineage)])) +
  geom_text(data = blocks, aes(x = mean(X$strip), y = (top + bot) / 2, label = LIN_DISP[as.character(lineage)]), angle = 90, colour = "white",
            fontface = "bold", size = PT(5), family = FONT) +
  geom_text(data = rows, aes(x = X$label_r, y = y + ROW * 0.17, label = id), hjust = 1, fontface = "bold", size = PT(6),
            colour = INK, family = FONT) +
  geom_text(data = rows, aes(x = X$label_r, y = y - ROW * 0.2, label = trend_class), hjust = 1, size = PT(4.8),
            colour = MUTED, family = FONT) +
  geom_rect(data = sz, aes(xmin = X$size[1], xmax = x1, ymin = y - BAR_T / 2, ymax = y + BAR_T / 2, fill = fill)) +
  geom_text(data = sz, aes(x = x1 + 0.5, y = y, label = format(n, big.mark = ",")), hjust = 0, size = PT(4.8), colour = MUTED,
            family = FONT) +
  geom_rect(data = rows, aes(xmin = X$traj[1], xmax = X$traj[2], ymin = y - TRAJ_H / 2, ymax = y + TRAJ_H / 2),
            fill = "white", colour = HAIR, linewidth = lw(0.15)) +
  geom_ribbon(data = curves, aes(x = x, ymin = y_lo, ymax = y_hi, group = module, fill = band)) +
  geom_line(data = curves, aes(x = x, y = y_med, group = module), colour = INK, linewidth = lw(0.4)) +
  geom_rect(data = cells, aes(xmin = x0, xmax = x1, ymin = y - CELL_H / 2, ymax = y + CELL_H / 2, fill = CT_COL[as.character(cell_type)]),
            colour = "white", linewidth = lw(0.05)) +
  geom_tile(data = gc, aes(x = x, y = y, fill = fill), width = X$cls_w * 0.9, height = ROW * 0.72) +
  geom_text(data = gc |> filter(sig), aes(x = x, y = y - ROW * 0.08, label = stars), colour = gc$star_ink[gc$sig], size = PT(if (SUPP) 5 else 4.4),
            family = FONT, fontface = "bold") +
  {if (GO_TEXT) geom_text(data = go, aes(x = X$go_text_l, y = y_t, label = term), hjust = 0, size = PT(5.5), colour = INK, family = FONT)
   else list(geom_text(data = go, aes(x = X$go_text_r, y = y_t, label = term), hjust = 1, size = PT(5.2), colour = INK, family = FONT),
             geom_rect(data = go, aes(xmin = X$go_bar[1], xmax = x_end, ymin = y_t - ROW * 0.26 / N_GO, ymax = y_t + ROW * 0.26 / N_GO, fill = fill),
                       colour = "grey45", linewidth = lw(0.08)))} +
  # headers
  annotate("text", x = X$label_r, y = yh, label = "Module", hjust = 1, vjust = 0, fontface = "bold", size = PT(5.5), colour = INK, family = FONT) +
  annotate("text", x = X$size[1], y = yh, label = "Size", hjust = 0, vjust = 0, fontface = "bold", size = PT(5.5), colour = INK, family = FONT) +
  annotate("text", x = mean(X$traj), y = yh, label = "Trajectory", vjust = 0, fontface = "bold", size = PT(5.5), colour = INK, family = FONT) +
  annotate("text", x = mean(X$cells), y = yh, label = "Cell types", vjust = 0, fontface = "bold", size = PT(5.5), colour = INK, family = FONT) +
  annotate("text", x = X$cls, y = yh, label = GENE_CLASSES, angle = 90, hjust = 0, size = PT(CLS_PT), colour = INK, family = FONT) +
  annotate("text", x = if (GO_TEXT) X$go_text_l else X$go_text_r, y = yh, label = if (LIGHT) "Top GO biological process" else "Top GO terms",
           hjust = if (GO_TEXT) 0 else 1, vjust = 0, fontface = "bold", size = PT(5.5), colour = INK, family = FONT) +
  # footers: pseudotime axis, cell-state note, odds-ratio key, GO scale
  annotate("text", x = X$traj, y = yf, label = c("root", "tip"), hjust = c(0, 1), size = PT(KEY_PT), colour = MUTED, family = FONT) +
  annotate("text", x = mean(X$traj), y = yf - KEY_DY, label = "pseudotime", size = PT(KEY_PT), colour = MUTED, family = FONT) +
  annotate("text", x = mean(X$cells), y = yf, label = "early → late", size = PT(KEY_PT), colour = MUTED, family = FONT) +
  annotate("text", x = mean(X$cells), y = yf - KEY_DY, label = if (SUPP) "(colours as in Fig. 3C)" else "(as in C)", size = PT(KEY_PT), colour = MUTED, family = FONT) +
  {if (nrow(no_go)) geom_text(data = no_go, aes(x = X$go_text_r, y = y, label = "no enriched term"), hjust = 1, size = PT(5), colour = FAINT, family = FONT, fontface = "italic")} +
  annotate("rect", xmin = X$size[1], xmax = X$size[1] + 1.6, ymin = yf - 0.55 - c(0, KEY_DY), ymax = yf + 0.55 - c(0, KEY_DY),
           fill = c("#4D4D4D", "#B3B3B3")) +
  annotate("text", x = X$size[1] + 2.2, y = yf - c(0, KEY_DY), label = c("isoforms", "genes"), hjust = 0, size = PT(KEY_PT),
           colour = MUTED, family = FONT) +
  annotate("rect", xmin = X$cls0 + seq(0, 6 * X$cls_w - 6 * X$cls_w / 41, length.out = 41), xmax = X$cls0 + seq(6 * X$cls_w / 41, 6 * X$cls_w, length.out = 41),
           ymin = yf - 0.6, ymax = yf + 0.6, fill = div[round(seq(1, 201, length.out = 41))]) +
  annotate("text", x = X$cls0 + c(0, 3, 6) * X$cls_w, y = yf - KEY_DY, label = c("≤0.25", "1", "≥4"), size = PT(KEY_PT),
           colour = MUTED, family = FONT) +
  annotate("text", x = X$cls0 + 3 * X$cls_w, y = yf - 2 * KEY_DY, label = "odds ratio (FDR < 0.05)", size = PT(KEY_PT), colour = MUTED, family = FONT) +
  {if (!GO_TEXT) list(
    annotate("rect", xmin = X$go_bar[1] + diff(X$go_bar) * (0:40) / 41, xmax = X$go_bar[1] + diff(X$go_bar) * (1:41) / 41,
             ymin = yf - 0.6, ymax = yf + 0.6, fill = GO_RAMP[round(seq(1, 101, length.out = 41))]),
    annotate("rect", xmin = X$go_bar[1], xmax = X$go_bar[2], ymin = yf - 0.6, ymax = yf + 0.6, fill = NA, colour = "grey60",
             linewidth = lw(0.08)),
    annotate("text", x = X$go_bar, y = yf - KEY_DY, label = c("0", "\u226520"), hjust = c(0, 1), size = PT(KEY_PT), colour = MUTED, family = FONT),
    annotate("text", x = X$go_bar[2], y = yf - 2 * KEY_DY, label = "\u2212log10 FDR", hjust = 1, size = PT(KEY_PT), colour = MUTED, family = FONT))} +
  scale_fill_identity() +
  coord_cartesian(xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0), plot.background = element_rect(fill = "white", colour = NA))

out <- file.path(UPD, if (SUPP) "FigS9_temporal_modules.pdf" else if (GO_TEXT) "fig3_panelD_module_programs.pdf" else "fig3_panelD_module_programs_GObars.pdf")
save_pdf_scaled(p, out, W, H, S)
write_csv(bind_rows(
  rows |> transmute(module, panel = "module", key = trend_class, value = peak, n = n_iso, n2 = n_gene),
  cells |> transmute(module, panel = "cell_states", key = as.character(cell_type), value = f),
  gc |> transmute(module, panel = "gene_class", key = as.character(class), value = or_mh, fdr = fdr_mh, n = n_class_in_module),
  go |> transmute(module, panel = "GO", key = paste(source, ID), label = Description, value = nl10, n = Count)),
  file.path(UPD, if (SUPP) "FigS9_temporal_modules_values.csv" else "fig3_panelD_module_programs_values.csv"))
cat(sprintf("Wrote %s (%.1f x %.1f mm)\n", out, W, H))
