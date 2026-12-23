#!/usr/bin/env Rscript
# =============================================================================
# rc04 - expression-level check of our long-read cell types against published PGP1 short-read organoid cell types, per time point
# (2026-12-11). The two quantitative panels prioritised from the co-author/reviewer-style list:
#  (1) Correlation heatmap. Pseudobulk log2(CPM + 1) per cell type over shared genes; genes = reference markers (top N_MARK per reference
#      cell type by log2 CPM minus the mean of the other reference types, CPM >= 20 in that type; chosen in the REFERENCE only); each gene
#      z-scored across cell types within its own dataset (removes gene-level platform differences between long and short reads); Pearson r.
#  (2) Label transfer. Seurat FindTransferAnchors/TransferData (reference PCA, 2,000 variable genes, 30 dims; reference capped at
#      CAP_PER_TYPE cells per type) of our cells onto the reference at the same age; % of each of our cell types assigned to each
#      reference type + median prediction score.
# Our labels come from manual sub-cluster annotation (analysis/cell_types/assign_cell_types_*.qmd), not from transfer from these
# references, so the transfer is an independent check. Reference 'Unknown' cells and reference types with < MIN_REF_CELLS cells excluded.
# Inputs: our RNA counts (merged no-MT object; cached to rc04_ours_rna_counts.qs), rc03 reference (Velasco GEO counts + Uzquiano labels),
#         optional 1-month Paulsen reference (rc03b, built when the SCP1129 matrix is downloaded), rc02_label_harmonisation.csv.
# Figure rows (one per time point): correlation | shared marker genes (rc06_marker_overlap.csv; run rc06 first) | label transfer |
#   median prediction score. Boxes = expected match (same shared cell type in the rc02 harmonisation, i.e. matched by name).
# Outputs (this folder): FigS_reference_expression.pdf, rc04_correlation.csv, rc04_transfer_<age>.csv (per cell; cached),
#   rc04_transfer_summary.csv. Run from the project root in the background (~20-30 min cold; seconds once cached).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(ggplot2); library(patchwork); library(qs) })
ROOT <- getwd(); OUT_DIR_RC <- file.path(ROOT, "analysis/figures/figS_ref_composition")
CACHE_OURS <- file.path(OUT_DIR_RC, "rc04_ours_rna_counts.qs")
REF_QS <- c(velasco = file.path(ROOT, "data/external/velasco_GSE129519/pgp1_ref_3m_6m_counts_uzquiano_labels.qs"),
            paulsen = file.path(ROOT, "data/external/Paulson/pgp1_ref_1m_counts_paulsen_labels.qs"))
MIN_REF_CELLS <- 50; N_MARK <- 50; MIN_CPM <- 20; CAP_PER_TYPE <- 1500; DIMS <- 1:30; DROP <- "Unknown"
AGES <- c("1 month", "3 months", "6 months")
# 2026-12-16: our neural crest cells (33, 1 month; not cortical) are left out of the comparison. The cached label transfer was run
# with them in the query; their rows are simply dropped (transfer is not shown in Fig. S3).
OUR_DROP <- "pre-delaminating Neural Crest"

OUR_ORDER <- c("aRG", "aRG (cycling)", "oRG", "oRG/Astroglia", "Astroglia", "Oligo progenitors", "IPs", "Subcortical progenitors", "CH",
  "Cajal-Retzius", "pre-delaminating Neural Crest", "Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs", "Progenitors neurons",
  "Newborn CFuPNs", "CFuPNs", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN")
REF_ORDER <- c("aRG", "Cycling Progenitors", "oRG", "oRG II", "oRG/Astroglia", "Astroglia", "Glial precursors", "IP", "IPCs", "Subcortical",
  "Cortical Hem", "Cajal Retzius", "Newborn PNs", "Newborn DL PNs", "Unspecified PN", "Newborn CFuPN", "CFuPN", "Newborn CPN", "CPN",
  "IN progenitors", "Immature IN", "GABAergic Neurons 1")
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")                     # Fig 1 display names
lab_of <- function(x) unname(ifelse(x %in% names(ct_lab), ct_lab[x], x))

# ---- our RNA counts (cache; the merged object takes a few minutes to load) ----
if (!file.exists(CACHE_OURS)) {
  suppressPackageStartupMessages(library(Seurat))
  obj <- qread(file.path(ROOT, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"))
  obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
  cnt <- as(LayerData(obj, assay = "RNA", layer = "counts"), "CsparseMatrix")
  md <- as.data.table(obj@meta.data, keep.rownames = "cell")[, .(cell, organoid = orig.ident,
          age = c(one_month = "1 month", three_month = "3 months", six_month = "6 months")[time_point], celltype = as.character(celltype))]
  stopifnot(identical(colnames(cnt), md$cell), ncol(cnt) == 9613, !anyNA(md$age))
  qsave(list(counts = cnt, meta = md), CACHE_OURS); rm(obj, cnt); invisible(gc())
}
O <- qread(CACHE_OURS)

# ---- references: list of (counts, meta with age + celltype + source) ----
REF <- list(); REF_NAME <- c()
if (file.exists(REF_QS[["paulsen"]])) { R1 <- qread(REF_QS[["paulsen"]]); REF[["1 month"]] <- R1; REF_NAME["1 month"] <- "Paulsen et al., 2022" }
R36 <- qread(REF_QS[["velasco"]])
for (a in c("3 months", "6 months")) {
  k <- R36$meta$age == a
  REF[[a]] <- list(counts = R36$counts[, k], meta = R36$meta[k]); REF_NAME[a] <- "Uzquiano et al., 2022"
}
rm(R36); invisible(gc())
AGES <- intersect(AGES, names(REF))
HARM <- fread(file.path(OUT_DIR_RC, "rc02_label_harmonisation.csv"))           # source, label, harm (shared cell type)

logcpm <- function(pb) log2(t(t(pb) / colSums(pb)) * 1e6 + 1)
pseudobulk <- function(cnt, grp) { f <- factor(grp); m <- cnt %*% t(fac2sparse(f)); colnames(m) <- levels(f); as.matrix(m) }

cor_all <- list(); tr_all <- list(); info <- list()
for (a in AGES) {
  R <- REF[[a]]; om <- O$meta[age == a & !celltype %in% c(DROP, OUR_DROP)]
  rtab <- R$meta[!celltype %in% DROP, .N, by = celltype][N >= MIN_REF_CELLS]
  rm_ <- R$meta[celltype %in% rtab$celltype]
  stopifnot(all(rtab$celltype %in% REF_ORDER), all(om$celltype %in% OUR_ORDER))
  rg <- rownames(R$counts); if (anyDuplicated(rg)) stop("duplicated reference gene names")
  shared <- intersect(rownames(O$counts), rg)
  shared <- shared[!grepl("^MT-|^RP[SL]\\d", shared)]
  cat(sprintf("\n== %s: ours %d cells / %d types; reference %d cells / %d types; %d shared genes\n", a, nrow(om), uniqueN(om$celltype),
              nrow(rm_), nrow(rtab), length(shared)))

  # (1) correlation of z-scored pseudobulk profiles over reference markers
  lr <- logcpm(pseudobulk(R$counts[shared, rm_$cell], rm_$celltype))
  lo <- logcpm(pseudobulk(O$counts[shared, om$cell], om$celltype))
  spec <- sapply(colnames(lr), function(t) lr[, t] - rowMeans(lr[, setdiff(colnames(lr), t), drop = FALSE]))
  mk <- unique(unlist(lapply(colnames(lr), function(t) {
    ok <- lr[, t] >= log2(MIN_CPM + 1); head(names(sort(spec[ok, t], decreasing = TRUE)), N_MARK) })))
  z <- function(m) { s <- apply(m, 1, sd); t(scale(t(m[s > 0, , drop = FALSE]))) }
  zr <- z(lr[mk, , drop = FALSE]); zo <- z(lo[mk, , drop = FALSE]); g <- intersect(rownames(zr), rownames(zo))
  cm <- cor(zo[g, ], zr[g, ])
  cat(sprintf("   correlation: %d reference marker genes (%d variable in both datasets)\n", length(mk), length(g)))
  cor_all[[a]] <- as.data.table(as.table(cm))[, .(age = a, ours = V1, ref = V2, r = N)]

  # (2) label transfer (cached per age)
  tcache <- file.path(OUT_DIR_RC, sprintf("rc04_transfer_%s.csv", sub(" ", "_", a)))
  if (!file.exists(tcache)) {
    suppressPackageStartupMessages(library(Seurat)); t0 <- Sys.time()
    set.seed(1); rsub <- rm_[, .SD[sample(.N, min(.N, CAP_PER_TYPE))], by = celltype]
    r <- CreateSeuratObject(R$counts[shared, rsub$cell]); r$celltype <- rsub$celltype
    r <- RunPCA(ScaleData(FindVariableFeatures(NormalizeData(r, verbose = FALSE), nfeatures = 2000, verbose = FALSE), verbose = FALSE),
                npcs = max(DIMS), verbose = FALSE)
    q <- NormalizeData(CreateSeuratObject(O$counts[shared, om$cell]), verbose = FALSE)
    anc <- FindTransferAnchors(reference = r, query = q, dims = DIMS, reference.reduction = "pca", verbose = FALSE)
    pr <- TransferData(anc, refdata = r$celltype, dims = DIMS, verbose = FALSE)
    tr <- data.table(cell = rownames(pr), age = a, predicted = pr$predicted.id, score = pr$prediction.score.max)
    tr <- merge(om[, .(cell, organoid, celltype)], tr, by = "cell"); stopifnot(nrow(tr) == nrow(om))
    fwrite(tr, tcache); cat(sprintf("   transfer: %d reference cells, %.1f min\n", nrow(rsub), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  tr_all[[a]] <- fread(tcache)[!celltype %in% OUR_DROP]
  info[[a]] <- data.table(age = a, ref = REF_NAME[[a]], ours_cells = nrow(om), ref_cells = nrow(rm_), n_genes = length(g))
}
COR <- rbindlist(cor_all); TR <- rbindlist(tr_all); INFO <- rbindlist(info)

# ---- expected matches (same shared cell type in the rc02 harmonisation) ----
hm_o <- HARM[source == "This study", .(ours = label, h_o = harm)]
hm_r <- HARM[source != "This study", .(src = source, ref = label, h_r = harm)]
COR[, src := ifelse(age == "1 month", "Paulsen 2022", "Uzquiano 2022")]
COR <- merge(merge(COR, hm_o, by = "ours", all.x = TRUE), hm_r, by = c("src", "ref"), all.x = TRUE)
COR[, expected := !is.na(h_o) & !is.na(h_r) & h_o == h_r]
# 2026-12-16: at 1 month Paulsen et al. annotate the early-born neurons under different names, so
# the boxes mark the CORRESPONDING population (as stated in the Fig. S3 legend), not the same name: our newborn DL PNs -> Newborn PNs,
# DL PNs -> Newborn DL PNs, preplate/subplate neurons -> Subcortical. The name-only pairs newborn DL PNs -> Newborn DL PNs and
# subcortical progenitors -> Subcortical (r = -0.32; best match Cycling Progenitors) are no longer counted as matches.
# Second round: ONE box per row at 1 month (aRG -> aRG, aRG (cycling) -> Cycling Progenitors; the secondary aRG/Cycling cross boxes
# removed), and no box for 3-month aRG (cycling) -> aRG (r = 0.04; Uzquiano et al. annotate no cycling population at 3 months; ours
# match their IP/oRG). Rows left without a box are drawn as a separate "no counterpart" block (rc08).
OVR <- data.table(age = c(rep("1 month", 7), "3 months"),
                  ours = c("Newborn DL PNs", "DL PNs", "Preplate/Subplate Neurons", "Newborn DL PNs", "Subcortical progenitors",
                           "aRG", "aRG (cycling)", "aRG (cycling)"),
                  ref = c("Newborn PNs", "Newborn DL PNs", "Subcortical", "Newborn DL PNs", "Subcortical", "Cycling Progenitors", "aRG", "aRG"),
                  set = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
stopifnot(nrow(COR[OVR, on = .(age, ours, ref), nomatch = 0]) == nrow(OVR))
COR[OVR, on = .(age, ours, ref), expected := i.set]

PCT <- TR[, .N, by = .(age, ours = celltype, ref = predicted)][, pct := 100 * N / sum(N), by = .(age, ours)]
PCT <- PCT[unique(COR[, .(age, ours, ref, expected)]), on = .(age, ours, ref)][is.na(pct), `:=`(N = 0L, pct = 0)]
SC <- TR[, .(n = .N, median_score = median(score)), by = .(age, ours = celltype)]

summ <- COR[, .SD[order(-r)][1, .(best_ref_by_r = ref, best_r = round(r, 2))], by = .(age, ours)]
summ <- merge(summ, COR[expected == TRUE, .(expected_ref = paste(ref, collapse = " / "), r_expected = round(max(r), 2)), by = .(age, ours)],
              by = c("age", "ours"), all.x = TRUE)
summ <- merge(summ, PCT[, .SD[order(-pct)][1, .(top_transfer = ref, top_pct = round(pct, 1))], by = .(age, ours)], by = c("age", "ours"))
summ <- merge(summ, PCT[expected == TRUE, .(pct_to_expected = round(sum(pct), 1)), by = .(age, ours)], by = c("age", "ours"), all.x = TRUE)
summ <- merge(summ, SC[, .(age, ours, n_cells = n, median_score = round(median_score, 2))], by = c("age", "ours"))
summ <- summ[order(match(age, AGES), match(ours, OUR_ORDER))]
fwrite(COR[order(match(age, AGES), match(ours, OUR_ORDER), match(ref, REF_ORDER)), .(age, ours, ref, r = round(r, 3), expected)],
       file.path(OUT_DIR_RC, "rc04_correlation.csv"))
fwrite(summ, file.path(OUT_DIR_RC, "rc04_transfer_summary.csv"))
cat("\n"); print(INFO); print(summ[, .(age, ours, best_ref_by_r, best_r, expected_ref, r_expected, top_transfer, top_pct, pct_to_expected, median_score)])

# ---- figure: per age, correlation | shared markers | transfer matrix | median prediction score (Fig 1 style, draw at 4x) ----
S <- 4; FONT <- "Arial"; BASE <- 6.5 * S; TXT <- function(pt) pt * S / .pt; TILE <- 4.4   # heatmap tile size, mm
OV <- fread(file.path(OUT_DIR_RC, "rc06_marker_overlap.csv"))[!ours %in% OUR_DROP]   # rc06 table still has neural crest
stopifnot(identical(sort(unique(paste(OV$age, OV$ours, OV$ref))), sort(unique(paste(COR$age, COR$ours, COR$ref)))))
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
        plot.title = element_text(size = 6.5 * S, face = "bold", hjust = 0), plot.subtitle = element_text(size = 5.5 * S, hjust = 0),
        legend.title = element_text(size = 6 * S),
        legend.text = element_text(size = 5.5 * S), legend.key.height = unit(1.8 * S, "mm"), legend.key.width = unit(6.5 * S, "mm"),
        legend.title.position = "top", legend.margin = margin(0, 2.5 * S, 0, 2.5 * S, "mm"),
        plot.margin = margin(1 * S, 1 * S, 1 * S, 1 * S, "mm"))
rows <- list()
for (a in AGES) {
  ro <- intersect(OUR_ORDER, COR[age == a, ours]); rr <- intersect(REF_ORDER, COR[age == a, ref])
  ylv <- rev(lab_of(ro))
  dc <- COR[age == a][, `:=`(y = factor(lab_of(ours), ylv), x = factor(ref, rr))]
  dp <- PCT[age == a][, `:=`(y = factor(lab_of(ours), ylv), x = factor(ref, rr))]
  ds <- SC[age == a][, `:=`(y = factor(lab_of(ours), ylv), x = "Median\nscore")]
  dm <- OV[age == a][, `:=`(y = factor(lab_of(ours), ylv), x = factor(ref, rr))]
  pm <- ggplot(dm, aes(x, y, fill = shared)) + geom_tile(colour = "white", linewidth = 0.2 * S) +
    geom_tile(data = dm[expected == TRUE], fill = NA, colour = "black", linewidth = 0.35 * S) +
    geom_text(data = dm[shared > 0], aes(label = shared), size = TXT(4.5), family = FONT, colour = ifelse(dm[shared > 0]$shared > 25, "white", "black")) +
    scale_fill_gradient(low = "white", high = "#7A2E1F", limits = c(0, 50), name = "Shared marker genes (of top 50)") +
    labs(x = "Reference cell type", y = NULL, title = sprintf("%s: shared markers", a), subtitle = "top 50 per type, each dataset") +
    th + theme(axis.text.y = element_blank())
  p1 <- ggplot(dc, aes(x, y, fill = r)) + geom_tile(colour = "white", linewidth = 0.2 * S) +
    geom_tile(data = dc[expected == TRUE], fill = NA, colour = "black", linewidth = 0.35 * S) +
    geom_text(aes(label = sub("^(-?)0\\.", "\\1.", sprintf("%.2f", r))), size = TXT(4.5), family = FONT,
              colour = ifelse(abs(dc$r) > 0.6, "white", "black")) +
    scale_fill_gradient2(low = "#2C6BB0", mid = "white", high = "#C0392B", limits = c(-1, 1), name = "Pearson r") +
    labs(x = "Reference cell type", y = sprintf("This study, %s", a), title = sprintf("%s: correlation", a),
         subtitle = sprintf("vs %s", REF_NAME[[a]])) + th
  p2 <- ggplot(dp, aes(x, y, fill = pct)) + geom_tile(colour = "white", linewidth = 0.2 * S) +
    geom_tile(data = dp[expected == TRUE], fill = NA, colour = "black", linewidth = 0.35 * S) +
    geom_text(data = dp[pct >= 1], aes(label = sprintf("%.0f", pct)), size = TXT(4.5), family = FONT,
              colour = ifelse(dp[pct >= 1]$pct > 55, "white", "black")) +
    scale_fill_gradient(low = "white", high = "#1F3B73", limits = c(0, 100), name = "% of cells") +
    labs(x = "Assigned reference type", y = NULL, title = sprintf("%s: label transfer", a), subtitle = sprintf("onto %s", REF_NAME[[a]])) +
    th + theme(axis.text.y = element_blank())
  p3 <- ggplot(ds, aes(x, y, fill = median_score)) + geom_tile(colour = "white", linewidth = 0.2 * S) +
    geom_text(aes(label = sprintf("%.2f", median_score)), size = TXT(4.5), family = FONT, colour = ifelse(ds$median_score > 0.75, "white", "black")) +
    scale_fill_gradient(low = "white", high = "#4a4a4a", limits = c(0, 1), guide = "none") + labs(x = NULL, y = NULL) +
    th + theme(axis.text.y = element_blank())
  rows[[a]] <- p1 + pm + p2 + p3 + plot_layout(widths = unit(c(length(rr), length(rr), length(rr), 1.3) * TILE * S, "mm"),   # same tile size
                                          heights = unit(length(ro) * TILE * S, "mm"))
}
H <- 14 + sum(sapply(AGES, function(a) 29 + TILE * uniqueN(COR[age == a, ours])))
fig <- wrap_plots(rows, ncol = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_pdf_scaled(fig, file.path(OUT_DIR_RC, "FigS_reference_expression.pdf"), W = 180, H = H, S = S)
cat("\nWrote", file.path(OUT_DIR_RC, "FigS_reference_expression.pdf"), sprintf("(%.0f mm high)\n", H))
