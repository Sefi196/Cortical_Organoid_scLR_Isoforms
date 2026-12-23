#!/usr/bin/env Rscript
# =============================================================================
# Marker-gene dot plot (Fig. S3 in build_figS2_S3.R) split by time point: three stacked blocks (1, 3, 6 months) on grey backgrounds,
# rows = cell types annotated at that time point, columns = the 56 curated marker genes in Table S2 order. Plain dot plot by request
# (2026-11-27): no marker-group headers, no lineage colour strip. Side-by-side blocks rejected: 3 x 56 gene columns do not fit legibly.
# Data: merged no-MT object (output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs), RNA assay log-normalised data,
# 9,613 cells; groups = celltype x time_point (30 groups, smallest = Unknown at 1 month, 14 cells; every group shown).
# Values as in Fig. S3 (Seurat DotPlot style): mean of expm1(data) per group, log1p, z-scored per gene WITHIN EACH TIME POINT
# (colours compare cell types inside a block, not across blocks), clipped at
# +-2.5; a gene with identical (e.g. all-zero) averages in every cell type of a time point gets z = 0; % of cells with > 0 counts.
# Self-check: the cell-number-weighted mean of the per-age averages reproduces the pooled per-cell-type averages in figS2_S3_cache.rds.
# Output (PDF only): analysis/figures/figS2_S3/FigS3_marker_dotplot_by_age.pdf (180 mm wide); figS3_by_age_cache.rds (~4 min to rebuild)
# Run from the project root:  Rscript analysis/figures/figS2_S3/build_figS3_dotplot_by_age.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); OUT_DIR_S3AGE <- file.path(ROOT, "analysis/figures/figS2_S3")
save_pdf_scaled <- function(p, out, W, H, S) {                                  # draw S x larger, Ghostscript back to W x H (cairo small-text
  big <- tempfile(fileext = ".pdf")                                                 # spacing fix), never auto-rotate (vertical text)
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA", "-dPDFFitPage",
                        "-dAutoRotatePages=/None", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out)); invisible(out)
}
CACHE_AGE <- file.path(OUT_DIR_S3AGE, "figS3_by_age_cache.rds")
MK <- fread(file.path(ROOT, "output/sups/Supplementary_marker_genes_celltype_dotplot.csv"))
S <- 4; FONT <- "Arial"; BASE <- 6.5 * S; LW <- 0.25 * S

celltype_levels <- c("aRG", "aRG (cycling)", "Subcortical progenitors", "oRG", "IPs", "Progenitors neurons", "CFuPNs", "DL PNs",
  "Preplate/Subplate Neurons", "Newborn CFuPNs", "Newborn DL PNs", "CPNs", "Newborn CPNs", "IN progenitors", "Immature IN", "oRG/Astroglia",
  "Astroglia", "Oligo progenitors", "Cajal-Retzius", "CH", "pre-delaminating Neural Crest", "Unknown")      # = Fig 1 palette order
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Neuronal progenitors")
lab_of <- function(x) ifelse(x %in% names(ct_lab), ct_lab[x], x)
age_lab <- c(one_month = "1 month", three_month = "3 months", six_month = "6 months")

# ---- cache: per cell type x time point averages from the 9,613-cell object ----
if (!file.exists(CACHE_AGE)) {
  suppressPackageStartupMessages({ library(Seurat); library(qs) })
  obj <- qread(file.path(ROOT, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"))
  md <- as.data.table(obj@meta.data, keep.rownames = "cell")
  stopifnot(all(c("celltype", "lineage", "time_point") %in% names(md)), all(md$time_point %in% names(age_lab)))
  DefaultAssay(obj) <- "RNA"; obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
  dat <- LayerData(obj, assay = "RNA", layer = "data")
  if (max(dat) == 0 || identical(dat, LayerData(obj, assay = "RNA", layer = "counts"))) {
    obj <- NormalizeData(obj, verbose = FALSE); dat <- LayerData(obj, assay = "RNA", layer = "data") }
  genes <- intersect(MK$gene, rownames(dat)); stopifnot(length(genes) == nrow(MK))
  X <- dat[genes, md$cell, drop = FALSE]
  idx <- split(seq_len(nrow(md)), paste(md$celltype, md$time_point, sep = "|"))
  avg <- sapply(idx, function(i) Matrix::rowMeans(expm1(X[, i, drop = FALSE])))
  pct <- sapply(idx, function(i) 100 * Matrix::rowMeans(X[, i, drop = FALSE] > 0))
  saveRDS(list(avg = avg, pct = pct, n = lengths(idx), lin = unique(md[, .(celltype = as.character(celltype), lineage = as.character(lineage))])),
          CACHE_AGE)
  rm(obj, dat, X); invisible(gc())
}
A <- readRDS(CACHE_AGE)
kt <- data.table(grp = colnames(A$avg))[, `:=`(celltype = sub("\\|.*$", "", grp), time_point = sub("^.*\\|", "", grp))]
kt[, n := A$n[grp]]
stopifnot(!anyDuplicated(A$lin$celltype), all(kt$celltype %in% celltype_levels))
cat(sprintf("groups %d | cells %d | smallest group %s (%d cells)\n", nrow(kt), sum(kt$n), kt[which.min(n), grp], min(kt$n)))

# self-check against the pooled Fig. S3 cache: weighted mean of per-age averages == pooled per-cell-type average
pooled_cache <- file.path(OUT_DIR_S3AGE, "figS2_S3_cache.rds")
if (file.exists(pooled_cache)) {
  P <- readRDS(pooled_cache)$avg
  rec <- sapply(colnames(P), function(ct) { k <- kt[celltype == ct]; A$avg[rownames(P), k$grp, drop = FALSE] %*% k$n / sum(k$n) })
  stopifnot(max(abs(rec - P)) < 1e-8); cat("self-check vs pooled Fig. S3 averages: OK\n")
}

# ---- values: z per gene within each time point ----
sc <- do.call(cbind, lapply(split(kt$grp, kt$time_point), function(g) {
  m <- log1p(A$avg[, g, drop = FALSE]); z <- (m - rowMeans(m)) / apply(m, 1, sd)
  flat <- apply(m, 1, sd) == 0
  if (any(flat)) cat(sprintf("%s: %d gene(s) flat across its cell types (z set to 0): %s\n", sub("\\|.*", "", sub("^[^|]*\\|", "", g[1])),
                             sum(flat), paste(rownames(m)[flat], collapse = ", ")))
  z[flat, ] <- 0; z }))
stopifnot(!anyNA(sc), setequal(colnames(sc), kt$grp))
sc[sc > 2.5] <- 2.5; sc[sc < -2.5] <- -2.5
dd <- merge(melt(as.data.table(sc, keep.rownames = "gene"), id.vars = "gene", variable.name = "grp", value.name = "z"),
            melt(as.data.table(A$pct, keep.rownames = "gene"), id.vars = "gene", variable.name = "grp", value.name = "pct"), by = c("gene", "grp"))
dd[, grp := as.character(grp)]
dd <- merge(dd, kt, by = "grp")
dd <- merge(dd, MK[, .(gene, plot_order)], by = "gene")
dd[, `:=`(gene = factor(gene, levels = MK[order(plot_order), gene]), celltype = factor(celltype, levels = rev(celltype_levels)),
          age = factor(age_lab[time_point], levels = age_lab))]
print(dcast(unique(dd[, .(celltype, age)]), celltype ~ age, fun.aggregate = length)[order(-as.integer(celltype))])

# ---- plot: rows = cell types, columns = genes (Table S2 order), one grey block per time point ----
p <- ggplot(dd, aes(gene, celltype)) +
  geom_point(aes(size = pct, fill = z), shape = 21, colour = "grey45", stroke = 0.06 * S) +
  facet_grid(age ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5), breaks = c(-2, -1, 0, 1, 2),
                       name = "Scaled average\nexpression") +
  scale_size_area(max_size = 2.4 * S, limits = c(0, 100), breaks = c(25, 50, 75, 100), name = "% cells\nexpressing") +
  guides(fill = guide_colourbar(barwidth = unit(14 * S, "mm"), barheight = unit(1.6 * S, "mm"), order = 1)) +
  scale_y_discrete(labels = function(x) lab_of(x), expand = expansion(add = 0.6)) + scale_x_discrete(expand = expansion(add = 0.7)) +
  labs(x = NULL, y = NULL) + theme_minimal(base_family = FONT, base_size = BASE) +
  theme(panel.background = element_rect(fill = "#F2F2F2", colour = NA),
        panel.grid.major = element_line(colour = "white", linewidth = 0.15 * S), panel.grid.minor = element_blank(),
        panel.spacing.y = unit(2 * S, "mm"),
        strip.placement = "outside", strip.background = element_rect(fill = "#D9D9D9", colour = NA),
        strip.text.y.left = element_text(angle = 90, face = "bold", size = BASE, margin = margin(0, 1 * S, 0, 1 * S, "mm")),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = BASE - 1 * S, colour = "black"),
        axis.text.y = element_text(size = BASE - 0.8 * S, colour = "black"),
        legend.position = "bottom", legend.box = "horizontal",
        legend.text = element_text(size = BASE - 0.8 * S), legend.title = element_text(size = BASE - 0.5 * S),
        plot.margin = margin(1.5 * S, 1.5 * S, 1.5 * S, 1.5 * S, "mm"))
out <- file.path(OUT_DIR_S3AGE, "FigS3_marker_dotplot_by_age.pdf"); save_pdf_scaled(p, out, W = 180, H = 150, S = S)
cat("Wrote", out, "\n")
