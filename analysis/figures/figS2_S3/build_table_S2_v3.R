#!/usr/bin/env Rscript
# =============================================================================
# Table S2 v3 (2026-12-19). Table S2 checked against the per-age FeaturePlot slides the markers were
# taken from: missing markers added, two groupings fixed, neural crest added. Changes from v2 (Table_S2_marker_genes_v2.csv, 58 genes):
#   added  TP73, LHX5 -> group 4 (Cajal-Retzius / cortical hem): 65% of Cajal-Retzius cells each, nearly absent elsewhere
#          OTX2       -> group 17 (Cortical hem): 89% of 1-month cortical hem cells
#          ARX        -> group 16 (Interneurons): 89% of immature INs
#          MSX1       -> NEW group 18 (Neural crest): 94% of neural crest cells (4x the level in cortical hem)
#   moved  FAM107A    group 12 (Astroglia) -> group 8 (oRG / astroglia): highest in oRG/astroglia and oRG (deck: oRG marker)
#          PLXND1     group 14 (IPs / newborn neurons) -> group 10 (CPNs): highest in 3-month CFuPNs/CPNs, not IPs (deck: CPN marker)
#   (numbers: analysis/figures/figS2_S3/check_deck_markers_2026-12-19.R)
# highest_in / second_highest_in = the cell types with the highest mean z of the GROUP's genes, z per gene across the 22 pooled cell
# types of log1p(mean normalised expression) - the rule of build_figS2_S3.R / build_table_S2_add_hem_markers.R, recomputed for every
# group (self-check: groups whose genes did not change reproduce their v2 values).
# New column `shown_in`: Fig. 1E (nine broad cell types) shows the markers of the broad types plus the curated Cajal-Retzius/hem and
# subcortical markers it already had; the markers added only for cell types outside the broad groups (RSPO2, LMX1A, OTX2, TP73, LHX5)
# are shown in Fig. S2A only; MSX1 in neither (neural crest cells are not drawn in Fig. 1E or Fig. S2A).
# Output: analysis/figures/figS2_S3/Table_S2_marker_genes_v3.csv. Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(qs) })
ROOT <- getwd(); D <- file.path(ROOT, "analysis/figures/figS2_S3")
V2 <- fread(file.path(D, "Table_S2_marker_genes_v2.csv")); stopifnot(nrow(V2) == 58)
ADD  <- data.table(gene = c("TP73", "LHX5", "OTX2", "ARX", "MSX1"), marker_group = c(4L, 4L, 17L, 16L, 18L))
MOVE <- c(FAM107A = 8L, PLXND1 = 10L)
stopifnot(!any(ADD$gene %in% V2$gene), all(names(MOVE) %in% V2$gene))
LABELS <- unique(V2[, .(marker_group, group_label)]); LABELS <- rbind(LABELS, data.table(marker_group = 18L, group_label = "Neural crest"))
S2A_ONLY <- c("RSPO2", "LMX1A", "OTX2", "TP73", "LHX5"); NOT_SHOWN <- "MSX1"

# ---- membership + order: each group keeps its v2 genes in v2 order, then genes moved in, then new genes ----
v3 <- copy(V2[, .(gene, marker_group, v2_order = plot_order)])
v3[gene %in% names(MOVE), `:=`(marker_group = MOVE[gene], v2_order = 1000 + v2_order)]
v3 <- rbind(v3, ADD[, .(gene, marker_group, v2_order = 2000 + seq_len(.N))])
setorder(v3, marker_group, v2_order); v3[, plot_order := seq_len(.N)]
v3 <- merge(v3, LABELS, by = "marker_group")[order(plot_order)]

# ---- group highest / second highest cell type ----
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")
lab_of <- function(x) unname(ifelse(x %in% names(ct_lab), ct_lab[x], x))
O <- qread(file.path(ROOT, "analysis/figures/figS_ref_composition/rc04_ours_rna_counts.qs")); md <- O$meta; lib <- colSums(O$counts)
stopifnot(all(v3$gene %in% rownames(O$counts)), length(unique(md$celltype)) == 22)
X <- O$counts[v3$gene, md$cell, drop = FALSE]; X <- t(t(X) / lib[md$cell] * 1e4)
avg <- sapply(split(seq_len(nrow(md)), md$celltype), function(i) Matrix::rowMeans(X[, i, drop = FALSE]))
m <- log1p(avg); z <- (m - rowMeans(m)) / apply(m, 1, sd); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5   # clipped, as build_figS2_S3.R
hi <- v3[, { gz <- sort(colMeans(z[gene, , drop = FALSE]), decreasing = TRUE)
             .(highest_in = lab_of(names(gz)[1]), second_highest_in = lab_of(names(gz)[2])) }, by = marker_group]
v3 <- merge(v3, hi, by = "marker_group")[order(plot_order)]
same <- setdiff(unique(V2$marker_group), unique(c(v3[gene %in% c(ADD$gene, names(MOVE)), marker_group], V2[gene %in% names(MOVE), marker_group])))
chk <- merge(unique(V2[marker_group %in% same, .(marker_group, highest_in, second_highest_in)]),
             unique(v3[marker_group %in% same, .(marker_group, h3 = highest_in, s3 = second_highest_in)]), by = "marker_group")
print(chk); stopifnot(nrow(chk) == length(same), all(chk$highest_in == chk$h3), all(chk$second_highest_in == chk$s3))
cat("self-check passed: unchanged groups", paste(same, collapse = ","), "reproduce their v2 highest/second highest\n")

v3[, shown_in := fifelse(gene %in% NOT_SHOWN, "not shown (neural crest cells are not drawn)",
                  fifelse(gene %in% S2A_ONLY, "Fig. S2A", "Fig. 1E; Fig. S2A"))]
out <- v3[, .(plot_order, gene, marker_group, group_label, highest_in, second_highest_in, shown_in)]
fwrite(out, file.path(D, "Table_S2_marker_genes_v3.csv"))
cat(sprintf("Wrote Table_S2_marker_genes_v3.csv: %d genes, %d groups; Fig. 1E %d genes, Fig. S2A %d genes\n", nrow(out),
            uniqueN(out$marker_group), sum(grepl("1E", out$shown_in)), sum(grepl("S2A", out$shown_in))))
print(out[marker_group %in% c(4, 8, 10, 12, 14, 16, 17, 18)])
