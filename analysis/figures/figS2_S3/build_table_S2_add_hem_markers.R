#!/usr/bin/env Rscript
# =============================================================================
# Table S2 v2 (2026-12-15): the 56 curated marker genes of Table S2 (build_figS2_S3.R -> Table_S2_marker_genes.csv) plus the cortical
# hem markers RSPO2 and LMX1A, now cited in the Results ("cortical hem (RSPO2+, LMX1A+)") and shown at the right end of Fig. S2A.
# They form marker group 17, "Cortical hem". highest_in / second_highest_in = the cell types with the highest mean z of the group's genes,
# z per gene across the 22 pooled cell types of log1p(mean normalised expression) - the rule build_figS2_S3.R uses for groups 1-16.
# Expression from the RNA counts cached by the reference comparison (rc04_ours_rna_counts.qs; same 9,613 cells), Seurat LogNormalize
# (counts / library size x 1e4; reproduces the Seurat-object cache exactly, see FIGS2A in build_figS3_by_timepoint.R).
# Output: analysis/figures/figS2_S3/Table_S2_marker_genes_v2.csv (58 rows). Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(qs) })
ROOT <- getwd(); D <- file.path(ROOT, "analysis/figures/figS2_S3")
T2 <- fread(file.path(D, "Table_S2_marker_genes.csv")); stopifnot(nrow(T2) == 56, !any(c("RSPO2", "LMX1A") %in% T2$gene))
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")
lab_of <- function(x) unname(ifelse(x %in% names(ct_lab), ct_lab[x], x))
O <- qread(file.path(ROOT, "analysis/figures/figS_ref_composition/rc04_ours_rna_counts.qs")); md <- O$meta; lib <- colSums(O$counts)
EXTRA <- c("RSPO2", "LMX1A")
X <- O$counts[EXTRA, md$cell, drop = FALSE]; X <- t(t(X) / lib[md$cell] * 1e4)
avg <- sapply(split(seq_len(nrow(md)), md$celltype), function(i) Matrix::rowMeans(X[, i, drop = FALSE]))
m <- log1p(avg); z <- (m - rowMeans(m)) / apply(m, 1, sd)
gz <- sort(colMeans(z), decreasing = TRUE)
cat("group 17 (RSPO2, LMX1A) mean z, top 4:\n"); print(round(head(gz, 4), 2))
add <- data.table(plot_order = 57:58, gene = EXTRA, marker_group = 17L, group_label = "Cortical hem",
                  highest_in = lab_of(names(gz)[1]), second_highest_in = lab_of(names(gz)[2]))
out <- file.path(D, "Table_S2_marker_genes_v2.csv"); fwrite(rbind(T2, add), out)
cat("Wrote", out, "\n"); print(add)
