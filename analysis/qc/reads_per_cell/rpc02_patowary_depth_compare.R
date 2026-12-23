#!/usr/bin/env Rscript
# =============================================================================
# Per-cell depth: this study vs Patowary et al. 2024 (Science 384:eadh7688) scIso-Seq of PCW 15-17 human neocortex (2026-12-10).
# The draft claims our per-cell UMI depth is "~15 times higher than ... Patowary et al., 2024". Their per-cell matrix is public on the
# authors' GitHub (gandallab/Dev_Brain_IsoSeq, data/Fig_S9H/Isoform_counts_4281_knownCells.tsv.gz = the 4,281 annotated cells used in
# their Fig 5; TALON isoform counts per cell barcode; downloaded to data/external/patowary2024/sc/). Their QC (analysis/Figure5_
# SeuratClustering.qmd) kept cells with 85-1,999 isoforms and < 7% MT. We sum counts per cell (= molecules per cell, all isoforms)
# and count detected isoforms / genes per cell, and compare with ours (analysis/figures/figS1/s1_per_cell_metrics.csv; 9,613 cells).
# Like-for-like is isoform-level vs isoform-level (both are counts assigned to transcript models); our gene-level UMIs are also shown.
# Output: output/qc/reads_per_cell/rpc02_patowary_depth_compare.csv. Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table) })
ROOT <- getwd(); OUT <- file.path(ROOT, "output/qc/reads_per_cell")
f <- file.path(ROOT, "data/external/patowary2024/sc/Isoform_counts_4281_knownCells.tsv.gz")
pt <- fread(f)
cc <- setdiff(names(pt), c("gene_ID", "transcript_ID", "annot_gene_id", "annot_transcript_id", "annot_gene_name", "annot_transcript_name",
                           "n_exons", "length", "gene_novelty", "transcript_novelty", "ISM_subtype"))
cat(sprintf("Patowary matrix: %d isoforms x %d cells\n", nrow(pt), length(cc)))
m <- as.matrix(pt[, ..cc]); g <- pt$annot_gene_name
pat <- data.table(cell = cc, counts = colSums(m), isoforms = colSums(m > 0),
                  genes = vapply(seq_along(cc), function(j) uniqueN(g[m[, j] > 0]), 1L))
ours <- fread(file.path(ROOT, "analysis/figures/figS1/s1_per_cell_metrics.csv"))

S <- rbind(
  data.table(study = "Patowary 2024 (fetal cortex, scIso-Seq)", cells = nrow(pat), metric = c("counts per cell (isoform level)", "isoforms per cell", "genes per cell"),
             median = c(median(pat$counts), median(pat$isoforms), median(pat$genes)), mean = c(mean(pat$counts), mean(pat$isoforms), mean(pat$genes))),
  data.table(study = "This study (organoids, ONT)", cells = nrow(ours),
             metric = c("counts per cell (isoform level)", "isoforms per cell", "genes per cell", "UMIs per cell (gene level)"),
             median = c(median(ours$iso_umi), median(ours$isoforms), median(ours$genes), median(ours$rna_umi)),
             mean = c(mean(ours$iso_umi), mean(ours$isoforms), mean(ours$genes), mean(ours$rna_umi))))
S[, fold_vs_patowary := median / S[study %like% "Patowary"][match(S$metric, metric), median]]
S[metric == "UMIs per cell (gene level)", fold_vs_patowary := median / pat[, median(counts)]]
fwrite(S, file.path(OUT, "rpc02_patowary_depth_compare.csv"))
print(S[, .(study, cells, metric, median = round(median), mean = round(mean), fold_vs_patowary = round(fold_vs_patowary, 1))])
cat(sprintf("Patowary counts per cell: IQR %s-%s; max %s\n", round(quantile(pat$counts, 0.25)), round(quantile(pat$counts, 0.75)), max(pat$counts)))
