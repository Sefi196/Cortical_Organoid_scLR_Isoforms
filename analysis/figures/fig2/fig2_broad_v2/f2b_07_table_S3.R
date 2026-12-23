#!/usr/bin/env Rscript
# =============================================================================
# Table S3 with the REVISED broad groups (reviewer response; code/broad_celltype_groups.R): one row per pairwise comparison
# (36), DGE / DTE / DTU counts and their gene-level overlaps. Same columns and definitions as the old 21-row table
# (code/build_supplementary_dge_dte_dtu_table_no_mt.R -> manuscript package Table_S3_DGE_DTE_DTU_contrast_summary.csv), plus
# readable labels; rows in the Fig 2F order.
#   DGE  DESeq2 padj < 0.05 (MT genes excluded)       DTE  DESeq2 padj < 0.05 (MT isoforms excluded); also collapsed to parent genes
#   DTU  DTUrtle gene q < 0.01, min tx q < 0.01, >= 1 sig tx, max |dIF| > 0.20
# Inputs: output/DE_broad_v2_no_mt (f2b_02), output/DTU/DTUrtle_broad_v2_no_mt (code/dturtle_broad_v2.slurm).
# Output: Table_S3_DGE_DTE_DTU_contrast_summary_broad_v2.csv + _README.txt (this folder).
# Run from the project root (~30 s):  Rscript analysis/figures/fig2/fig2_broad_v2/f2b_07_table_S3.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
ROOT <- getwd(); OUT_DIR_F2B <- file.path(ROOT, "analysis/figures/fig2/fig2_broad_v2")
DE_DIR_F2B <- file.path(ROOT, "output/DE_broad_v2_no_mt"); DTU_DIR_F2B <- file.path(ROOT, "output/DTU/DTUrtle_broad_v2_no_mt")
source(file.path(ROOT, "code/broad_celltype_groups.R"))
gene_of <- function(feature) sub("^[^-]+-", "", feature)
DTU_RULE <- "DTUrtle gene_qvalue < 0.01; minimal_tx_qvalue < 0.01; number_significant_tx >= 1; max_abs_dIF > 0.20"

# cells per broad group = every cell of the group (as the old table); must agree with the DTUrtle run's own count
pbc <- fread(file.path(DE_DIR_F2B, "pseudobulk_cell_counts.csv"))[, .(n = sum(n_cells)), by = group]
dtc <- fread(file.path(DTU_DIR_F2B, "_cell_counts.csv")); setnames(dtc, c("group", "n"))
stopifnot(setequal(pbc$group, BROAD_ORDER), all(pbc[match(dtc$group, group), n] == dtc$n))
n_cells <- setNames(pbc$n, pbc$group)

contrasts <- as.data.table(t(combn(BROAD_ORDER, 2))); setnames(contrasts, c("A", "B")); contrasts[, contrast := paste0(A, "_vs_", B)]
rows <- lapply(seq_len(nrow(contrasts)), function(k) {
  A <- contrasts$A[k]; B <- contrasts$B[k]; ct <- contrasts$contrast[k]
  dge <- fread(file.path(DE_DIR_F2B, ct, "RNA_full_results.csv"))[!grepl("^MT-", feature, ignore.case = TRUE)]
  dte <- fread(file.path(DE_DIR_F2B, ct, "iso_full_results.csv"))[, gene := gene_of(feature)][!grepl("^MT-", gene, ignore.case = TRUE)]
  rm_ <- fread(file.path(DE_DIR_F2B, ct, "RNA_sample_metadata.csv")); im_ <- fread(file.path(DE_DIR_F2B, ct, "iso_sample_metadata.csv"))
  dtu_file <- file.path(DTU_DIR_F2B, ct, paste0("dtu_table_", ct, ".csv")); stopifnot(file.exists(dtu_file))
  dtu <- fread(dtu_file)[!grepl("^MT-", gene_ID, ignore.case = TRUE)]
  dif_col <- grep("^max\\(", names(dtu), value = TRUE); stopifnot(length(dif_col) == 1, dif_col == sprintf("max(%s-%s)", A, B))
  dtu_sig <- dtu[!is.na(gene_qvalue) & !is.na(minimal_tx_qvalue) & gene_qvalue < 0.01 & minimal_tx_qvalue < 0.01 &
                   number_significant_tx >= 1 & abs(get(dif_col)) > 0.20]
  g_dge <- unique(dge[!is.na(padj) & padj < 0.05, feature]); dte_sig <- dte[!is.na(padj) & padj < 0.05]
  g_dte <- unique(dte_sig$gene); g_dtu <- unique(dtu_sig$gene_ID)
  u <- data.table(gene = unique(c(g_dge, g_dte, g_dtu)))[, `:=`(G = gene %in% g_dge, E = gene %in% g_dte, U = gene %in% g_dtu)]
  data.table(
    contrast = ct, cell_type_A = A, cell_type_B = B, cell_type_A_label = BROAD_LAB[[A]], cell_type_B_label = BROAD_LAB[[B]],
    n_cells_A = n_cells[[A]], n_cells_B = n_cells[[B]],
    n_pseudobulk_samples_A_RNA = sum(rm_$lineage == A), n_pseudobulk_samples_B_RNA = sum(rm_$lineage == B),
    n_pseudobulk_samples_A_iso = sum(im_$lineage == A), n_pseudobulk_samples_B_iso = sum(im_$lineage == B),
    n_genes_tested_DGE = nrow(dge), n_isoforms_tested_DTE = nrow(dte), n_parent_genes_tested_DTE = uniqueN(dte$gene),
    n_genes_tested_DTU = nrow(dtu),
    n_sig_DGE_genes = length(g_dge), n_sig_DTE_isoforms = nrow(dte_sig), n_sig_DTE_parent_genes = length(g_dte),
    n_sig_DTU_genes = length(g_dtu), n_sig_DTU_isoforms = sum(dtu_sig$number_significant_tx, na.rm = TRUE),
    n_DGE_only_genes = u[G & !E & !U, .N], n_DTE_only_parent_genes = u[!G & E & !U, .N], n_DTU_only_genes = u[!G & !E & U, .N],
    n_DGE_DTE_only_genes = u[G & E & !U, .N], n_DGE_DTU_only_genes = u[G & !E & U, .N], n_DTE_DTU_only_genes = u[!G & E & U, .N],
    n_DGE_DTE_DTU_genes = u[G & E & U, .N],
    DGE_threshold = "DESeq2 padj < 0.05", DTE_threshold = "DESeq2 padj < 0.05", DTU_threshold = DTU_RULE,
    mitochondrial_filter = "MT genes/isoforms excluded", dtu_contrast_used = ct, dtu_contrast_reversed_relative_to_DGE = FALSE,
    dtu_dIF_column = dif_col)
})
tab <- rbindlist(rows)

# consistency with Fig 2F (f2b_layers_by_contrast.csv): same contrasts, same DGE counts, same DTU gene counts
lay <- fread(file.path(OUT_DIR_F2B, "f2b_layers_by_contrast.csv"))
chk <- merge(tab[, .(contrast, n_sig_DGE_genes, n_sig_DTU_genes)], lay[, .(contrast, dge, dtu_genes)], by = "contrast")
stopifnot(nrow(chk) == 36, all(chk$n_sig_DGE_genes == chk$dge), all(chk$n_sig_DTU_genes == chk$dtu_genes))
# 2026-12-16: the Fig 2F numbers themselves (DTE and DTU EACH counted against DGE; only genes with a DESeq2 adjusted p value)
f2f <- lay[, .(contrast, fig2F_genes_tested_DGE = genes_tested, fig2F_not_DGE_found_by_DTE = added_dte,
               fig2F_not_DGE_found_by_DTU = dtu_not_dge, fig2F_not_DGE_found_by_DTE_and_DTU = dtu_not_dge - added_dtu,
               fig2F_not_DGE_found_by_DTE_or_DTU = added_dte + added_dtu, fig2F_pct_more_genes_than_DGE = round(pct_added, 1))]
stopifnot(nrow(f2f) == 36, all(f2f$fig2F_not_DGE_found_by_DTE_and_DTU >= 0),
          all(f2f$fig2F_not_DGE_found_by_DTE + f2f$fig2F_not_DGE_found_by_DTU - f2f$fig2F_not_DGE_found_by_DTE_and_DTU ==
              f2f$fig2F_not_DGE_found_by_DTE_or_DTU))
tab <- merge(tab, f2f, by = "contrast", sort = FALSE)[match(contrasts$contrast, contrast)]
setcolorder(tab, c(setdiff(names(tab), c(names(f2f)[-1], grep("_threshold$|^mitochondrial|^dtu_", names(tab), value = TRUE))),
                   names(f2f)[-1]))

out_csv <- file.path(OUT_DIR_F2B, "Table_S3_DGE_DTE_DTU_contrast_summary_broad_v2.csv")
fwrite(tab, out_csv)
writeLines(c(
  "Table S3: DGE, DTE and DTU for each pairwise comparison of the 9 revised broad cell types (reviewer revision, 2026-12-10; Fig. 2F columns added 2026-12-16).",
  "Replaces the 21-row table of the 7 old lineages (manuscript package 2026-11-02, Table_S3_DGE_DTE_DTU_contrast_summary.csv).",
  "Groups: code/broad_celltype_groups.R. One row per comparison (36), in the order of Fig. 2F; A is the first group.",
  "n_cells = all cells of the group; pseudobulk samples = organoid x group pseudobulks with >= 50 cells (DESeq2 input).",
  "DGE and DTE: output/DE_broad_v2_no_mt (pseudobulk DESeq2, design ~ group, positive log2FC = higher in A).",
  "DTU: output/DTU/DTUrtle_broad_v2_no_mt (DTUrtle, same contrast orientation as DESeq2; dIF = A - B).",
  "DGE/DTE significance: DESeq2 adjusted p value < 0.05.",
  paste0("DTU significance: ", DTU_RULE, "."),
  "Overlap columns are gene-level: DTE isoforms are collapsed to parent gene before overlap with DGE and DTU.",
  "MT genes and isoforms are excluded.",
  "fig2F_* columns (added 2026-12-16) are the numbers in Fig. 2F. They count only genes with a DESeq2 adjusted p value at the gene",
  "  level (fig2F_genes_tested_DGE) that were NOT significant by DGE, and count DTE and DTU each against DGE:",
  "  fig2F_not_DGE_found_by_DTE = >= 1 significant isoform (DTE); fig2F_not_DGE_found_by_DTU = significant DTU;",
  "  fig2F_not_DGE_found_by_DTE_and_DTU = both; fig2F_not_DGE_found_by_DTE_or_DTU = either (Fig. 2F bold number, as",
  "  fig2F_pct_more_genes_than_DGE = 100 x either / n_sig_DGE_genes).",
  "The n_*_only / n_*_DTE_DTU overlap columns are an exact partition of all significant genes and include genes without a gene-level",
  "  adjusted p value, so e.g. n_DTE_only_parent_genes can exceed the Fig. 2F DTE count.",
  "Built by analysis/figures/fig2/fig2_broad_v2/f2b_07_table_S3.R."
), sub("\\.csv$", "_README.txt", out_csv))
cat("Wrote", basename(out_csv), "-", nrow(tab), "rows\n")
options(width = 200)
print(tab[, .(contrast, cells = paste(n_cells_A, n_cells_B, sep = "/"), pb = paste(n_pseudobulk_samples_A_RNA, n_pseudobulk_samples_B_RNA, sep = "/"),
              DGE = n_sig_DGE_genes, DTE_iso = n_sig_DTE_isoforms, DTE_genes = n_sig_DTE_parent_genes, DTU = n_sig_DTU_genes,
              DTU_only = n_DTU_only_genes)])
