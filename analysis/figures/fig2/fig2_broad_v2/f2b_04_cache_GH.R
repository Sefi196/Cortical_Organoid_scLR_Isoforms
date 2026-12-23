#!/usr/bin/env Rscript
# =============================================================================
# Fig 2G/H inputs with the REVISED broad groups; showcase contrast = IP vs deep-layer PNs (replaces the old neural
# progenitors vs deep layer, which no longer exists). Same definitions as the old fig2_v2 cache scripts:
#   f2b_gene_vs_isoform_IP_vs_DL_PN.csv  (as f2v2_04_layers.R) every tested isoform whose gene was tested; DESeq2 log2FC > 0 = higher in IP
#   f2b_ergic3_pb_broad.csv              (as f2v2_01_cache_ergic3.R) ERGIC3 gene + isoform counts, library sizes, cells per organoid x group
#                                        (from the f2b_01 pseudobulk cache, so no Seurat load)
#   f2b_dtu_volcano_IP_vs_DL_PN.csv      (as f2v2_02_cache_dtu_volcano.R) DTUrtle gene/tx q + fitted proportions; dIF = IP - DL PN.
#                                        Written only once the DTUrtle job has produced IP_vs_DL_PN.
# Run from the project root (~1 min):  Rscript analysis/figures/fig2/fig2_broad_v2/f2b_04_cache_GH.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
ROOT <- getwd(); OUT_DIR_F2B <- file.path(ROOT, "analysis/figures/fig2/fig2_broad_v2")
CT <- "IP_vs_DL_PN"; DE_DIR_F2B <- file.path(ROOT, "output/DE_broad_v2_no_mt"); DTU_DIR_F2B <- file.path(ROOT, "output/DTU/DTUrtle_broad_v2_no_mt")
gene_of <- function(feature) sub("^[^-]+-", "", feature)

# ---- G: gene vs isoform fold change ----
g   <- fread(file.path(DE_DIR_F2B, CT, "RNA_full_results.csv"))[!is.na(padj) & !grepl("^MT-", feature),
                                                               .(gene = feature, g_l2fc = log2FoldChange, g_padj = padj)]
iso <- fread(file.path(DE_DIR_F2B, CT, "iso_full_results.csv"))[!is.na(padj), .(feature, i_l2fc = log2FoldChange, i_padj = padj, i_base = baseMean)]
iso[, gene := gene_of(feature)]
x <- merge(iso, g, by = "gene")
x[, cls := fcase(i_padj < 0.05 & g_padj < 0.05, "Gene and isoform change", i_padj < 0.05, "Isoform changes, gene does not",
                 default = "No isoform change")]
fwrite(x, file.path(OUT_DIR_F2B, paste0("f2b_gene_vs_isoform_", CT, ".csv")))
print(x[, .(isoforms = .N, genes = uniqueN(gene)), by = cls])
print(x[gene == "ERGIC3" & feature %in% c("ENST00000348547.7-ERGIC3", "ENST00000357394.8-ERGIC3")])

# ---- H: ERGIC3 pseudobulks per organoid x broad group ----
pb <- readRDS(file.path(DE_DIR_F2B, "pseudobulk_cache.rds"))
stopifnot(identical(colnames(pb$rna), pb$meta$pb), identical(colnames(pb$iso), pb$meta$pb), "ERGIC3" %in% rownames(pb$rna))
erg_iso <- grep("-ERGIC3$", rownames(pb$iso), value = TRUE)
tp <- c("1" = "one_month", "3" = "three_month", "6" = "six_month")
out <- data.table(pb$meta[, .(sample, time_point = tp[substr(sample, 5, 5)], group, n_cells)],
                  rna_lib = colSums(pb$rna), iso_lib = colSums(pb$iso), gene_ERGIC3 = pb$rna["ERGIC3", ],
                  as.data.table(t(pb$iso[erg_iso, , drop = FALSE])))
stopifnot(!anyNA(out$time_point))
fwrite(out, file.path(OUT_DIR_F2B, "f2b_ergic3_pb_broad.csv"))
print(out[group %in% c("IP", "DL_PN"), .(sample, group, n_cells, gene_ERGIC3, skip = round(`ENST00000348547.7-ERGIC3`),
                                          incl = round(`ENST00000357394.8-ERGIC3`))])

# ---- H: DTUrtle per-isoform table (only once DTUrtle has finished this contrast) ----
qs_file <- file.path(DTU_DIR_F2B, CT, paste0("dturtle_", CT, ".qs"))
if (file.exists(qs_file)) {
  suppressPackageStartupMessages({ library(qs); library("sparseDRIMSeq")
                                   library("DRIMSeq") })
  dt <- qread(qs_file)
  prop <- as.data.table(DRIMSeq::proportions(dt$drim)); samp <- as.data.table(dt$drim@samples)
  col_a <- as.character(samp[condition == "IP", sample_id][1]); col_b <- as.character(samp[condition == "DL_PN", sample_id][1])
  stopifnot(!is.na(col_a), !is.na(col_b))
  prop <- prop[, .(feature_id, prop_ip = get(col_a), prop_dl = get(col_b))]
  fdr <- as.data.table(dt$FDR_table)[, .(gene_id = geneID, tx_id = txID, gene_q = gene, tx_q = transcript)]
  v <- merge(fdr, prop, by.x = "tx_id", by.y = "feature_id", all.x = TRUE)
  v[, dIF := prop_ip - prop_dl]
  v[, sig := !is.na(gene_q) & !is.na(tx_q) & gene_q < 0.01 & tx_q < 0.01 & abs(dIF) > 0.2]
  fwrite(v, file.path(OUT_DIR_F2B, paste0("f2b_dtu_volcano_", CT, ".csv")))
  cat(sprintf("DTU: %d isoforms tested, %d sig in %d genes\n", nrow(v), sum(v$sig), uniqueN(v[sig == TRUE, gene_id])))
  print(v[gene_id == "ERGIC3"])
} else cat(sprintf("DTUrtle result for %s not there yet -> f2b_dtu_volcano_%s.csv not written\n", CT, CT))
