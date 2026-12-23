#!/usr/bin/env Rscript
# =============================================================================
# rw19b - rw19 cache rebuilt for the REVISED broad groups (reviewer response, 2026-12-10; code/broad_celltype_groups.R).
# Same content and columns as rw19_cache_dtu_and_pseudobulk.R (old 7 lineages, 21 contrasts), which is left untouched so the
# exploratory rw* scripts that read it stay reproducible:
#   1 DTUrtle FDR tables (gene q, transcript q; stageR) of all 36 broad-group comparisons (output/DTU/DTUrtle_broad_v2_no_mt),
#     rows of risk genes only
#   2 organoid x broad-group pseudobulk isoform counts = the DESeq2 pseudobulks of output/DE_broad_v2_no_mt (>= 50 cells; same as
#     Fig 2 / Fig S7), all isoforms of risk genes. organoid ids written as "org-1A" like the old cache.
# Risk genes = genes of every risk isoform in the All tabs of the 5 disorders (as rw19).
# Outputs: output/risk_where_expressed/rw19_dtu_fdr_risk_genes_broad_v2.rds, rw19_pb_risk_genes_broad_v2.rds
# Run from the project root (~15 min, loads each DTUrtle object once):
#   Rscript analysis/iso_enrichment/risk_where_expressed/rw19b_cache_dtu_and_pseudobulk_broad_v2.R
# =============================================================================
suppressPackageStartupMessages({
  library(qs); library(data.table)
  library("sparseDRIMSeq"); library("DRIMSeq")
})
ROOT <- getwd(); OUT <- file.path(ROOT, "output/risk_where_expressed")
DTU_DIR <- file.path(ROOT, "output/DTU/DTUrtle_broad_v2_no_mt"); DE_DIR <- file.path(ROOT, "output/DE_broad_v2_no_mt")
source(file.path(ROOT, "code/broad_celltype_groups.R"))
RISK_XLSX <- file.path(ROOT, "data/iso_risk/isoform_level_corroborated_hits_10-4-26.xlsx")
genes <- unique(unlist(lapply(c("SCZ", "BD", "MDD", "ASD", "ADHD"), function(d)
  as.data.table(readxl::read_excel(RISK_XLSX, sheet = paste0(d, "_All")))$Gene_Symbol)))
cat("risk genes:", length(genes), "\n")

# ---- 1 DTUrtle ----
cts <- apply(t(combn(BROAD_ORDER, 2)), 1, paste, collapse = "_vs_")
stopifnot(all(file.exists(file.path(DTU_DIR, cts, paste0("dturtle_", cts, ".qs")))))
DTU_CACHE <- file.path(OUT, "rw19_dtu_fdr_risk_genes_broad_v2.rds")
if (!file.exists(DTU_CACHE)) {
  dtu <- rbindlist(lapply(cts, function(cn) {
    t0 <- Sys.time(); x <- qread(file.path(DTU_DIR, cn, paste0("dturtle_", cn, ".qs")))
    f <- as.data.table(x$FDR_table)[geneID %in% genes, .(gene = geneID, feature = txID, gene_q = gene, tx_q = transcript)]
    ab <- strsplit(cn, "_vs_")[[1]]
    rm(x); invisible(gc())
    cat(sprintf("%s: %d rows (%.0f s)\n", cn, nrow(f), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    f[, `:=`(contrast = cn, A = ab[1], B = ab[2])]
  }))
  saveRDS(dtu, DTU_CACHE)
}

# ---- 2 pseudobulks (DESeq2 input: organoid x group with >= 50 cells) ----
PB <- readRDS(file.path(DE_DIR, "pseudobulk_cache.rds"))
meta <- PB$meta[n_cells >= 50]
used <- unique(unlist(lapply(cts, function(cn) fread(file.path(DE_DIR, cn, "iso_sample_metadata.csv"))$sample_id)))
stopifnot(setequal(used, meta$pb))                              # = every pseudobulk that entered DESeq2
rows <- which(sub("^[^-]+-", "", rownames(PB$iso)) %in% genes)  # gene = everything after the first "-"
m <- PB$iso[rows, meta$pb, drop = FALSE]
pb <- data.table(feature = rep(rownames(m), times = ncol(m)), sample = rep(colnames(m), each = nrow(m)), count = as.vector(m))
pb[, `:=`(organoid = sub("_", "-", sub("\\|.*", "", sample)), group = sub(".*\\|", "", sample))]
pb <- pb[, .(feature, gene = sub("^[^-]+-", "", feature), organoid, group, count)]
stopifnot(all(pb$group %in% BROAD_ORDER))
saveRDS(pb, file.path(OUT, "rw19_pb_risk_genes_broad_v2.rds"))
cat("pseudobulk rows:", nrow(pb), "| features:", uniqueN(pb$feature), "| groups:", paste(BROAD_ORDER[BROAD_ORDER %in% pb$group], collapse = ", "), "\n")
print(pb[, .(organoids = uniqueN(organoid)), by = group])
