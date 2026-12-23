#!/usr/bin/env Rscript
# =============================================================================
# Fig S5 panel D (simple version): where is each type of novel isoform expressed,
# and is any lineage over-represented?
#   peak lineage  for every detected isoform (>= 5 reads in total, in >= 5 cells), the lineage
#                 with the highest mean CPM (mean over that lineage's organoid pseudobulks)
#   observed      % of a class's isoforms peaking in each lineage
#   expected      same % for 1,000 random isoform sets matched on expression x detection
#                 deciles (pool: every other detected isoform)
#   test          empirical two-sided p, BH over all class x lineage tiles
# =============================================================================

suppressPackageStartupMessages(library(data.table))
set.seed(20261019)
ROOT_DIR <- "."
OUT_DIR_S5 <- file.path(ROOT_DIR, "analysis/figures/figS5")
EXONS47 <- file.path(ROOT_DIR, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis",
                     "exploration/regulator_targets/cache/47_events_psi.rds")
source(file.path(ROOT_DIR, "code/broad_celltype_groups.R"))
LINEAGES <- BROAD_ORDER   # 9 revised broad groups (2026-12-10); old 7-lineage result: s5_08_peak_lineage_old_groups.csv
N_SETS <- 1000

pb <- readRDS(file.path(OUT_DIR_S5, "s5_pseudobulks.rds"))
PB <- pb$PB_lin; info <- pb$info_lin; PBo <- pb$PB_org
det <- fread(file.path(ROOT_DIR, "analysis/figures/fig2/landscape_checks/f2_isoform_detection.csv"))
detected <- det[match(rownames(PB), feature), total_counts >= 5 & n_cells >= 5]

CPM <- sweep(PB, 2, colSums(PB), "/") * 1e6
LM <- sapply(LINEAGES, function(l) rowMeans(CPM[, info$lineage == l, drop = FALSE]))
keep <- which(detected & rowSums(LM) > 0)
peak <- factor(LINEAGES[max.col(LM[keep, ], ties.method = "first")], LINEAGES)
feat_tx <- sub("-.*", "", rownames(PB))[keep]
base_tx <- sub("\\..*", "", feat_tx)

# matching covariates (whole organoid)
dec <- function(x) cut(rank(x, ties.method = "first"), 10, labels = FALSE)
mean_cpm <- rowMeans(sweep(PBo, 2, colSums(PBo), "/"))[keep]
detect <- (pb$n_cells_detected / pb$n_cells_total)[keep]
bin <- paste(dec(mean_cpm), dec(detect))

cls <- fread(file.path(OUT_DIR_S5, "s5_novel_isoform_classes.csv"))
ex47 <- readRDS(EXONS47)
ctrl_tx <- unique(sub("\\..*", "", ex47$inc[eid %in% ex47$cand[exon_len >= 3 & exon_len <= 27, eid]][[2]]))
sets <- list(
  "All novel isoforms"        = which(grepl("^BambuTx", feat_tx)),
  "No novel exon"             = which(feat_tx %in% cls[class == "Splice-different only", tx]),
  "Novel first/last exon"     = which(feat_tx %in% cls[class == "Terminal novel exon only", tx]),
  "Novel internal exon"       = which(feat_tx %in% cls[class == "Internal novel exon", tx]),
  "Novel microexon"           = which(feat_tx %in% cls[novel_microexon == TRUE, tx]),
  "Annotated microexon (control)" = which(base_tx %in% ctrl_tx & grepl("^ENST", feat_tx))
)
print(sapply(sets, length))

pct_peak <- function(idx) 100 * as.vector(table(peak[idx])) / length(idx)
draw <- function(need, pool) {
  by_bin <- split(pool, bin[pool]); by_expr <- split(pool, sub(" .*", "", bin[pool]))
  unlist(lapply(names(need), function(k) { x <- by_bin[[k]]; if (length(x) < 5) x <- by_expr[[sub(" .*", "", k)]]
    x[sample.int(length(x), need[[k]], replace = TRUE)] }), use.names = FALSE)
}

rows <- list()
for (s in names(sets)) {
  idx <- sets[[s]]
  obs <- pct_peak(idx)
  pool <- setdiff(seq_along(keep), idx)
  need <- table(bin[idx])
  null <- replicate(N_SETS, pct_peak(draw(need, pool)))
  rows[[s]] <- data.table(class = s, n = length(idx), lineage = LINEAGES, n_peak = as.vector(table(peak[idx])),
                          observed_pct = obs, expected_pct = rowMeans(null),
                          expected_lo = apply(null, 1, quantile, 0.025), expected_hi = apply(null, 1, quantile, 0.975),
                          p = sapply(seq_along(LINEAGES), function(j) {
                            m <- mean(null[j, ]); (1 + sum(abs(null[j, ] - m) >= abs(obs[j] - m))) / (N_SETS + 1) }))
}
res <- rbindlist(rows)
res[, `:=`(ratio = observed_pct / expected_pct, fdr = p.adjust(p, "BH"))]
fwrite(res, file.path(OUT_DIR_S5, "s5_08_peak_lineage.csv"))
print(res[, .(class, n, lineage, obs = round(observed_pct, 1), exp = round(expected_pct, 1),
              ratio = round(ratio, 2), fdr = signif(fdr, 2))])
