#!/usr/bin/env Rscript
# =============================================================================
# Fig S7 with the REVISED broad groups: rerun the two rules that picked the old S7 switch examples, and check whether each old
# example still qualifies in its new comparison. Same rules as ../fig2_v2:
#   rule 1 (f2v2_08, old rows A-E)  gene flat (DESeq2 padj >= 0.05, |log2FC| < 0.5, baseMean >= 50); one isoform's share of the gene's
#                                   isoform reads rises >= 0.20 in A and another's >= 0.20 in B (mean over organoid pseudobulks with
#                                   >= 20 gene isoform reads); complete organoid separation for both isoforms. All 36 comparisons.
#   rule 2 (f2v2_17, old rows F-G)  DTUrtle gene q < 0.01, one transcript up and one down (tx q < 0.01, |dIF| >= 0.2), gene flat as
#                                   above; organoid shares; paired check in 6-month organoids that contribute both groups.
#                                   Progenitor groups vs interneurons (aRG / oRG / IP vs IN; old neural progenitors = oRG + IP + *PN).
# Pseudobulks = the DESeq2 input (organoid x group, >= 50 cells; output/DE_broad_v2_no_mt/pseudobulk_cache.rds).
# Writes (this folder): f2b_switch_all_hits.csv, f2b_switch_best_per_gene.csv (rule 1); f2b_switch_candidates_prog_in.csv (rule 2);
#   f2b_switch_old_examples_check.csv (the 7 old S7 examples in their new comparisons);
#   output/DTU/DTUrtle_broad_v2_no_mt/<ct>/tx_fdr_prop_<ct>.csv.gz (DTUrtle transcript q + fitted proportions, cached per comparison).
# Run from the project root (~5 min; loads 6 DTUrtle objects one at a time):
#   Rscript analysis/figures/fig2/fig2_broad_v2/f2b_08_switch_search.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
ROOT <- getwd(); OUT_DIR_F2B <- file.path(ROOT, "analysis/figures/fig2/fig2_broad_v2")
DE_DIR_F2B <- file.path(ROOT, "output/DE_broad_v2_no_mt"); DTU_DIR_F2B <- file.path(ROOT, "output/DTU/DTUrtle_broad_v2_no_mt")
source(file.path(ROOT, "code/broad_celltype_groups.R"))
gene_of <- function(feature) sub("^[^-]+-", "", feature)
MIN_GENE_PB <- 20; MIN_SHIFT <- 0.20; MIN_DIF <- 0.2

PB <- readRDS(file.path(DE_DIR_F2B, "pseudobulk_cache.rds"))
iso_gene <- gene_of(rownames(PB$iso))
contrasts <- as.data.table(t(combn(BROAD_ORDER, 2))); setnames(contrasts, c("A", "B")); contrasts[, contrast := paste0(A, "_vs_", B)]
flat_genes <- function(ct) {
  g <- fread(file.path(DE_DIR_F2B, ct, "RNA_full_results.csv"))
  g[!is.na(padj) & padj >= 0.05 & abs(log2FoldChange) < 0.5 & baseMean >= 50]
}
de_samples <- function(ct, grp) { m <- fread(file.path(DE_DIR_F2B, ct, "iso_sample_metadata.csv")); m[lineage == grp, sample_id] }
# share of each isoform within its gene (isoform assay), NA where the gene has < MIN_GENE_PB isoform reads in that pseudobulk
shares <- function(rows, cols) {
  M <- PB$iso[rows, cols, drop = FALSE]; G <- rowsum(M, iso_gene[rows])[iso_gene[rows], , drop = FALSE]
  Fr <- M / G; Fr[G < MIN_GENE_PB] <- NA; Fr
}

# ============================ rule 1: organoid-separated switch, all 36 comparisons ============================
hits <- list()
for (k in seq_len(nrow(contrasts))) {
  A <- contrasts$A[k]; B <- contrasts$B[k]; ct <- contrasts$contrast[k]
  fl <- flat_genes(ct); ca <- de_samples(ct, A); cb <- de_samples(ct, B); stopifnot(length(ca) >= 2, length(cb) >= 2)
  rows <- which(iso_gene %in% fl$feature); Fr <- shares(rows, c(ca, cb))
  fa <- Fr[, ca, drop = FALSE]; fb <- Fr[, cb, drop = FALSE]
  dt <- data.table(feature = rownames(Fr), gene = iso_gene[rows], fa = rowMeans(fa), fb = rowMeans(fb),
                   mina = apply(fa, 1, min), maxa = apply(fa, 1, max), minb = apply(fb, 1, min), maxb = apply(fb, 1, max),
                   nna = rowSums(is.na(Fr)))[nna == 0][, d := fa - fb]
  upA <- dt[d >= MIN_SHIFT & mina > maxb][order(-d), .SD[1], by = gene]
  upB <- dt[d <= -MIN_SHIFT & minb > maxa][order(d), .SD[1], by = gene]
  sw <- merge(upA, upB, by = "gene", suffixes = c("_A", "_B"))
  if (!nrow(sw)) next
  sw <- merge(sw, fl[, .(gene = feature, gene_l2fc = log2FoldChange, gene_padj = padj, gene_base = baseMean)], by = "gene")
  hits[[ct]] <- sw[, .(contrast = ct, A, B, gene, gene_l2fc, gene_padj, gene_base, n_pb_A = length(ca), n_pb_B = length(cb),
                       iso_A = feature_A, share_A_in_A = fa_A, share_A_in_B = fb_A,
                       iso_B = feature_B, share_B_in_A = fa_B, share_B_in_B = fb_B, swap = d_A - d_B)]
}
res1 <- rbindlist(hits)[order(-swap)]
fwrite(res1, file.path(OUT_DIR_F2B, "f2b_switch_all_hits.csv"))
best1 <- res1[, .SD[1], by = gene]
bt <- as.data.table(readRDS(file.path(ROOT, "data/isoform_df_ensembl_canonical_no_MT.rds")))[, .(feature, transcript_biotype, is_canonical)]
best1 <- merge(best1, bt[, .(iso_A = feature, biotype_A = transcript_biotype, canonical_A = is_canonical)], by = "iso_A", all.x = TRUE)
best1 <- merge(best1, bt[, .(iso_B = feature, biotype_B = transcript_biotype, canonical_B = is_canonical)], by = "iso_B", all.x = TRUE)
best1 <- best1[order(-swap)]
fwrite(best1, file.path(OUT_DIR_F2B, "f2b_switch_best_per_gene.csv"))
cat(sprintf("rule 1: %d gene x comparison hits, %d genes (old run: 218 hits, 116 genes)\n", nrow(res1), nrow(best1)))
print(res1[, .N, by = contrast][order(-N)])

# ============================ DTUrtle transcript tables (cached) ============================
DTU_CTS <- c("aRG_vs_IN", "oRG_vs_IN", "IP_vs_IN", "IN_vs_Astroglia", "DL_PN_vs_Astroglia", "UL_PN_vs_Astroglia")
dtu_tx <- function(ct) {
  f <- file.path(DTU_DIR_F2B, ct, paste0("tx_fdr_prop_", ct, ".csv.gz"))
  if (file.exists(f)) return(fread(f))
  suppressPackageStartupMessages({ library(qs); library("sparseDRIMSeq")
                                   library("DRIMSeq") })
  A <- sub("_vs_.*", "", ct); B <- sub(".*_vs_", "", ct)
  dt <- qread(file.path(DTU_DIR_F2B, ct, paste0("dturtle_", ct, ".qs")))
  prop <- as.data.table(DRIMSeq::proportions(dt$drim)); samp <- as.data.table(dt$drim@samples)
  col_a <- as.character(samp[condition == A, sample_id][1]); col_b <- as.character(samp[condition == B, sample_id][1])
  stopifnot(!is.na(col_a), !is.na(col_b))
  fdr <- as.data.table(dt$FDR_table)[, .(gene = geneID, tx = txID, gene_q = gene, tx_q = transcript)]
  rm(dt); invisible(gc())
  out <- merge(fdr, prop[, .(tx = feature_id, prop_A = get(col_a), prop_B = get(col_b))], by = "tx", all.x = TRUE)[, dIF := prop_A - prop_B]
  fwrite(out, f); out
}

# ============================ rule 2: DTUrtle switch, progenitor groups vs interneurons ============================
out2 <- list()
for (ct in c("aRG_vs_IN", "oRG_vs_IN", "IP_vs_IN")) {
  A <- sub("_vs_.*", "", ct); tx <- dtu_tx(ct)
  up <- tx[gene_q < 0.01 & tx_q < 0.01 & dIF >= MIN_DIF][order(-dIF), .SD[1], by = gene]
  dn <- tx[gene_q < 0.01 & tx_q < 0.01 & dIF <= -MIN_DIF][order(dIF), .SD[1], by = gene]
  sw <- merge(up[, .(gene, dtu_gene_q = gene_q, iso_up_A = tx, dIF_up = dIF)], dn[, .(gene, iso_up_IN = tx, dIF_dn = dIF)], by = "gene")
  fl <- flat_genes(ct)
  sw <- merge(sw, fl[, .(gene = feature, gene_l2fc = log2FoldChange, gene_padj = padj, gene_base = baseMean)], by = "gene")
  ca <- de_samples(ct, A); cb <- de_samples(ct, "IN"); cols <- c(ca, cb)
  for (i in seq_len(nrow(sw))) {
    rows <- match(c(sw$iso_up_A[i], sw$iso_up_IN[i]), rownames(PB$iso)); stopifnot(!anyNA(rows))
    gi <- which(iso_gene == sw$gene[i]); tot <- colSums(PB$iso[gi, cols, drop = FALSE])
    d <- data.table(pb = cols, org = sub("\\|.*", "", cols), grp = sub(".*\\|", "", cols), tot,
                    fu = PB$iso[rows[1], cols] / tot, fd = PB$iso[rows[2], cols] / tot)[tot >= MIN_GENE_PB]
    if (!d[grp == A, .N] || !d[grp == "IN", .N]) next
    s <- d[, .(fu = mean(fu), fd = mean(fd)), by = grp]
    paired <- d[grepl("^org_6", org), .(du = fu[grp == A] - fu[grp == "IN"], dd = fd[grp == A] - fd[grp == "IN"]), by = org][!is.na(du) & !is.na(dd)]
    out2[[paste(ct, sw$gene[i])]] <- data.table(contrast = ct, sw[i, .(gene, gene_l2fc, gene_padj, gene_base, dtu_gene_q)],
      max_abs_dIF = max(sw$dIF_up[i], -sw$dIF_dn[i]), iso_up_A = sw$iso_up_A[i], iso_up_IN = sw$iso_up_IN[i],
      share_upA_A = s[grp == A, fu], share_upA_IN = s[grp == "IN", fu], share_upIN_A = s[grp == A, fd], share_upIN_IN = s[grp == "IN", fd],
      n_pb_A = d[grp == A, .N], n_pb_IN = d[grp == "IN", .N],
      n_paired_6mo = nrow(paired), paired_consistent = nrow(paired) > 0 && all(paired$du > 0) && all(paired$dd < 0))
  }
}
res2 <- rbindlist(out2, fill = TRUE)
res2[, swap := (share_upA_A - share_upA_IN) + (share_upIN_IN - share_upIN_A)]
res2 <- res2[order(contrast, -swap)]
fwrite(res2, file.path(OUT_DIR_F2B, "f2b_switch_candidates_prog_in.csv"))
cat("rule 2 candidates per comparison:\n"); print(res2[, .(n = .N, swap_gt_0.4 = sum(swap > 0.4), paired_ok = sum(paired_consistent)), by = contrast])

# ============================ the 7 old S7 examples in their new comparisons ============================
old <- fread(text = "gene,iso1,iso2,old_contrast,new_contrasts
DUT,ENST00000331200.8,ENST00000455976.6,Astroglia_vs_Interneurons,IN_vs_Astroglia
PITPNC1,ENST00000581322.6,ENST00000580974.6,Astroglia_vs_Deep_layer,DL_PN_vs_Astroglia
FUBP3,ENST00000319725.10,ENST00000650723.1,Astroglia_vs_Upper_layer,UL_PN_vs_Astroglia
GTF3A,ENST00000381140.10,ENST00000419181.5,Astroglia_vs_Deep_layer,DL_PN_vs_Astroglia
CCSER2,ENST00000372088.8,ENST00000543283.2,Astroglia_vs_Deep_layer,DL_PN_vs_Astroglia
FRMD4B,ENST00000398540.8,ENST00000459638.5,Neural_Progenitors_vs_Interneurons,oRG_vs_IN;IP_vs_IN
ENOSF1,ENST00000647584.2,ENST00000584259.6,Neural_Progenitors_vs_Interneurons,oRG_vs_IN;IP_vs_IN")
old <- old[, .(new_contrast = strsplit(new_contrasts, ";")[[1]]), by = .(gene, iso1, iso2, old_contrast)]
chk <- rbindlist(lapply(seq_len(nrow(old)), function(i) {
  e <- old[i]; ct <- e$new_contrast; A <- sub("_vs_.*", "", ct); B <- sub(".*_vs_", "", ct)
  txs <- paste0(c(e$iso1, e$iso2), "-", e$gene)
  g <- fread(file.path(DE_DIR_F2B, ct, "RNA_full_results.csv"))[feature == e$gene]
  ca <- de_samples(ct, A); cb <- de_samples(ct, B)
  Fr <- shares(which(iso_gene == e$gene), c(ca, cb))[txs, , drop = FALSE]
  dq <- dtu_tx(ct); q <- dq[match(txs, dq$tx)]   # NA row = isoform not tested by DTUrtle in this comparison
  sep <- function(r) { a <- Fr[r, ca]; b <- Fr[r, cb]; !anyNA(c(a, b)) && (min(a) > max(b) || min(b) > max(a)) }
  data.table(gene = e$gene, old_contrast = e$old_contrast, new_contrast = ct,
             gene_l2fc = g$log2FoldChange, gene_padj = g$padj, gene_base = g$baseMean,
             gene_flat = isTRUE(g$padj >= 0.05 & abs(g$log2FoldChange) < 0.5 & g$baseMean >= 50),
             iso1_share_A = mean(Fr[1, ca], na.rm = TRUE), iso1_share_B = mean(Fr[1, cb], na.rm = TRUE),
             iso2_share_A = mean(Fr[2, ca], na.rm = TRUE), iso2_share_B = mean(Fr[2, cb], na.rm = TRUE),
             pb_A = length(ca), pb_B = length(cb), pb_lowdepth = sum(is.na(Fr[1, ])),
             organoid_separated = sep(1) && sep(2), dtu_gene_q = q$gene_q[1], iso1_q = q$tx_q[1], iso2_q = q$tx_q[2],
             iso1_dIF = q$dIF[1], iso2_dIF = q$dIF[2], dtu_tested = paste(!is.na(q$tx), collapse = "/"),
             rule1_hit = nrow(res1[contrast == ct & gene == e$gene]) > 0,
             rule2_hit = nrow(res2[contrast == ct & gene == e$gene]) > 0)
}))
fwrite(chk, file.path(OUT_DIR_F2B, "f2b_switch_old_examples_check.csv"))
options(width = 250)
print(chk[, .(gene, new_contrast, l2fc = round(gene_l2fc, 2), padj = signif(gene_padj, 2), flat = gene_flat,
              iso1 = sprintf("%.0f>%.0f", 100 * iso1_share_A, 100 * iso1_share_B), iso2 = sprintf("%.0f>%.0f", 100 * iso2_share_A, 100 * iso2_share_B),
              pb = paste(pb_A, pb_B, sep = "/"), sep = organoid_separated, gq = signif(dtu_gene_q, 2), q1 = signif(iso1_q, 2), q2 = signif(iso2_q, 2),
              dIF1 = round(iso1_dIF, 2), dIF2 = round(iso2_dIF, 2), dtu_tested, rule1_hit, rule2_hit)])
