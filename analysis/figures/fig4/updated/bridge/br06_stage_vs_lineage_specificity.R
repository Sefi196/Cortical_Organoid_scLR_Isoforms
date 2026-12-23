#!/usr/bin/env Rscript
# br06 (2026-12-18). Splits Fig. 4's
# 7-segment relative specificity into STAGE (root + 2 trunks = progenitor stages) vs LINEAGE (4 branch tips = specified lineages):
#   * where each Fig. 4A group peaks (tip vs root/trunk) -> NO difference (increased 76.1% tip vs follows 78.2%): don't claim the
#     increased-specificity isoforms arise "at the tips";
#   * relative specificity among the 4 tips only: 1,266 / 1,928 increased-specificity isoforms (65.7%) stay >= 0.2 -> most of the
#     7-segment signal is between specified lineages, not stage; all 32,115: 2,216 (6.9%) >= 0.2, 602 (1.9%) <= -0.2;
#   * gene peaks in root/trunk while the isoform peaks at a tip: 12.4% of increased vs 3.7% of follows (RPS24, HIKESHI).
# Gene = sum of ALL its isoforms' segment means (as the atlas). Early-only (3-segment) tau is on a different scale: compare ORs, not %.
# Run from the project root (~1 min). Output: br06_stage_vs_lineage_specificity.csv (per isoform) + printed tables.
suppressMessages(library(data.table))
a <- as.data.table(readRDS("output/uzquiano_label_transfer_no_mt_iso/atlas_phase2_no_mt_iso_renormalized.rds"))
seg <- c("seg1_Astroglia_branch","seg2_CFuPN_branch","seg3_CPN_branch","seg4_GlialPrec_branch","seg5_neuronal_trunk","seg6_glial_trunk","seg7_root")
lab <- c("Astroglia","CFuPN","CPN","OPC","Neuronal trunk","Glial trunk","Root")
M <- as.matrix(a[, paste0("mean_expr_", seg), with = FALSE]); colnames(M) <- lab
G <- rowsum(M, a$gene_symbol)                                  # gene = sum of ALL its isoforms (as the atlas)
tau <- function(x) { if (any(is.na(x)) || max(x) <= 0) return(NA_real_); sum(1 - x / max(x)) / (length(x) - 1) }
tips <- lab[1:4]; early <- lab[5:7]
a[, iso_peak := lab[max.col(M, ties.method = "first")]]
a[, gene_peak := lab[max.col(G[gene_symbol, ], ties.method = "first")]]
a[, rel_tip := apply(M[, tips], 1, tau) - apply(G[gene_symbol, tips], 1, tau)]
a[, rel_early := apply(M[, early], 1, tau) - apply(G[gene_symbol, early], 1, tau)]
d <- a[pct_detecting >= 5 & mean_expr_detecting >= 0.2 & !is.na(specificity_advantage)]
d[, grp := fifelse(specificity_advantage >= 0.2, "Increased", fifelse(specificity_advantage <= -0.2, "Reduced", "Follows"))]
stopifnot(nrow(d) == 32115)
cat("\n== where each group's isoforms peak (% of group) ==\n")
print(dcast(d[, .N, by = .(grp, where = fifelse(iso_peak %in% tips, "tip (specified lineage)", "root/trunk (progenitor stages)"))][, pct := round(100 * N / sum(N), 1), by = grp], grp ~ where, value.var = "pct"))
cat("\n== peak segment, % of group ==\n")
print(dcast(d[, .N, by = .(grp, iso_peak)][, pct := round(100 * N / sum(N), 1), by = grp], iso_peak ~ grp, value.var = "pct"))
cat("\n== isoform peaks in a different segment from its gene (% of group) ==\n")
print(d[, .(n = .N, pct_diff_peak = round(100 * mean(iso_peak != gene_peak), 1),
            pct_iso_tip_gene_early = round(100 * mean(iso_peak %in% tips & gene_peak %in% early), 1)), by = grp])
cat("\n== relative specificity among the 4 tips only (between specified lineages) ==\n")
print(d[, .(n = .N, tip_rel_ge_0.2 = sum(rel_tip >= 0.2, na.rm = TRUE), pct = round(100 * mean(rel_tip >= 0.2, na.rm = TRUE), 1),
            tip_rel_le_m0.2 = sum(rel_tip <= -0.2, na.rm = TRUE)), by = grp])
cat(sprintf("\nall 32,115: tips-only rel >= 0.2: %d (%.1f%%); <= -0.2: %d (%.1f%%)\n", sum(d$rel_tip >= 0.2, na.rm = TRUE),
            100 * mean(d$rel_tip >= 0.2, na.rm = TRUE), sum(d$rel_tip <= -0.2, na.rm = TRUE), 100 * mean(d$rel_tip <= -0.2, na.rm = TRUE)))
cat(sprintf("all 32,115: early-only rel >= 0.2: %d (%.1f%%); <= -0.2: %d (%.1f%%)\n", sum(d$rel_early >= 0.2, na.rm = TRUE),
            100 * mean(d$rel_early >= 0.2, na.rm = TRUE), sum(d$rel_early <= -0.2, na.rm = TRUE), 100 * mean(d$rel_early <= -0.2, na.rm = TRUE)))
ex <- d[grepl("ENST00000360830|ENST00000464716|ENST00000645440|BambuTx9799|ENST00000361758", transcript_id),
        .(transcript_id, gene_symbol, grp, iso_peak, gene_peak, rel = round(specificity_advantage, 2), rel_tip = round(rel_tip, 2))]
cat("\n== examples ==\n"); print(ex)
fwrite(d[, .(transcript_id, gene_symbol, group = grp, relative_specificity = specificity_advantage, rel_tip = round(rel_tip, 4), rel_early = round(rel_early, 4), iso_peak, gene_peak)], "analysis/figures/fig4/updated/bridge/br06_stage_vs_lineage_specificity.csv")
