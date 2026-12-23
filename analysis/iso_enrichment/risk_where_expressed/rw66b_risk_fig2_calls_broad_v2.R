#!/usr/bin/env Rscript
# =============================================================================
# rw66b - rw66 with the REVISED broad groups (reviewer response, 2026-12-10; code/broad_celltype_groups.R): the new Fig 2E markers
# (9 groups, f2b_01), the 36 DESeq2 / DTUrtle comparisons of output/DE_broad_v2_no_mt + DTUrtle_broad_v2_no_mt. Otherwise identical
# (same seed, rw06 cache, matching). rw66 itself (old 7 groups) is left untouched. Table S7.
# rw66 - how often are risk isoforms among the Fig 2 cell-type calls? (2026-11-02). Descriptive; rw10 asked the same with 22-cell-type
# markers and no dIF
# rule, this version uses the Fig 2 definitions exactly:
#   Isoform marker   isoform marker of a broad cell type (Fig 2E: FindAllMarkers by lineage, 7 broad cell types; f2v2_lineage_iso_markers.csv)
#   DTE              isoform DESeq2 padj < 0.05 in >= 1 of the 21 broad-cell-type contrasts (Fig 2F; output/DE_lineage_no_mt)
#   DTU              DTUrtle significant transcript (stageR, OFDR 0.01) in a contrast where its gene is a DTU gene by the paper's rule
#                    (gene q < 0.01, minimal transcript q < 0.01, >= 1 significant transcript, |max usage difference| > 0.2; Fig 2F)
#   Isoform-only     DTE or DTU in a contrast where the gene was tested at the gene level and not DGE (padj >= 0.05) (Fig 2F/G logic)
#   DGE (gene)       parent gene DESeq2 padj < 0.05 in >= 1 of the 21 contrasts
#   Gene marker      parent gene marker of a broad cell type (Fig 2E; f2v2_lineage_gene_markers.csv)
# Denominator: every risk isoform (or parent gene) with reads in the atlas (rw06 cache, All tabs); untested = not called.
# References: all annotated (ENST) atlas isoforms / all genes with reads; and 1,000 sets matched on expression x detection decile
# (rw06 bins, as rw10) drawn from non-risk features.
# Outputs: output/risk_where_expressed/rw66_risk_fig2_calls_broad_v2.csv (+ rw66_dtu_per_contrast_broad_v2.rds cache).
# Run from the project root (~3 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(qs) })
set.seed(20261102)
ROOT <- getwd(); RW <- file.path(ROOT, "output/risk_where_expressed"); F2 <- file.path(ROOT, "analysis/figures/fig2/fig2_broad_v2")
DE_DIR <- file.path(ROOT, "output/DE_broad_v2_no_mt"); DTU_DIR <- file.path(ROOT, "output/DTU/DTUrtle_broad_v2_no_mt")
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD"); N_SETS <- 1000
gene_of <- function(f) sub("^[^-]+-", "", f)

# ---- per-contrast calls ----------------------------------------------------------------------------
cns <- list.dirs(DE_DIR, recursive = FALSE, full.names = FALSE)
cns <- cns[file.exists(file.path(DE_DIR, cns, "iso_full_results.csv"))]; stopifnot(length(cns) == 36)
dte <- rbindlist(lapply(cns, function(cn) fread(file.path(DE_DIR, cn, "iso_full_results.csv"), select = c("feature", "padj"))[, contrast := cn]))
dge <- rbindlist(lapply(cns, function(cn) fread(file.path(DE_DIR, cn, "RNA_full_results.csv"), select = c("feature", "padj"))[, contrast := cn]))
CACHE <- file.path(RW, "rw66_dtu_per_contrast_broad_v2.rds")
if (!file.exists(CACHE)) {
  dcn <- list.dirs(DTU_DIR, recursive = FALSE, full.names = FALSE)
  dcn <- dcn[file.exists(file.path(DTU_DIR, dcn, paste0("dturtle_", dcn, ".qs")))]; stopifnot(length(dcn) == 36)
  dtu <- rbindlist(lapply(dcn, function(cn) {
    x <- qread(file.path(DTU_DIR, cn, paste0("dturtle_", cn, ".qs"))); sig <- unname(x$sig_tx); rm(x); invisible(gc())
    tb <- fread(file.path(DTU_DIR, cn, paste0("dtu_table_", cn, ".csv")))
    pc <- grep("^max\\(", names(tb), value = TRUE)
    ok <- tb[!is.na(gene_qvalue) & !is.na(minimal_tx_qvalue) & gene_qvalue < 0.01 & minimal_tx_qvalue < 0.01 & number_significant_tx >= 1 &
               abs(get(pc)) > 0.20, gene_ID]
    cat(sprintf("  %s: %d significant transcripts, %d DTU genes\n", cn, length(sig), length(ok)))
    rbind(data.table(contrast = cn, level = "tx", id = sig), data.table(contrast = cn, level = "gene", id = ok))
  }))
  saveRDS(dtu, CACHE)
}
dtu <- readRDS(CACHE)
# DE and DTUrtle contrast folders use the same A_vs_B names? (one direction each; align as unordered pairs)
pair <- function(cn) vapply(strsplit(cn, "_vs_", fixed = TRUE), function(v) paste(sort(v), collapse = "|"), "")
dte[, pr := pair(contrast)]; dge[, pr := pair(contrast)]; dtu[, pr := pair(contrast)]
stopifnot(setequal(unique(dte$pr), unique(dtu$pr)))
dtu_tx <- unique(merge(dtu[level == "tx", .(pr, id, gene = gene_of(id))], dtu[level == "gene", .(pr, gene = id)], by = c("pr", "gene"))[, .(pr, id)])
gene_flat <- dge[!is.na(padj) & padj >= 0.05, .(pr, gene = feature)]
iso_change <- unique(rbind(dte[!is.na(padj) & padj < 0.05, .(pr, id = feature)], dtu_tx))[, gene := gene_of(id)]
iso_only <- unique(merge(iso_change, gene_flat, by = c("pr", "gene"))$id)

mk_iso <- fread(file.path(F2, "f2b_iso_markers.csv"))[p_val_adj < 0.05 & avg_log2FC > 0, unique(gene)]
mk_gene <- fread(file.path(F2, "f2b_gene_markers.csv"))[p_val_adj < 0.05 & avg_log2FC > 0, unique(gene)]

# ---- features, risk sets, matched sampling (rw06 cache) ---------------------------------------------
cache <- readRDS(file.path(RW, "rw06_cache.rds"))
fi <- cache[["isoforms"]]$f; fg <- cache[["parent genes"]]$f
ri <- cache[["isoforms"]]$rs; rg <- cache[["parent genes"]]$rs
# 2026-12-10 (Fig 5 rebuild): the rw06 cache predates the decision, so its risk
# sets are filtered here to the Walker-free lists (code/risk_sources.R; only SCZ changes). A parent gene leaves a disorder's set only when
# none of its remaining risk isoforms (atlas features or workbook symbols) is left. RISK_KEEP_WALKER=1 = the earlier table.
source(file.path(ROOT, "code/risk_sources.R"))
if (!RISK_KEEP_WALKER) {
  wl <- rbindlist(lapply(DIS, function(d) { w <- read_risk_tab(paste0(d, "_All"))
    data.table(disorder = d, base = sub("\\..*", "", w$Transcript_ID), sym = w$Gene_Symbol) }))
  drop_i <- ri[!paste(disorder, base) %in% wl[, paste(disorder, base)]]
  ri <- ri[paste(disorder, base) %in% wl[, paste(disorder, base)]]
  keep_g <- unique(rbind(ri[, .(disorder, g = sub("^[^-]+-", "", id))], wl[, .(disorder, g = sym)]))
  drop_g <- unique(drop_i[, .(disorder, g = sub("^[^-]+-", "", id))])[!paste(disorder, g) %in% keep_g[, paste(disorder, g)]]
  rg <- rg[!paste(disorder, id) %in% drop_g[, paste(disorder, g)]]
  cat(sprintf("Walker-only risk features removed: %d isoforms, %d parent genes (%s)\n", nrow(drop_i), nrow(drop_g),
              paste(unique(drop_i$disorder), collapse = ", ")))
}
calls <- list(
  list(name = "Isoform marker (Fig 2E)", level = "Isoform", f = fi, rs = ri, hits = mk_iso),
  list(name = "DTE", level = "Isoform", f = fi, rs = ri, hits = unique(dte[!is.na(padj) & padj < 0.05, feature])),
  list(name = "DTU", level = "Isoform", f = fi, rs = ri, hits = unique(dtu_tx$id)),
  list(name = "DTE or DTU", level = "Isoform", f = fi, rs = ri, hits = unique(iso_change$id)),
  list(name = "Isoform-only change (DTE/DTU, gene not DGE)", level = "Isoform", f = fi, rs = ri, hits = iso_only),
  list(name = "DGE", level = "Gene", f = fg, rs = rg, hits = unique(dge[!is.na(padj) & padj < 0.05, feature])),
  list(name = "DTU gene (Fig 2F rule)", level = "Gene", f = fg, rs = rg, hits = unique(dtu[level == "gene", id])),
  list(name = "Gene marker (Fig 2E)", level = "Gene", f = fg, rs = rg, hits = mk_gene))
res <- rbindlist(lapply(calls, function(ct) {
  f <- copy(ct$f)[, hit := id %in% ct$hits]
  ref <- if (ct$level == "Isoform") f[grepl("^ENST", id)] else f
  pool <- ref[!(id %in% ct$rs$id)]; by_bin <- split(pool$hit, pool$bin); by_expr <- split(pool$hit, sub(" .*", "", pool$bin))
  pick <- function(k, n) { x <- by_bin[[k]]; if (!length(x)) x <- by_expr[[sub(" .*", "", k)]]; x[sample.int(length(x), n, replace = TRUE)] }
  rbindlist(lapply(DIS, function(d) {
    r <- f[id %in% ct$rs[disorder == d, id]]; bins <- table(r$bin)
    null <- replicate(N_SETS, mean(unlist(lapply(names(bins), function(k) pick(k, bins[[k]])))))
    data.table(call = ct$name, level = ct$level, disorder = d, n = nrow(r), n_hit = sum(r$hit), pct = 100 * mean(r$hit),
               all_pct = 100 * mean(ref$hit), matched_mid = 100 * median(null), matched_lo = 100 * quantile(null, 0.025),
               matched_hi = 100 * quantile(null, 0.975), p = (1 + sum(abs(null - mean(null)) >= abs(mean(r$hit) - mean(null)))) / (N_SETS + 1))
  }))
}))
res[, fdr := p.adjust(p, "BH")]
fwrite(res, file.path(RW, "rw66_risk_fig2_calls_broad_v2.csv"))
print(res[, .(call, disorder, n, n_hit, pct = round(pct, 1), all = round(all_pct, 1), matched = sprintf("%.1f (%.1f-%.1f)", matched_mid, matched_lo, matched_hi),
              fdr = signif(fdr, 2))], nrows = 100)
cat("\nranges over the five disorders:\n")
print(res[, .(risk = sprintf("%.0f-%.0f%%", min(pct), max(pct)), all = sprintf("%.0f%%", all_pct[1]),
              matched = sprintf("%.0f-%.0f%%", min(matched_mid), max(matched_mid))), by = call])
