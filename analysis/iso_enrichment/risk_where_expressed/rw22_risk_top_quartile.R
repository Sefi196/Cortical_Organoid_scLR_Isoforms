#!/usr/bin/env Rscript
# =============================================================================
# rw22 - a simpler read-out of rw11 for Fig 5B (2026-10-27): what share of risk isoforms sit in the top quarter of the atlas by
# expression? Random isoforms would put 25% there by construction, so no null sets are needed.
# Expression exactly as rw11: mean CPM over the 8 whole-organoid pseudobulks (equal weight per organoid), every annotated (ENST)
# atlas isoform including zero-read ones; percentile = average rank. Genes = sum of all their isoforms, among all genes.
# Per disorder (All tabs, found in the atlas):
#   risk isoforms          % with percentile > 75 among annotated isoforms; binomial test vs 25%
#   other isoforms of the same genes   every other annotated isoform of the risk isoforms' genes (unique), % > 75
#   parent genes           % of the genes with percentile > 75 among all genes; binomial test vs 25%
# Outputs: output/risk_where_expressed/rw22_atlas_isoform_expression.csv.gz (cache: feature, cpm; ~3 min to rebuild),
#          rw22_top_quartile.csv, rw22_percentiles_long.csv.gz + rw22_percentile_summary.csv (Fig 5B violins)
# Run from the project root:  Rscript analysis/iso_enrichment/risk_where_expressed/rw22_risk_top_quartile.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(SeuratObject); library(readxl) })
ROOT <- getwd(); OUT <- file.path(ROOT, "output/risk_where_expressed")
MERGED_QS <- file.path(ROOT, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs")
source(file.path(ROOT, "code/risk_sources.R"))   # 2026-12-10: lists WITHOUT Walker 2019 (RISK_KEEP_WALKER=1 = old); old outputs *_withWalker
CACHE <- file.path(OUT, "rw22_atlas_isoform_expression.csv.gz")
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD"); TOP <- 75
get_base_enst <- function(x) sub("^((ENST|ENSMUST)\\d+)(?:\\.[0-9]+)?(?:[-_].*)?$", "\\1", x, perl = TRUE)

if (!file.exists(CACHE)) {
  obj <- qs::qread(MERGED_QS)
  counts <- LayerData(obj[["iso"]], layer = "counts"); samples <- obj@meta.data$sample
  rm(obj); invisible(gc())
  orgs <- sort(unique(samples))
  O <- as.matrix(counts %*% sparseMatrix(i = seq_along(samples), j = match(samples, orgs), x = 1, dims = c(length(samples), length(orgs))))
  fwrite(data.table(feature = rownames(counts), cpm = rowMeans(sweep(O, 2, colSums(O), "/")) * 1e6), CACHE)
}
iso <- fread(CACHE)[, gene := sub("^[^-]+-", "", feature)]
genes <- iso[, .(cpm = sum(cpm)), by = gene][, pct := 100 * frank(cpm, ties.method = "average") / .N]
iso <- iso[grepl("^ENST", feature)][, `:=`(base = get_base_enst(feature), pct = 100 * frank(cpm, ties.method = "average") / .N)]
cat("annotated atlas isoforms:", nrow(iso), "| genes:", nrow(genes), "\n")
chk <- fread(file.path(OUT, "rw11_expression_per_isoform.csv"))                      # must reproduce rw11 exactly
chk <- merge(chk[, .(feature, pct_rw11 = pct)], iso[, .(feature, pct)], by = "feature")
stopifnot(nrow(chk) > 0, max(abs(chk$pct - chk$pct_rw11)) < 1e-6)

risk <- rbindlist(lapply(DIS, function(d) data.table(disorder = d,
  base = unique(get_base_enst(read_risk_tab(paste0(d, "_All"))$Transcript_ID)))))
risk <- unique(merge(risk, iso[, .(base, feature, gene, pct)], by = "base"), by = c("disorder", "feature"))
bt <- function(k, n) { ci <- binom.test(k, n)$conf.int                       # 95% CI; one-sided P vs the 25% expected by chance
  c(lo = 100 * ci[1], hi = 100 * ci[2], p = binom.test(k, n, 1 - TOP / 100, alternative = "greater")$p.value) }
res <- rbindlist(lapply(DIS, function(d) {
  r <- risk[disorder == d]
  sis <- iso[gene %in% r$gene & !(feature %in% r$feature)]
  g <- genes[gene %in% unique(r$gene)]
  rbind(data.table(disorder = d, set = "Risk isoforms", n = nrow(r), k = sum(r$pct > TOP), t(bt(sum(r$pct > TOP), nrow(r)))),
        data.table(disorder = d, set = "Other isoforms of the same genes", n = nrow(sis), k = sum(sis$pct > TOP), t(bt(sum(sis$pct > TOP), nrow(sis)))),
        data.table(disorder = d, set = "Parent genes", n = nrow(g), k = sum(g$pct > TOP), t(bt(sum(g$pct > TOP), nrow(g)))))
}))
res[, `:=`(pct = 100 * k / n, fdr = p.adjust(p, "BH"))]
fwrite(res, file.path(OUT, "rw22_top_quartile.csv"))
print(res[, .(disorder, set, n, k, pct = round(pct, 1), ci = sprintf("%.1f-%.1f", lo, hi), fdr = signif(fdr, 2))])

# Full percentile distributions for the Fig 5B violins (2026-10-27): the same three sets, one row per isoform or gene.
# Random isoforms (genes) have percentiles uniform on 0-100, so the expected median is 50.
#   p_vs_atlas   one-sample Wilcoxon of percentile - 50, one-sided greater
#   p_vs_others  risk isoforms vs the other isoforms of the same genes, Wilcoxon rank-sum, one-sided greater
dist <- rbindlist(lapply(DIS, function(d) {
  r <- risk[disorder == d]
  rbind(data.table(disorder = d, set = "Risk isoforms", id = r$feature, pct = r$pct),
        iso[gene %in% r$gene & !(feature %in% r$feature), .(disorder = d, set = "Other isoforms of the same genes", id = feature, pct)],
        genes[gene %in% unique(r$gene), .(disorder = d, set = "Parent genes", id = gene, pct)])
}))
fwrite(dist, file.path(OUT, "rw22_percentiles_long.csv.gz"))
summ <- dist[, .(n = .N, median = median(pct), q1 = quantile(pct, 0.25), q3 = quantile(pct, 0.75),
                 p_vs_atlas = wilcox.test(pct - 50, alternative = "greater")$p.value), by = .(disorder, set)]
summ <- merge(summ, dist[, .(set = "Risk isoforms", p_vs_others = wilcox.test(pct[set == "Risk isoforms"], pct[set == "Other isoforms of the same genes"],
                                                                              alternative = "greater")$p.value), by = disorder],
              by = c("disorder", "set"), all.x = TRUE)
summ[, `:=`(fdr_vs_atlas = p.adjust(p_vs_atlas, "BH"), fdr_vs_others = p.adjust(p_vs_others, "BH"))]
fwrite(summ, file.path(OUT, "rw22_percentile_summary.csv"))
print(summ[, .(disorder, set, n, median = round(median, 1), iqr = sprintf("%.0f-%.0f", q1, q3),
               fdr_vs_atlas = signif(fdr_vs_atlas, 2), fdr_vs_others = signif(fdr_vs_others, 2))])
