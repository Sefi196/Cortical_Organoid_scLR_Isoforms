#!/usr/bin/env Rscript
# =============================================================================
# Fig 1E: how different are replicate organoids in cell-type composition? (2026-12-10)
#   JSD   Jensen-Shannon divergence (bits, 0 = identical, 1 = no shared cell types) between every pair of organoids (all 8; pairs from
#         different ages give the scale of a real biological difference)
#   MI    mutual information between organoid and cell type among the cells of one age (bits) = the size-weighted JSD of that age's
#         organoids; normalised MI = MI / H(cell type) = share of the age's cell-type entropy explained by which organoid a cell came from.
#         2 N ln(2) MI is the G statistic of the organoid x cell-type table, so the permutation P below = an exact-ish G-test.
#   null  organoid labels shuffled among the age's cells (2,000 times): the JSD / MI that cell sampling alone gives with these cell
#         numbers (both are biased upward in finite samples); "excess" = observed minus the null mean
#   CI    95% bootstrap interval (cells resampled within each organoid, 2,000 times)
# Two levels: the 22 cell types of Fig 1E, and the 9 revised broad groups (code/broad_celltype_groups.R; excluded cell types = "Other").
# Input: fig1E_cells_per_celltype_organoid.csv (build_fig1DE_umaps_composition.R). Outputs (analysis/figures/fig1/):
#   fig1E_replicate_jsd_pairs.csv, fig1E_replicate_mi_by_age.csv. Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table) })
ROOT <- getwd(); D <- file.path(ROOT, "analysis/figures/fig1"); source(file.path(ROOT, "code/broad_celltype_groups.R"))
set.seed(20261210); B <- 2000
x <- fread(file.path(D, "fig1E_cells_per_celltype_organoid.csv"))
long <- melt(x, id.vars = c("age", "org"), variable.name = "ct", value.name = "n", variable.factor = FALSE)
long[, broad := broad_group(ct)]
H <- function(p) { p <- p[p > 0]; -sum(p * log2(p)) }
jsd <- function(a, b) { p <- a / sum(a); q <- b / sum(b); H((p + q) / 2) - (H(p) + H(q)) / 2 }
mi <- function(m) { pc <- colSums(m) / sum(m); w <- rowSums(m) / sum(m); H(pc) - sum(w * apply(m, 1, function(r) H(r / sum(r)))) }
cells_of <- function(v) rep(seq_along(v), v)                                   # count vector -> one category index per cell
tab_of <- function(lab, k, K) { m <- matrix(0, k, K); t <- table(factor(lab$o, 1:k), factor(lab$c, 1:K)); m[] <- t; m }

res_pair <- list(); res_age <- list()
for (lev in c("celltype", "broad")) {
  w <- if (lev == "celltype") dcast(long, age + org ~ ct, value.var = "n") else dcast(long[, .(n = sum(n)), by = .(age, org, broad)], age + org ~ broad, value.var = "n")
  M <- as.matrix(w[, -(1:2)]); rownames(M) <- w$org; ages <- setNames(w$age, w$org)
  # pairwise JSD, all organoids; null + CI only for pairs of the same age
  for (pr in combn(rownames(M), 2, simplify = FALSE)) {
    a <- M[pr[1], ]; b <- M[pr[2], ]; obs <- jsd(a, b); same <- ages[pr[1]] == ages[pr[2]]
    nl <- ci <- c(NA, NA, NA)
    if (same) {
      cells <- c(cells_of(a), cells_of(b)); na <- sum(a)
      nd <- replicate(B, { s <- sample(cells); jsd(tabulate(s[1:na], length(a)), tabulate(s[-(1:na)], length(a))) })
      bs <- replicate(B, jsd(tabulate(sample(cells_of(a), replace = TRUE), length(a)), tabulate(sample(cells_of(b), replace = TRUE), length(a))))
      nl <- c(mean(nd), quantile(nd, 0.95), (1 + sum(nd >= obs)) / (B + 1)); ci <- quantile(bs, c(0.025, 0.975))
    }
    res_pair[[length(res_pair) + 1]] <- data.table(level = lev, a = pr[1], b = pr[2], age_a = ages[pr[1]], age_b = ages[pr[2]], same_age = same,
      jsd_bits = obs, jsd_ci_lo = ci[1], jsd_ci_hi = ci[2], null_mean = nl[1], null_95 = nl[2], excess = obs - nl[1], perm_p = nl[3],
      tvd_pct = 50 * sum(abs(a / sum(a) - b / sum(b))))
  }
  # MI per age
  for (ag in unique(ages)) {
    m <- M[ages == ag, , drop = FALSE]; m <- m[, colSums(m) > 0, drop = FALSE]; k <- nrow(m); K <- ncol(m)
    obs <- mi(m); hc <- H(colSums(m) / sum(m))
    lab <- data.table(o = rep(rep(1:k, ncol(m)), as.vector(m)), c = rep(rep(1:K, each = k), as.vector(m)))
    nd <- replicate(B, mi(tab_of(data.table(o = sample(lab$o), c = lab$c), k, K)))
    bs <- replicate(B, { mb <- t(sapply(1:k, function(i) tabulate(sample(cells_of(m[i, ]), replace = TRUE), K))); mi(mb) })
    res_age[[length(res_age) + 1]] <- data.table(level = lev, age = ag, organoids = paste(rownames(m), collapse = "/"), cells = sum(m),
      cell_types = K, mi_bits = obs, mi_ci_lo = quantile(bs, 0.025), mi_ci_hi = quantile(bs, 0.975), null_mean = mean(nd), null_95 = quantile(nd, 0.95),
      excess = obs - mean(nd), perm_p = (1 + sum(nd >= obs)) / (B + 1), H_celltype_bits = hc, nmi = obs / hc, nmi_excess = (obs - mean(nd)) / hc)
  }
}
P <- rbindlist(res_pair); A <- rbindlist(res_age)
fwrite(P, file.path(D, "fig1E_replicate_jsd_pairs.csv")); fwrite(A, file.path(D, "fig1E_replicate_mi_by_age.csv"))
r3 <- function(v) round(v, 3)
cat("== MI between organoid and cell type, per age ==\n")
print(A[, .(level, age, organoids, mi = r3(mi_bits), ci = sprintf("%.3f-%.3f", mi_ci_lo, mi_ci_hi), null = r3(null_mean), p = signif(perm_p, 2),
            nmi_pct = round(100 * nmi, 1), nmi_excess_pct = round(100 * nmi_excess, 1))])
cat("\n== pairwise JSD (bits), same-age pairs ==\n")
print(P[same_age == TRUE, .(level, pair = paste(a, b, sep = "-"), jsd = r3(jsd_bits), ci = sprintf("%.3f-%.3f", jsd_ci_lo, jsd_ci_hi),
                            null = r3(null_mean), p = signif(perm_p, 2), tvd_pct = round(tvd_pct))])
cat("\n== different-age pairs, for scale: JSD range by level ==\n")
print(P[same_age == FALSE, .(min = r3(min(jsd_bits)), median = r3(median(jsd_bits)), max = r3(max(jsd_bits))), by = level])
