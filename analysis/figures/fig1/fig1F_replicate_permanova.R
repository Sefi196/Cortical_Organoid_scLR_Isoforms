#!/usr/bin/env Rscript
# =============================================================================
# Are organoids of the same age more alike in cell-type composition than organoids of different ages? (2026-12-15).
# "Significantly similar" cannot be tested directly (a test can only reject sameness), so the test is: does age group the organoids?
# Exact PERMANOVA on the 8 x 8 Jensen-Shannon divergence matrix (distance d = sqrt(JSD), a metric; d^2 = JSD): pseudo-F for the true
# age labels vs every assignment of the 8 organoids to groups of 2, 3 and 3 (560 labelings = 280 distinct partitions, so the smallest
# possible P is 2/560 = 0.0036). R2 = share of the total compositional variation explained by age.
# NOT a per-pair "similarity" test: the per-pair test against cell-sampling noise (fig1E_replicate_jsd_pairs.csv perm_p) finds 6 of 7
# replicate pairs DIFFERENT from sampling noise - replicates are not identical, their differences are small next to the age differences.
# Input: fig1E_replicate_jsd_pairs.csv (fig1E_replicate_composition_stats.R). Output: fig1F_replicate_permanova.csv (one row per level:
# the 22 cell types, and the 9 broad groups). Run from the project root (seconds).
# =============================================================================
suppressPackageStartupMessages(library(data.table))
ROOT <- getwd(); D <- file.path(ROOT, "analysis/figures/fig1")
P <- fread(file.path(D, "fig1E_replicate_jsd_pairs.csv"))
ORG <- c("1A", "1B", "3A", "3B", "3C", "6A", "6B", "6C"); AGE <- substr(ORG, 1, 1); N <- length(ORG)

labelings <- list()                                                        # all assignments to groups of sizes 2 (1 m), 3 (3 m), 3 (6 m)
for (c1 in combn(N, 2, simplify = FALSE)) for (c3 in combn(setdiff(seq_len(N), c1), 3, simplify = FALSE)) {
  g <- rep("6", N); g[c1] <- "1"; g[c3] <- "3"; labelings[[length(labelings) + 1]] <- g }
stopifnot(length(labelings) == 560)

res <- rbindlist(lapply(c("celltype", "broad"), function(lv) {
  x <- P[level == lv]; stopifnot(nrow(x) == choose(N, 2))
  D2 <- matrix(0, N, N, dimnames = list(ORG, ORG))
  for (k in seq_len(nrow(x))) D2[x$a[k], x$b[k]] <- D2[x$b[k], x$a[k]] <- x$jsd_bits[k]
  sst <- sum(D2[upper.tri(D2)]) / N
  ssw <- function(g) sum(sapply(split(seq_len(N), g), function(i) sum(D2[i, i][upper.tri(D2[i, i])]) / length(i)))
  pf <- function(g) { w <- ssw(g); a <- length(unique(g)); ((sst - w) / (a - 1)) / (w / (N - a)) }
  f_obs <- pf(AGE); f_all <- sapply(labelings, pf)
  same <- x[same_age == TRUE]; diff <- x[same_age == FALSE]
  data.table(level = lv, r2_age = 1 - ssw(AGE) / sst, pseudo_F = f_obs, n_labelings = length(f_all),
             n_as_extreme = sum(f_all >= f_obs - 1e-12), p_exact = mean(f_all >= f_obs - 1e-12),
             jsd_same_min = min(same$jsd_bits), jsd_same_max = max(same$jsd_bits),
             jsd_diff_min = min(diff$jsd_bits), jsd_diff_max = max(diff$jsd_bits),
             jsd_1m = paste(round(same[age_a == "1 month", jsd_bits], 3), collapse = ";"),
             jsd_3m = paste(round(same[age_a == "3 months", jsd_bits], 3), collapse = ";"),
             jsd_6m = paste(round(same[age_a == "6 months", jsd_bits], 3), collapse = ";"),
             replicate_pairs_different_from_sampling_noise = sprintf("%d of %d (perm_p < 0.05)", sum(same$perm_p < 0.05), nrow(same)))
}))
fwrite(res, file.path(D, "fig1F_replicate_permanova.csv"))
print(res[, .(level, r2_age = round(r2_age, 3), pseudo_F = round(pseudo_F, 1), p_exact = round(p_exact, 4), n_as_extreme, jsd_same_max, jsd_diff_min)])
