#!/usr/bin/env Rscript
# br01 - numbers for the Fig 4 bridge paragraph.
#   Every Fig 4 isoform (32,115; fig4_specificity_groups_annotated.csv) gets ONE sister class from Fig 3 (49a pairs, any lineage):
#   divergent (in a 42a divergent pair) > different module > same module only > no dynamic sister. Per class: n, % right tail
#   (lineage-specific), % left tail (constitutive); share of each tail; logistic OR for right tail, divergent vs every other
#   isoform, adjusted for isoforms per gene, mean expression and detection (as bridge_divergent_sisters_right_tail.R).
# Output: br01_sister_class_by_tail.csv (this folder); printed summary.
suppressPackageStartupMessages(library(data.table))
ROOT <- "."
SIS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis/exploration/sister_isoforms")
OUT <- file.path(ROOT, "analysis/figures/fig4/updated/bridge")
f4 <- fread(file.path(ROOT, "analysis/figures/fig4/updated/fig4_specificity_groups_annotated.csv"))
f4[, `:=`(right = grepl("right tail", specificity_group), left = grepl("left tail", specificity_group))]
p49 <- fread(file.path(SIS, "49a_pair_structure_all_pairs.csv"))
idc <- c("t1", "t2")                                                             # the two sisters' transcript ids
long <- rbind(p49[, .(tx = get(idc[1]), pair_type, divergent)], p49[, .(tx = get(idc[2]), pair_type, divergent)])
cls <- long[, .(cls = fifelse(any(divergent), "divergent", fifelse(any(pair_type == "different-module"), "different module", "same module only"))), by = tx]
f4[cls, on = .(transcript_id = tx), sister_class := i.cls]
f4[is.na(sister_class), sister_class := "no dynamic sister"]
LEV <- c("divergent", "different module", "same module only", "no dynamic sister")
res <- f4[, .(n = .N, pct_of_all = 100 * .N / nrow(f4), pct_right = 100 * mean(right), pct_left = 100 * mean(left),
              n_right = sum(right), n_left = sum(left)), by = sister_class][order(match(sister_class, LEV))]
res[, `:=`(share_of_right_tail = 100 * n_right / sum(n_right), share_of_left_tail = 100 * n_left / sum(n_left))]
m <- glm(right ~ I(sister_class == "divergent") + log(n_isoforms_in_gene) + log1p(mean_expression) + pct_detecting, binomial, data = f4)
s <- coef(summary(m))[2, ]
res[, `:=`(adj_OR_divergent_vs_all_other = exp(s[1]), adj_OR_lo = exp(s[1] - 1.96 * s[2]), adj_OR_hi = exp(s[1] + 1.96 * s[2]), adj_p = s[4])]
fwrite(res, file.path(OUT, "br01_sister_class_by_tail.csv"))
print(res, digits = 3)
cat(sprintf("divergent isoforms: %d (%.1f%% of tested) -> %.1f%% of the right tail; adjusted OR %.2f (%.2f-%.2f), P %.1e\n",
            res[sister_class == "divergent", n], res[sister_class == "divergent", pct_of_all], res[sister_class == "divergent", share_of_right_tail],
            exp(s[1]), exp(s[1] - 1.96 * s[2]), exp(s[1] + 1.96 * s[2]), s[4]))
