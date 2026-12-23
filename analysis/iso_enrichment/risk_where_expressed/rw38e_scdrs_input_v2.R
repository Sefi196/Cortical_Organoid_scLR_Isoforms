#!/usr/bin/env Rscript
# =============================================================================
# rw38e - scDRS input for the Fig 5 rebuild (2026-12-10).
# Same data and rules as rw38a (lists) + rw38c (weights), with two changes:
#   1. risk lists and weights read through code/risk_sources.R = WITHOUT Walker 2019 (only the SCZ list changes: 45 SCZ_All rows rest on
#      Walker alone and drop out; Walker Z rows no longer set any weight)
#   2. obs.csv gains broad_group = the 9 revised broad cell types of code/broad_celltype_groups.R ("Other" = subcortical progenitors,
#      Cajal-Retzius, cortical hem, neural crest, unknown)
# The count matrix is unchanged, so x / i / p / features are symlinks to output/risk_where_expressed/scdrs/input (rw38a).
# Writes output/risk_where_expressed/scdrs_v2/input/{obs.csv, gene_sets.tsv, gene_sets_weighted.tsv} and prints, per disorder, how the
# weighted list differs from the old one (BD/MDD/ASD/ADHD must be identical: their old scores are then regrouped, not recomputed).
# Run from the project root (~1 min), then rw38_scdrs.py with SCDRS_DIR=output/risk_where_expressed/scdrs_v2 (see its header).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
ROOT <- getwd(); source(file.path(ROOT, "code/risk_sources.R")); source(file.path(ROOT, "code/broad_celltype_groups.R"))
OLD <- file.path(ROOT, "output/risk_where_expressed/scdrs/input"); NEW <- file.path(ROOT, "output/risk_where_expressed/scdrs_v2/input")
dir.create(NEW, recursive = TRUE, showWarnings = FALSE)
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD"); CAP <- 10
base_enst <- function(x) sub("^((ENST)\\d+)(?:\\.[0-9]+)?(?:[-_].*)?$", "\\1", x, perl = TRUE)

for (f in c("x.float64", "i.int32", "p.float64", "features.txt")) {
  if (!file.exists(file.path(NEW, f))) file.symlink(file.path(OLD, f), file.path(NEW, f))
}
obs <- fread(file.path(OLD, "obs.csv"))                                   # rw38a + rw38d (urd_segment, urd_pseudotime)
obs[, broad_group := broad_group(celltype)]
fwrite(obs, file.path(NEW, "obs.csv"))
print(obs[, .N, keyby = broad_group])

features <- readLines(file.path(NEW, "features.txt")); features <- features[nzchar(features)]
fb <- base_enst(features)
sets <- rbindlist(lapply(DIS, function(d) data.table(set = d, feature = features[fb %in% base_enst(read_risk_tab(paste0(d, "_All"))$Transcript_ID)])))
old_sets <- fread(file.path(OLD, "gene_sets.tsv"))
sets <- rbind(sets, old_sets[set == "SFARI"])                              # SFARI control unchanged
fwrite(sets, file.path(NEW, "gene_sets.tsv"), sep = "\t")

# weights = rw38c rule: max |Z| over the disorder's isoTWAS / transcript-TWAS rows; else z-equivalent of the smallest P; else the median
ci <- rbind(read_risk_db("CI_Adult_Isoform_Summary"), read_risk_db("CI_Dev_Isoform_Summary"), fill = TRUE)
ci[, `:=`(tx = sub("\\..*", "", Transcript_ID), P_Value = suppressWarnings(as.numeric(P_Value)), Z_Score = suppressWarnings(as.numeric(Z_Score)))]
ev <- ci[Disease_Trait %in% DIS, .(z_max = suppressWarnings(max(abs(Z_Score), na.rm = TRUE)),
                                   p_min = suppressWarnings(min(P_Value[P_Value > 0], na.rm = TRUE))), by = .(set = Disease_Trait, tx)]
ev[is.infinite(z_max), z_max := NA]; ev[is.infinite(p_min), p_min := NA]
gs <- sets[set %in% DIS][, tx := sub("\\..*", "", sub("-.*", "", feature))]
gs <- merge(gs, ev, by = c("set", "tx"), all.x = TRUE)
gs[, `:=`(weight = fcase(!is.na(z_max), z_max, !is.na(p_min), qnorm(p_min / 2, lower.tail = FALSE), default = NA_real_),
          source = fcase(!is.na(z_max), "Z", !is.na(p_min), "P", default = "median (colocalisation only / not in database)"))]
gs[, weight := fifelse(is.na(weight), median(weight, na.rm = TRUE), weight), by = set]
gs[, weight := pmin(weight, CAP)]
fwrite(gs[, .(set, feature, weight, source)], file.path(NEW, "gene_sets_weighted.tsv"), sep = "\t")

ow <- fread(file.path(OLD, "gene_sets_weighted.tsv"))
cmp <- merge(ow[, .(set, feature, w_old = weight)], gs[, .(set, feature, w_new = weight)], by = c("set", "feature"), all = TRUE)
summ <- cmp[, .(n_old = sum(!is.na(w_old)), n_new = sum(!is.na(w_new)), dropped = sum(is.na(w_new)), added = sum(is.na(w_old)),
                weight_changed = sum(!is.na(w_old) & !is.na(w_new) & abs(w_old - w_new) > 1e-9)), keyby = set]
print(summ)
stopifnot(all(summ[set != "SCZ", dropped + added + weight_changed] == 0))   # only SCZ may change
fwrite(cmp[set == "SCZ" & (is.na(w_new) | is.na(w_old) | abs(w_old - w_new) > 1e-9)], file.path(NEW, "scz_weight_changes_vs_rw38c.csv"))
cat("wrote", NEW, "\n")
