#!/usr/bin/env Rscript
# =============================================================================
# rw38c - genetic-evidence weights for the risk isoforms, for weighted scDRS (rw38_scdrs.py WEIGHTED=1) (2026-10-28). scDRS
# normally weights genes by their MAGMA z-score; here each risk isoform is weighted by the strength
# of its own genetic association for that disorder, from our source database
# (data/iso_risk/Splicing_Isoform_Database_16-3-26.xlsx, CI_Adult_ and CI_Dev_Isoform_Summary, matched by base ENST):
#   weight = max |Z| over that disorder's isoTWAS / transcript-TWAS rows; else the z-equivalent of the smallest SMR / MR / other
#            P_Value (qnorm(P/2, lower = FALSE)); else (colocalisation-only: PP4/CLPP have no z) the median weight of the list
#   capped at 10, so one locus (e.g. the extended MHC for SCZ) cannot dominate the score
# Input: output/risk_where_expressed/scdrs/input/gene_sets.tsv (complete lists, rw38a); output: .../gene_sets_weighted.tsv (DIS only).
# Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
ROOT <- getwd(); IN <- file.path(ROOT, "output/risk_where_expressed/scdrs/input")
DB <- file.path(ROOT, "data/iso_risk/Splicing_Isoform_Database_16-3-26.xlsx")
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD"); CAP <- 10
rd <- function(s) suppressWarnings(suppressMessages(as.data.table(read_excel(DB, s, guess_max = 1e5))))
ci <- rbind(rd("CI_Adult_Isoform_Summary"), rd("CI_Dev_Isoform_Summary"), fill = TRUE)
ci[, `:=`(tx = sub("\\..*", "", Transcript_ID), P_Value = suppressWarnings(as.numeric(P_Value)), Z_Score = suppressWarnings(as.numeric(Z_Score)))]
ev <- ci[Disease_Trait %in% DIS, .(z_max = suppressWarnings(max(abs(Z_Score), na.rm = TRUE)),
                                   p_min = suppressWarnings(min(P_Value[P_Value > 0], na.rm = TRUE))), by = .(set = Disease_Trait, tx)]
ev[is.infinite(z_max), z_max := NA]; ev[is.infinite(p_min), p_min := NA]

gs <- fread(file.path(IN, "gene_sets.tsv"))[set %in% DIS]
gs[, tx := sub("\\..*", "", sub("-.*", "", feature))]
gs <- merge(gs, ev, by = c("set", "tx"), all.x = TRUE)
gs[, `:=`(weight = fcase(!is.na(z_max), z_max, !is.na(p_min), qnorm(p_min / 2, lower.tail = FALSE), default = NA_real_),
          source = fcase(!is.na(z_max), "Z", !is.na(p_min), "P", default = "median (colocalisation only / not in database)"))]
gs[, weight := fifelse(is.na(weight), median(weight, na.rm = TRUE), weight), by = set]
gs[, weight := pmin(weight, CAP)]
fwrite(gs[, .(set, feature, weight, source)], file.path(IN, "gene_sets_weighted.tsv"), sep = "\t")
print(gs[, .(n = .N, from_Z = sum(source == "Z"), from_P = sum(source == "P"), median_filled = sum(grepl("median", source)),
             w_median = round(median(weight), 2), w_q90 = round(quantile(weight, 0.9), 2), capped = sum(weight == CAP)), by = set])
cat("wrote", file.path(IN, "gene_sets_weighted.tsv"), "\n")
