#!/usr/bin/env Rscript
# =============================================================================
# rw54 - risk direction of every risk isoform (2026-10-29). rw28's rules, extended from the 62 switches to every risk
# isoform of each disorder (All tabs, matched by base ENST, in that disorder's rows only):
#   signed genetic rows  isoTWAS Z (Bhattacharya 2023 adult + developmental; Wen 2024 developmental), transcript TWAS Z (Walker 2019),
#                        SMR b_SMR (Akula 2021, Goes 2025), MR IVW estimate (Pan 2023). Sign > 0 = alleles that raise the isoform raise
#                        risk ("higher expression, higher risk"); < 0 = "lower expression, higher risk". COLOC / eCAVIAR / FOCUS PIP have no
#                        sign and are not used; Mikkelsen 2025 txQTL beta is not aligned to the risk allele and is not used.
#   call                 "up" / "down" when every signed row agrees, "mixed" otherwise, NA when the isoform has no signed row
#   z_lead               the Z of largest |Z| (Z rows only), with its sign
# Output: output/risk_where_expressed/rw54_risk_isoform_direction.csv (one row per disorder x risk isoform), and the direction of the
#         rw53 example candidates in the console. Run from the project root (~1 min, mostly reading the xlsx).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
ROOT <- getwd(); OUT <- file.path(ROOT, "output/risk_where_expressed")
# 2026-12-10 (Fig 5 rebuild): database + lists read through code/risk_sources.R = WITHOUT Walker 2019; RISK_KEEP_WALKER=1 = the
# earlier output (kept as rw54_risk_isoform_direction_withWalker.csv)
source(file.path(ROOT, "code/risk_sources.R"))
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD")
rd <- function(s) read_risk_db(s)

ci <- rbind(rd("CI_Adult_Isoform_Summary")[, stage := "Adult"], rd("CI_Dev_Isoform_Summary")[, stage := "Dev"], fill = TRUE)
ci[, `:=`(tx = sub("\\..*", "", Transcript_ID), Beta = suppressWarnings(as.numeric(Beta)), Z_Score = suppressWarnings(as.numeric(Z_Score)))]
ci[, value := fcase(!is.na(Z_Score), Z_Score, Analysis_Method %in% c("SMR", "MR (IVW)") & !is.na(Beta), Beta, default = NA_real_)]
ci[, stat := fcase(!is.na(Z_Score), "Z", Analysis_Method == "SMR", "b_SMR", Analysis_Method == "MR (IVW)", "IVW beta", default = NA_character_)]
gen <- unique(ci[!is.na(value) & Disease_Trait %in% DIS, .(disorder = Disease_Trait, tx, stage, Paper, Analysis_Method, stat, value)])

rk <- rbindlist(lapply(DIS, function(d) unique(data.table(disorder = d, tx = sub("\\..*", "", read_risk_tab(paste0(d, "_All"))$Transcript_ID)))))
call <- function(s) if (!length(s)) NA_character_ else if (all(s > 0)) "up" else if (all(s < 0)) "down" else "mixed"
D <- merge(rk, gen, by = c("disorder", "tx"), all.x = TRUE)[, .(
  call = call(sign(value[!is.na(value)])), n_signed = sum(!is.na(value)), n_up = sum(value > 0, na.rm = TRUE),
  z_lead = { zz <- value[stat %in% "Z"]; if (length(zz)) zz[which.max(abs(zz))] else NA_real_ },
  sources = paste(unique(na.omit(paste0(Paper, " ", Analysis_Method, " (", stage, ")")[!is.na(value)])), collapse = "; ")), by = .(disorder, tx)]
D[sources == "", sources := NA_character_]
fwrite(D, file.path(OUT, "rw54_risk_isoform_direction.csv"))
cat("risk isoforms by direction call:\n")
print(dcast(D[, .N, by = .(disorder, call = fifelse(is.na(call), "unsigned", call))], disorder ~ call, value.var = "N", fill = 0)[match(DIS, disorder)])

cand <- fread(file.path(OUT, "rw53_example_candidates.csv"))[, tx := sub("\\..*", "", sub("-.*", "", feature))]
cand <- merge(cand, D, by = c("disorder", "tx"), all.x = TRUE)
cat("\nexample candidates with direction:\n")
print(cand[order(match(disorder, DIS), -gap), .(disorder, feature, peak, gap = round(gap, 1), cpm_peak, call, n_signed, n_up, z_lead = round(z_lead, 2))])
kp <- D[tx == "ENST00000330459"]; cat("\nKPNA2-201 (ASD example):\n"); print(kp)
