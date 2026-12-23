#!/usr/bin/env Rscript
# =============================================================================
# rw61 - supplementary table of the risk isoforms that drive each disorder's scDRS cell-type lean (Fig 5). Reads rw60
# (rw60_top_contributors.csv = top 50 per disorder, rw60_few_drivers.csv = drop-top-k and gene-half tests) and annotates each isoform
# from GENCODE v47 (transcript name, biotype, Ensembl canonical tag, locus) plus its atlas mean CPM (rw22 cache) and its genetic-
# evidence weight (rw38c).
# Outputs (output/sups/): Supplementary_Table_Fig5_risk_isoform_drivers.{csv,tsv}, ..._drop_test.{csv,tsv}, ..._README.txt.
# Run from the project root (~1 min, mostly the GTF scan).
# =============================================================================
suppressPackageStartupMessages(library(data.table))
RW <- "output/risk_where_expressed"; OUT <- "output/sups"
GTF <- "data/ref_files/gencode.v47.annotation.gtf"
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD")
top <- fread(file.path(RW, "rw60_top_contributors.csv"))
res <- fread(file.path(RW, "rw60_few_drivers.csv"))
stopifnot(setequal(unique(top$set), DIS), top[, .N, by = set][, all(N == 50)])
top[, enst := sub("\\..*$", "", feature)]

ids <- tempfile(); writeLines(unique(top$enst), ids)
awk <- paste0("awk -F'\\t' 'NR==FNR{ids[$1]=1; next} $3==\"transcript\"{match($9,/transcript_id \"ENST[0-9]+/); ",
              "id=substr($9,RSTART+15,RLENGTH-15); if(id in ids){bt=$9; sub(/.*transcript_type \"/,\"\",bt); sub(/\".*/,\"\",bt); ",
              "nm=$9; sub(/.*transcript_name \"/,\"\",nm); sub(/\".*/,\"\",nm); can=($9 ~ /Ensembl_canonical/)?\"yes\":\"no\"; ",
              "print id\"\\t\"nm\"\\t\"bt\"\\t\"can\"\\t\"$1\"\\t\"$4\"\\t\"$7}}' ", ids, " ", GTF)
ann <- fread(cmd = awk, header = FALSE, col.names = c("enst", "transcript_name", "transcript_biotype", "ensembl_canonical", "chr", "start", "strand"))
stopifnot(!anyDuplicated(ann$enst))
cpm <- fread(file.path(RW, "rw22_atlas_isoform_expression.csv.gz"))
top3 <- unique(res[test == "full", .(set, top3_celltypes = top3)])

t <- merge(top, ann, by = "enst", all.x = TRUE)[cpm, on = "feature", atlas_mean_cpm := i.cpm][top3, on = "set"]
setorder(t, set, rank)
t[, cumulative_share := cumsum(share_of_positive), by = set]
t <- t[, .(disorder = set, rank, transcript_id = sub("-.*$", "", feature), transcript_name, gene, transcript_biotype, ensembl_canonical,
           locus = sprintf("%s:%s (%s)", chr, format(start, big.mark = ",", trim = TRUE), strand), atlas_mean_cpm = round(atlas_mean_cpm, 1),
           genetic_weight = round(weight, 2), share_of_lean_pct = round(100 * share_of_positive, 2),
           cumulative_share_pct = round(100 * cumulative_share, 1), top3_celltypes)]
t[, disorder := factor(disorder, DIS)]; setorder(t, disorder, rank)
stopifnot(!anyNA(t$transcript_name), !anyNA(t$atlas_mean_cpm))

d <- res[test != "gene_half", .(disorder = set, test = fifelse(test == "full", "all risk isoforms", sprintf("top %d removed", as.integer(k))),
                                 isoforms_scored = n_isoforms - fifelse(test == "full", 0L, as.integer(k)), top3_celltypes = top3,
                                 mean_z_top3 = round(top3_z, 2), r_with_full_profile = round(r_full, 2), top_celltype_after = top_celltype,
                                 share_removed_pct = round(100 * share_top_k, 1))]
h <- res[test == "gene_half", .(test = "random gene halves (5 splits)", r_between_halves_median = round(median(unique(r_halves)), 2),
                                mean_z_top3_median = round(median(top3_z), 2), mean_z_top3_min = round(min(top3_z), 2)), by = .(disorder = set)]
d <- rbind(d, h, fill = TRUE)
d[, disorder := factor(disorder, DIS)]; setorder(d, disorder)

f1 <- file.path(OUT, "Supplementary_Table_Fig5_risk_isoform_drivers"); f2 <- paste0(f1, "_drop_test")
fwrite(t, paste0(f1, ".csv")); fwrite(t, paste0(f1, ".tsv"), sep = "\t")
fwrite(d, paste0(f2, ".csv")); fwrite(d, paste0(f2, ".tsv"), sep = "\t")
writeLines(c(
  "Supplementary Table (Fig. 5): risk isoforms that drive each disorder's scDRS cell-type lean",
  "",
  "Supplementary_Table_Fig5_risk_isoform_drivers: the 50 risk isoforms contributing most to each disorder's lean (5 disorders x 50 rows).",
  "  The scDRS cell score is a weighted sum over the disorder's risk isoforms. An isoform's contribution = its scDRS weight (genetic-evidence",
  "  weight x 1/sqrt(technical variance)) x (mean covariate-corrected expression in the disorder's three highest-scoring cell types - mean in",
  "  all other cells). share_of_lean_pct = contribution / sum of all positive contributions; cumulative_share_pct = running total by rank.",
  "  Columns: disorder, rank, transcript_id (GENCODE v47), transcript_name, gene (atlas label), transcript_biotype, ensembl_canonical, locus",
  "  (chr:transcript start (strand)), atlas_mean_cpm, genetic_weight (rw38c: max |Z| of isoTWAS / transcript-TWAS rows, else the z of the
  smallest SMR / MR P, else the list median; capped at 10),",
  "  share_of_lean_pct, cumulative_share_pct, top3_celltypes.",
  "",
  "Supplementary_Table_Fig5_risk_isoform_drivers_drop_test: the lean rescored after removing the top 10 or top 50 contributors, and in",
  "  random halves of each disorder's risk genes (all risk isoforms of a gene kept together). mean_z_top3 = mean scDRS group z (q95 test",
  "  against 200 mean/variance-matched control sets) of the three cell types; r_with_full_profile = Pearson r over the 17 cell types;",
  "  share_removed_pct = share of the lean carried by the removed isoforms.",
  "",
  "Built by analysis/iso_enrichment/risk_where_expressed/rw61_driver_table.R from rw60_few_drivers.py outputs."),
  paste0(f1, "_README.txt"))
print(d)
print(t[rank <= 5, .(disorder, rank, transcript_name, transcript_biotype, ensembl_canonical, share_of_lean_pct, cumulative_share_pct)])
cat("canonical among top 10:", t[rank <= 10, sprintf("%d/%d", sum(ensembl_canonical == "yes"), .N)], "\n")
