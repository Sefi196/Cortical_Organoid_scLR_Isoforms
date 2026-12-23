#!/usr/bin/env Rscript
# =============================================================================
# Reads per cell for the 9,613 final cells (2026-12-10). The manuscript's "median depth of ~70,000 reads per cell" was Table S1's
# pass_reads_per_final_cell = ALL pass reads / final cells (665,191,188 / 9,613 = 69,197): a mean that includes the ~42% of reads with no
# cell barcode and the reads of barcodes removed by QC. Here reads are counted per FINAL cell.
#
# Source: the FLAMES v2 genome BAMs hold every barcode-matched read (before UMI deduplication); the read name starts with the corrected
# barcode (BARCODE_UMI#readid_strand). The full BAMs are 33-57 GB each (inside flames_output.tar), so we use the fixed-seed 1% random
# subsample of primary, mapped alignments made for the coverage QC (analysis/qc/coverage_qc/run_coverage_qc.sh: samtools view -F 0x904
# --subsample 0.01 --subsample-seed 1441; output/qc_coverage/subsampled_flamesv2/org_<s>_genome_sub.bam) and multiply by 100.
# Per-cell estimates carry ~5-7% sampling noise (Poisson, ~200-600 subsampled reads per cell); medians and totals are precise to ~1%.
# Counts are MAPPED barcode-matched reads (unmapped reads are not in the subsample).
# Outputs (output/qc/reads_per_cell/): rpc_reads_per_cell.csv (per final cell: est_reads, umis = gene-level UMIs per cell, mitochondrial genes included, from the
# metadata where available), rpc_reads_per_cell_summary.csv (per organoid + total). Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table) })
ROOT <- getwd(); OUT <- file.path(ROOT, "output/qc/reads_per_cell"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SAMTOOLS <- "samtools"; SUB <- file.path(ROOT, "output/qc_coverage/subsampled_flamesv2"); FRAC <- 0.01
cells <- fread(file.path(ROOT, "analysis/figures/figS1/s1_per_cell_metrics.csv"))   # the 9,613 final cells (no-MT object)
cells[, `:=`(org = sub("^org_", "", sample), barcode = sub(".*_", "", cell))]
stopifnot(nrow(cells) == 9613, all(nchar(cells$barcode) == 16), !anyDuplicated(cells[, paste(org, barcode)]))

# ---- 1% subsample counts per barcode ----
sub_counts <- rbindlist(lapply(sort(unique(cells$org)), function(o) {
  bam <- file.path(SUB, sprintf("org_%s_genome_sub.bam", o)); stopifnot(file.exists(bam))
  x <- fread(cmd = sprintf("%s view %s | cut -f1 | cut -d_ -f1 | sort | uniq -c", SAMTOOLS, shQuote(bam)), header = FALSE,
             col.names = c("n_sub", "barcode"))
  x[, org := o]; cat(sprintf("%s: %s subsampled reads, %s barcodes\n", o, format(sum(x$n_sub), big.mark = ","), nrow(x))); x
}))
tot_sub <- sub_counts[, .(sub_reads_all_barcodes = sum(n_sub)), by = org]
d <- merge(cells[, .(cell, org, celltype, barcode, umis = rna_umi, genes, iso_counts = iso_umi, isoforms)],
           sub_counts, by = c("org", "barcode"), all.x = TRUE)
d[is.na(n_sub), n_sub := 0L][, est_reads := n_sub / FRAC]
cat(sprintf("final cells with 0 subsampled reads: %d\n", d[n_sub == 0, .N]))
fwrite(d[, .(cell, org, celltype, barcode, sub_reads = n_sub, est_reads, umis, genes, iso_counts, isoforms)],
       file.path(OUT, "rpc_reads_per_cell.csv"))

# ---- summary per organoid ----
t1 <- fread(file.path(ROOT, "output/sups/Supplementary_Table_1_sample_QC_sequencing_summary.csv"))[sample_id != "TOTAL"]
t1[, org := sub("^org_", "", sample_id)]
S <- d[, .(cells = .N, median_reads_per_cell = median(est_reads), mean_reads_per_cell = mean(est_reads),
           reads_in_final_cells = sum(est_reads), median_umis_per_cell = median(umis)), by = org]
S <- merge(S, tot_sub[, .(org, mapped_matched_reads_all_barcodes = sub_reads_all_barcodes / FRAC)], by = "org")
S <- merge(S, t1[, .(org, pass_reads = total_pass_reads_input)], by = "org")
S[, pct_pass_reads_in_final_cells := 100 * reads_in_final_cells / pass_reads]
tot <- data.table(org = "TOTAL", cells = nrow(d), median_reads_per_cell = median(d$est_reads), mean_reads_per_cell = mean(d$est_reads),
                  reads_in_final_cells = sum(d$est_reads), median_umis_per_cell = median(d$umis),
                  mapped_matched_reads_all_barcodes = sum(S$mapped_matched_reads_all_barcodes), pass_reads = sum(S$pass_reads))
tot[, pct_pass_reads_in_final_cells := 100 * reads_in_final_cells / pass_reads]
S <- rbind(S, tot)
fwrite(S, file.path(OUT, "rpc_reads_per_cell_summary.csv"))
print(S[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 1) else v)])
