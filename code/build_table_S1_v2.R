#!/usr/bin/env Rscript
# =============================================================================
# Table S1 v2 (2026-12-10; reads per cell vs UMIs per cell).
# Replaces the column set of code/build_supplementary_table1_sample_qc.R, whose "median_reads_per_cell_*" columns were really median
# UMI counts (Seurat nCount_RNA) and whose pass_reads_per_final_cell (all pass reads / final cells, 69,197) was quoted in the text as a
# "median depth of ~70,000 reads per cell". Mitochondrial genes are included in the QC metrics.
# Inputs (no heavy objects are read):
#   output/sups/Supplementary_Table_1_sample_QC_sequencing_summary.csv   BLAZE summary.txt + QC summary_metrics_df, parsed by the old builder
#   output/qc/reads_per_cell/rpc_reads_per_cell.csv                      reads per final cell (analysis/qc/reads_per_cell/rpc01_reads_per_cell.R)
#   analysis/figures/figS1/s1_per_cell_metrics.csv                       UMIs, genes, isoforms per final cell
# Outputs (output/sups/): Table_S1_sample_QC_sequencing.csv + Table_S1_README.txt. Run from the project root (seconds).
# =============================================================================
suppressPackageStartupMessages({ library(data.table) })
ROOT <- getwd(); OUT <- file.path(ROOT, "output/sups")
old <- fread(file.path(OUT, "Supplementary_Table_1_sample_QC_sequencing_summary.csv"))[sample_id != "TOTAL"]
rpc <- fread(file.path(ROOT, "output/qc/reads_per_cell/rpc_reads_per_cell.csv"))
pc  <- fread(file.path(ROOT, "analysis/figures/figS1/s1_per_cell_metrics.csv"))[, org := sub("^org_", "", sample)]
old[, org := sub("^org_", "", sample_id)]
stopifnot(nrow(old) == 8, nrow(rpc) == 9613, nrow(pc) == 9613, setequal(rpc$cell, pc$cell))
stopifnot(all(old[, cells_after_QC] == pc[, .N, by = org][match(old$org, org), N]))

final <- merge(rpc[, .(cell, org, reads = est_reads)], pc[, .(cell, umis = rna_umi, genes, isoforms)], by = "cell")
fin <- final[, .(median_reads_per_cell = median(reads), median_UMIs_per_cell = median(umis), median_genes_per_cell = median(genes),
                 median_isoforms_per_cell = median(isoforms), reads_in_final_cells = sum(reads)), by = org]
# the QC medians after doublet removal must equal the per-cell medians (same cells, same nCount/nFeature) -> guards the join
chk <- merge(old[, .(org, u = median_reads_per_cell_after_QC, g = median_features_per_cell_after_QC)], fin, by = "org")
stopifnot(all(abs(chk$u - chk$median_UMIs_per_cell) < 1), all(abs(chk$g - chk$median_genes_per_cell) < 1))

# Sequencing saturation per organoid: BLAZE prints it only in the title of its saturation curve
# (data/blaze_outs/org_<s>/org_<s>_saturation_curve.png, "Saturation = x%"); read off the 8 plots 2026-12-10.
SAT <- c("1A" = 36.97, "1B" = 42.99, "3A" = 34.07, "3B" = 33.73, "3C" = 18.21, "6A" = 45.91, "6B" = 40.48, "6C" = 31.69)
t <- merge(old, fin, by = "org")[order(org)]
stopifnot(setequal(names(SAT), t$org))
T1 <- t[, .(
  organoid = org, age = sub("_month", "", timepoint), replicate,
  pass_reads = total_pass_reads_input,
  reads_with_barcode_structure = blaze_unambiguous_polyT_adapter_reads,
  pct_reads_with_barcode_structure = round(100 * blaze_unambiguous_polyT_adapter_reads / total_pass_reads_input, 1),
  barcodes_called_by_BLAZE = blaze_identified_cells,
  reads_in_called_barcodes = blaze_reads_in_cells,
  pct_reads_in_called_barcodes = round(100 * blaze_reads_in_cells / total_pass_reads_input, 1),
  sequencing_saturation_pct = round(SAT[org], 1),
  cells_removed_by_QC = cells_removed_by_QC, doublets_removed = doublets_removed, final_cells = cells_after_QC,
  pct_cells_retained = round(100 * cells_after_QC / cells_before_QC, 1),
  median_reads_per_cell = round(median_reads_per_cell, -2),
  pct_pass_reads_in_final_cells = round(100 * reads_in_final_cells / total_pass_reads_input, 1),
  median_UMIs_per_cell = median_UMIs_per_cell, median_genes_per_cell = median_genes_per_cell,
  median_isoforms_per_cell = round(median_isoforms_per_cell),
  median_pct_MT = round(median_percent_MT_after_QC, 2),
  median_UMIs_per_cell_before_QC = median_reads_per_cell_before_QC, median_genes_per_cell_before_QC = median_features_per_cell_before_QC,
  median_pct_MT_before_QC = round(median_percent_MT_before_QC, 2))]
T1[, age := paste(age, ifelse(age == "1", "month", "months"))]
tot <- T1[, c(list(organoid = "All", age = "All", replicate = ""),
              lapply(.SD, sum)), .SDcols = c("pass_reads", "reads_with_barcode_structure", "barcodes_called_by_BLAZE",
                                             "reads_in_called_barcodes", "cells_removed_by_QC", "doublets_removed", "final_cells")]
tot[, `:=`(pct_reads_with_barcode_structure = round(100 * reads_with_barcode_structure / pass_reads, 1),
           pct_reads_in_called_barcodes = round(100 * reads_in_called_barcodes / pass_reads, 1),
           sequencing_saturation_pct = NA_real_,
           pct_cells_retained = round(100 * final_cells / sum(old$cells_before_QC), 1),
           median_reads_per_cell = round(median(final$reads), -2),                     # medians over ALL 9,613 final cells
           pct_pass_reads_in_final_cells = round(100 * sum(final$reads) / pass_reads, 1),
           median_UMIs_per_cell = median(final$umis), median_genes_per_cell = median(final$genes),
           median_isoforms_per_cell = round(median(final$isoforms)), median_pct_MT = NA_real_,
           median_UMIs_per_cell_before_QC = NA_real_, median_genes_per_cell_before_QC = NA_real_, median_pct_MT_before_QC = NA_real_)]
T1 <- rbind(T1, tot[, names(T1), with = FALSE])
fwrite(T1, file.path(OUT, "Table_S1A_sample_QC_sequencing.csv"))   # part A of Table S1 (2026-12-15; B = depth comparison)

writeLines(c(
"Table S1 | Sequencing (A: Table_S1A_sample_QC_sequencing.csv, per organoid; B: Table_S1B_long_read_sc_depth_comparison.csv, per-cell depth",
"compared with published long-read single-cell studies of the brain - notes and footnotes are inside that file).",
"",
"Table S1A | Sequencing and quality control per organoid",
"",
"One row per organoid (8) and a final row for all organoids together. Columns are in the order of the pipeline: reads -> cell barcodes -> cell QC -> final cells.",
"",
"SAMPLE",
"  organoid, age, replicate   Organoid (1A-6C), age at collection, replicate letter.",
"",
"READS (BLAZE barcode detection, summary.txt per organoid)",
"  pass_reads                         Nanopore reads passing basecalling quality filters, i.e. all reads entering the pipeline.",
"  reads_with_barcode_structure       Reads in which BLAZE located the polyT and adapter unambiguously, so a cell barcode and UMI could be read (and % of pass_reads).",
"  barcodes_called_by_BLAZE           Cell barcodes called by BLAZE (knee plot), before any cell QC.",
"  reads_in_called_barcodes           Reads assigned to those barcodes (and % of pass_reads).",
"  sequencing_saturation_pct          BLAZE sequencing saturation (1 - unique UMIs / reads), from the title of its saturation curve",
"                                     (per organoid only). 18-46%: all curves are still rising, i.e. deeper sequencing would find",
"                                     more molecules. Lowest in 3C, whose reads are spread over the most cells.",
"",
"CELL QC",
"  cells_removed_by_QC                Barcodes removed by the per-cell filters on UMIs, genes and % mitochondrial UMIs (see Methods).",
"  doublets_removed                   Cells removed as predicted doublets.",
"  final_cells                        Cells kept for all analyses (9,613 in total).",
"  pct_cells_retained                 final_cells as % of barcodes_called_by_BLAZE.",
"",
"FINAL CELLS (medians per cell; the 'All' row gives medians over all 9,613 cells, not a sum; median_pct_MT is per organoid only)",
"  median_reads_per_cell              Sequencing depth: reads per cell, counted from the cell barcode of genome-aligned reads in a 1% random",
"                                     subsample of each organoid's FLAMES alignments, x 100 (rounded to the nearest 100). Unaligned reads are",
"                                     not counted. The 1% subsample reproduces BLAZE's reads_in_called_barcodes to within 0.3%.",
"  pct_pass_reads_in_final_cells      Reads in final cells as % of pass_reads. The rest had no readable barcode, belong to barcodes removed",
"                                     by QC, or did not align.",
"  median_UMIs_per_cell               Unique molecules (UMI-deduplicated reads) per cell, gene level, mitochondrial genes included.",
"  median_genes_per_cell              Genes with >= 1 UMI per cell.",
"  median_isoforms_per_cell           Isoforms with counts > 0 per cell (mitochondrial isoforms excluded, as in all isoform analyses).",
"  median_pct_MT                      % of UMIs from mitochondrial genes.",
"",
"BEFORE CELL QC (all barcodes_called_by_BLAZE; not available for the 'All' row)",
"  median_UMIs_per_cell_before_QC, median_genes_per_cell_before_QC, median_pct_MT_before_QC   as above, before filtering.",
"",
"NOTES",
"  Reads vs UMIs: each UMI tags one original mRNA molecule; its PCR copies are sequenced as several reads, which are collapsed into one UMI.",
"  Median depth is 26,900 reads per cell, corresponding to 17,962 UMIs per cell (about 1.5 reads per UMI).",
"  The earlier version of this table had columns 'median_reads_per_cell_*' that were UMI counts, and 'pass_reads_per_final_cell'",
"  (all pass reads divided by final cells, 69,197 overall) - that is not a per-cell depth, since only 47% of pass reads end up in final cells.",
"  Build: code/build_table_S1_v2.R (reads per cell: analysis/qc/reads_per_cell/rpc01_reads_per_cell.R)."
), file.path(OUT, "Table_S1_README.txt"))
cat("Wrote", file.path(OUT, "Table_S1A_sample_QC_sequencing.csv"), "and Table_S1_README.txt\n")
print(T1[, .(organoid, pass_reads, pct_reads_in_called_barcodes, final_cells, median_reads_per_cell, pct_pass_reads_in_final_cells,
             median_UMIs_per_cell, median_genes_per_cell, median_isoforms_per_cell, median_pct_MT)])
