#!/usr/bin/env Rscript
# =============================================================================
# Supplementary table: per-cell sequencing depth of this study vs published long-read single-cell studies (2026-12-11).
# Supports the Results sentence on per-cell depth ("~27,000 reads / ~18,000 UMIs per cell ... X-fold more than previous long-read
# single-cell studies"). Table number is a placeholder (Sx) until the manuscript numbering is fixed.
#
# This study: computed from our per-cell outputs (no heavy objects read):
#   output/qc/reads_per_cell/rpc_reads_per_cell.csv   reads per final cell (analysis/qc/reads_per_cell/rpc01_reads_per_cell.R)
#   analysis/figures/figS1/s1_per_cell_metrics.csv     gene-level UMIs, isoform-level UMIs, genes, isoforms per final cell
# Patowary 2024: computed from their public per-cell isoform matrix by analysis/qc/reads_per_cell/rpc02_patowary_depth_compare.R
#   (output/qc/reads_per_cell/rpc02_patowary_depth_compare.csv).
# Other studies: values quoted from the main text; re-checked 2026-12-11 against the full texts (NCBI PMC: Lebrigand PMC7423900,
#   Hardwick PMC9287170, Al'Khafaji PMC12236355, Joglekar 2024 PMC11156538; Gupta 2018 from the Tilgner lab PDF).
#   Joglekar 2021 (Nat Commun) is not included: no per-cell long-read depth in the main text.
# Numbered Table S1B (2026-12-15: part B of Table S1, so later tables keep their Draft 5 numbers).
# Outputs (output/sups/): Table_S1B_long_read_sc_depth_comparison.csv (self-contained: notes + footnotes in the table) + _detailed.csv backup
# Run from the project root (seconds).
# =============================================================================
suppressPackageStartupMessages({ library(data.table) })
ROOT <- getwd(); OUT <- file.path(ROOT, "output/sups")

rpc <- fread(file.path(ROOT, "output/qc/reads_per_cell/rpc_reads_per_cell.csv"))
pc  <- fread(file.path(ROOT, "analysis/figures/figS1/s1_per_cell_metrics.csv"))
pat <- fread(file.path(ROOT, "output/qc/reads_per_cell/rpc02_patowary_depth_compare.csv"))[study %like% "Patowary"]
stopifnot(nrow(rpc) == 9613, nrow(pc) == 9613, setequal(rpc$cell, pc$cell), nrow(pat) == 3)

ours <- list(cells = nrow(pc), reads_med = median(rpc$est_reads), reads_mean = mean(rpc$est_reads),
             gene_umi = median(pc$rna_umi), iso_umi = median(pc$iso_umi), genes = median(pc$genes), isoforms = median(pc$isoforms))
pt <- setNames(pat$median, pat$metric)

# Joglekar 2024: 250 M ONT + 38 M PacBio HiFi barcoded long reads for 204,725 cells -> mean barcoded reads per cell
jog_mean <- (250e6 + 38e6) / 204725

# Hardwick 2022 gives two medians (Cortex1 515, Cortex2 384); kept as a range.
tab <- data.table(
  study = c("This study",
            "Gupta et al., 2018, Nat Biotechnol",
            "Lebrigand et al., 2020, Nat Commun",
            "Hardwick et al., 2022, Nat Biotechnol",
            "Al'Khafaji et al., 2023, Nat Biotechnol",
            "Joglekar et al., 2024, Nat Neurosci",
            "Patowary et al., 2024, Science"),
  method = c("10x 3' + ONT", "ScISOr-Seq", "ScNaUmi-seq", "SnISOr-Seq", "MAS-ISO-seq", "ScISOr-Seq2", "scIso-Seq"),
  long_read_platform = c("ONT", "PacBio", "ONT", "ONT (+ PacBio); exome capture", "PacBio", "ONT + PacBio; exome capture", "PacBio"),
  species = c("human", "mouse", "mouse", "human", "human", "mouse", "human"),
  sample = c("cortical organoids, 1-6 months", "cerebellum, P1", "embryonic brain, E18", "adult frontal cortex",
             "tumour-infiltrating CD8+ T cells", "hippocampus, visual cortex, striatum, thalamus, cerebellum, P14-P56",
             "fetal neocortex, mid-gestation"),
  cells_or_nuclei = c("cells", "cells", "cells", "nuclei", "cells", "cells", "cells"),
  n_cells = c(ours$cells, 6627, 1121, 13800, 5270, 204725, 4281),
  median_long_reads_per_cell = c(as.character(round(ours$reads_med)), "270", "28120", "384-515", NA,
                                 sprintf("~%d (mean)", as.integer(round(jog_mean, -2))), NA),
  median_UMIs_per_cell_gene_level = c(round(ours$gene_umi), 260, 6047, NA, 1701, NA, NA),
  median_UMIs_per_cell_isoform_level = c(round(ours$iso_umi), NA, 3795, NA, NA, NA, round(pt[["counts per cell (isoform level)"]])),
  median_genes_per_cell = c(round(ours$genes), 129, 2427, NA, NA, NA, round(pt[["genes per cell"]])),
  median_isoforms_per_cell = c(round(ours$isoforms), NA, NA, NA, NA, NA, round(pt[["isoforms per cell"]])),
  source_of_values = c(
    "Computed (Table S1A; Fig. S1)",
    "Quoted from main text: 'a median of 270 long reads, 260 UMIs and 129 genes per single cell'",
    "Quoted from main text: 'cellBC and UMI assigned Nanopore reads (median 28,120 /cell) reflect a median of 2427 genes and 6047 UMIs per cell'; 'median 6047 geneUMIs/cell, 3795 isoformUMIs/cell'",
    "Quoted from main text: '515 and 384 median reads per nucleus for Cortex1 and Cortex2'; nuclei = 7,314 + 6,486",
    "Quoted from main text: '5,270 CD8+ T cells containing a median of ... 1,701 UMIs/cell (long-read data)'",
    "Derived from main text totals: '250 x 10^6 and 38 x 10^6 barcoded long reads' (ONT, PacBio) / '204,725 cells'; mean, no median reported",
    "Computed from the authors' public per-cell isoform count matrix (GitHub gandallab/Dev_Brain_IsoSeq, Isoform_counts_4281_knownCells.tsv.gz)"))

# Fold differences, like for like only (this study / other study); empty where the metric is not available.
f1 <- function(x) ifelse(is.na(x), NA_character_, sprintf("%.1f", x))
tab[, fold_long_reads_per_cell := c(NA, f1(ours$reads_med / 270), f1(ours$reads_med / 28120),
                                    sprintf("%.0f-%.0f", ours$reads_med / 515, ours$reads_med / 384), NA,
                                    sprintf("%.0f (mean vs mean)", ours$reads_mean / jog_mean), NA)]
tab[, fold_UMIs_per_cell_gene_level := c(NA, f1(ours$gene_umi / 260), f1(ours$gene_umi / 6047), NA, f1(ours$gene_umi / 1701), NA, NA)]
tab[, fold_UMIs_per_cell_isoform_level := c(NA, NA, f1(ours$iso_umi / 3795), NA, NA, NA, f1(ours$iso_umi / pt[["counts per cell (isoform level)"]]))]
tab[, fold_isoforms_per_cell := c(NA, NA, NA, NA, NA, NA, f1(ours$isoforms / pt[["isoforms per cell"]]))]

# Full-detail version (all metrics, quoted sources) kept as a backup; the supplementary table is the simple one below
fwrite(tab, file.path(OUT, "Table_S1B_long_read_sc_depth_comparison_detailed.csv"), na = "")
cat(sprintf("ours: reads median %s mean %.0f | gene UMI %s | iso UMI %.1f | genes %s | isoforms %s | Joglekar mean %.0f\n",
            ours$reads_med, ours$reads_mean, ours$gene_umi, ours$iso_umi, ours$genes, ours$isoforms, jog_mean))

# ---- self-contained supplementary table ----
n <- function(x) format(round(x), big.mark = ",", trim = TRUE)
fx <- function(x) if (x < 10) sprintf("%.1fx", x) else sprintf("%.0fx", x)
pat_iso <- pt[["counts per cell (isoform level)"]]
simple <- data.table(
  `Study` = c("This study", "Gupta et al., 2018 (Nat Biotechnol)", "Lebrigand et al., 2020 (Nat Commun)", "Hardwick et al., 2022 (Nat Biotechnol)",
              "Al'Khafaji et al., 2023 (Nat Biotechnol)", "Joglekar et al., 2024 (Nat Neurosci)", "Patowary et al., 2024 (Science)"),
  `Long-read platform` = c("ONT", "PacBio", "ONT", "ONT", "PacBio", "ONT + PacBio", "PacBio"),
  `Sample` = c("Human cortical organoids (1-6 months)", "Mouse cerebellum (P1)", "Mouse embryonic brain (E18)",
               "Human adult frontal cortex (nuclei)", "Human CD8+ T cells", "Mouse brain, 5 regions (P14-P56)", "Human fetal neocortex"),
  `Cells` = n(c(ours$cells, 6627, 1121, 13800, 5270, 204725, 4281)),
  `Median long reads per cell` = c(n(ours$reads_med), "270", "28,120", "384-515", "", sprintf("~%s (mean)", n(round(jog_mean, -2))), ""),
  `Median UMIs per cell` = c(sprintf("%s (%s assigned to isoforms)", n(ours$gene_umi), n(ours$iso_umi)), "260",
                             "6,047 (3,795 assigned to isoforms)", "", "1,701", "", sprintf("%s (isoform level only)", n(pat_iso))),
  `This study vs. previous` = c("",
              sprintf("%s more UMIs", fx(ours$gene_umi / 260)),
              sprintf("%s more UMIs; similar reads", fx(ours$gene_umi / 6047)),
              sprintf("%.0f-%.0fx more reads", ours$reads_med / 515, ours$reads_med / 384),
              sprintf("%s more UMIs", fx(ours$gene_umi / 1701)),
              sprintf("~%s more reads (mean vs mean)", fx(ours$reads_mean / jog_mean)),
              sprintf("%s more isoform-level UMIs", fx(ours$iso_umi / pat_iso))),
  `Notes` = c(
    "Reads = genome-aligned reads per final cell, estimated from a 1% random subsample of each organoid's alignments x 100 (Table S1A). Isoform-level counts exclude mitochondrial isoforms.",
    "ScISOr-Seq.",
    sprintf("ScNaUmi-seq. Similar reads per cell to this study, but about 3-fold fewer UMIs per cell (%s fewer assigned to isoforms; GENCODE isoforms only).",
            fx(ours$iso_umi / 3795)),
    "SnISOr-Seq; exome capture. Range = the two samples (515 and 384). Single nuclei carry less mRNA than whole cells. UMIs per nucleus are reported only for the short-read data.",
    "MAS-ISO-seq; 10x 5' chemistry. T cells are small cells with little mRNA.",
    sprintf("ScISOr-Seq2; exome capture. No per-cell median reported: mean = all barcoded long reads (250 million ONT + 38 million PacBio) / 204,725 cells, an upper bound (counted before UMI deduplication); compared with this study's mean (%s reads per cell).",
            n(ours$reads_mean)),
    "scIso-Seq. Not reported in the paper; computed from the authors' public per-cell isoform count matrix (github.com/gandallab/Dev_Brain_IsoSeq). Only isoform-level counts are available. Their QC kept only cells with 85-1,999 detected isoforms."))

# Brain-only comparison -> MAS-ISO-seq (T cells) dropped here;
# it stays in the _detailed.csv backup.
simple <- simple[!grepl("Al'Khafaji", Study)]

# Added 2026-12-11 after a literature search for brain / brain-organoid long-read single-cell studies. Values from the main texts
# (NCBI PMC7815907 Joglekar 2021: 14,433 + 10,944 cells, PacBio Sequel I/II for single cell (ONT only for its spatial Visium part);
# PMC10842930 Yang; PMC13065774 Shahnaee). Yang 2023
# reports no per-cell depth (reads analysed pooled by cell type); the SCOTCH reanalysis (Nat Commun 2026, Table S3) gives reads per
# organoid run only, no cell numbers. Shahnaee SI has no per-nucleus numbers -> mean derived from main-text totals (upper bound).
# Not in the _detailed.csv backup.
shah_mean <- 15 * 32.5e6 / 70000   # 15 brains x 32.5 M segmented Kinnex reads per sample / >70,000 nuclei after QC
simple <- rbind(simple, data.table(
  `Study` = c("Joglekar et al., 2021 (Nat Commun)", "Yang et al., 2023 (Cell Rep)", "Shahnaee et al., 2026 (Commun Biol)"),
  `Long-read platform` = c("PacBio", "PacBio", "PacBio (Kinnex)"),
  `Sample` = c("Mouse hippocampus and prefrontal cortex (P7)", "Human cerebral organoids (day 84-145)",
               "Human adult prefrontal cortex, Alzheimer's and control (nuclei)"),
  `Cells` = c("25,377", "", ">70,000"),
  `Median long reads per cell` = c("", "", sprintf("<%s (mean)", n(round(shah_mean, -2)))),
  `Median UMIs per cell` = c("", "", ""),
  `This study vs. previous` = c("", "", sprintf(">%s more reads (mean vs mean)", fx(ours$reads_mean / shah_mean))),
  `Notes` = c(
    "ScISOr-Seq. Per-cell long-read depth not reported: long reads were analysed pooled by cell type, so no fold difference can be computed.",
    "scIso-seq of 3 cerebral organoids (28,290 cells in their short-read data across all organoids). Per-cell long-read depth not reported: long reads were analysed pooled by cell type (12.47 million full-length reads, 54.9% assigned to annotated cell types), so no fold difference can be computed.",
    sprintf("MAS-Seq/Kinnex; 15 brains. No per-nucleus depth reported: mean = 32.5 million segmented reads per sample x 15 / >70,000 nuclei, an upper bound (counted before UMI deduplication); compared with this study's mean (%s reads per cell). Single nuclei carry less mRNA than whole cells.",
            n(ours$reads_mean)))))
yr <- as.integer(sub(".*, (\\d{4}).*", "\\1", simple$Study)); yr[simple$Study == "This study"] <- 0L
simple <- simple[order(yr)]
TITLE <-"Table S1B. Per-cell sequencing depth of this study compared with published long-read single-cell studies of the brain"
FOOT <- c(
  "Values are medians per cell unless marked as a mean. Empty cells: not reported.",
  "UMIs: unique molecules (UMI-deduplicated reads) per cell at the gene level; the number in brackets is the subset assigned to a transcript isoform.",
  "Fold differences compare like with like only: reads with reads, UMIs with UMIs, isoform-level with isoform-level counts.",
  "Depth per cell also depends on sample type (whole cells vs nuclei, cell size), species and library chemistry, not only on sequencing effort.",
  "Values for previous studies are taken from the main text of each paper, except Patowary et al., 2024 (computed from public data; see Notes).",
  "Studies included: peer-reviewed long-read single-cell or single-nucleus studies of brain tissue or brain organoids that sequenced the whole transcriptome. Studies of targeted gene panels, spatial methods and preprints were not included.",
  "ONT, Oxford Nanopore Technologies; PacBio, Pacific Biosciences; QC, quality control.")

# CSV: title row, table, blank row, footnotes - one self-contained file
csv_path <- file.path(OUT, "Table_S1B_long_read_sc_depth_comparison.csv")
writeLines(TITLE, csv_path)
fwrite(simple, csv_path, append = TRUE, col.names = TRUE)
cat("\n", file = csv_path, append = TRUE)
fwrite(data.table(FOOT), csv_path, append = TRUE, col.names = FALSE)

print(simple[, 1:7])
cat("Wrote", csv_path, "(+ _detailed.csv backup)\n")
