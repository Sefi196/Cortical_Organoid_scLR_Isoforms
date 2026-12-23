#!/usr/bin/env Rscript
# Table S6 without Walker et al. (2019) (2026-12-18, manuscript package): the five disorders' _All lists from
# output/sups/risk_lists_noWalker (analysis/iso_enrichment/export_risk_lists_noWalker.R) + the Metadata sheet of the risk workbook.
# Writer: analysis/figures/fig3/updated/write_xlsx_minimal.py. Output: manuscript/tableS6_noWalker/Table_S6_psychiatric_risk_isoforms.xlsx
suppressPackageStartupMessages(library(data.table))
ROOT <- "."
OUT <- file.path(ROOT, "manuscript/tableS6_noWalker"); dir.create(OUT, showWarnings = FALSE)
L <- file.path(ROOT, "output/sups/risk_lists_noWalker"); DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD")
x <- rbindlist(lapply(DIS, function(d) fread(file.path(L, paste0(d, "_All.csv")))[, disorder := d]))
n_tx <- uniqueN(x$Transcript_ID); n_gene <- uniqueN(x$Gene_Symbol)
cat(sprintf("rows %d, unique transcripts %d, unique gene symbols %d\n", nrow(x), n_tx, n_gene)); print(x[, .N, by = disorder])
stopifnot(!any(grepl("Walker", x$Studies)))
meta <- as.data.table(readxl::read_excel(file.path(ROOT, "data/iso_risk/isoform_level_corroborated_hits_10-4-26.xlsx"), sheet = "Metadata", col_names = FALSE))
fwrite(meta, file.path(OUT, "Metadata.csv"), col.names = FALSE)
readme <- data.table(README = c(
  sprintf("Table S6 | Psychiatric risk isoforms: %s transcripts (%s gene symbols) linked to risk for SCZ, BD, MDD, ASD and ADHD; one sheet per disorder.",
          format(n_tx, big.mark = ","), format(n_gene, big.mark = ",")),
  "Source: data/iso_risk/isoform_level_corroborated_hits_10-4-26.xlsx, the *_All tabs (developing + adult brain), read without Walker et al. (2019).",
  "Walker et al. (2019) reports gene-level results (TWAS / FOCUS on gene expression and intron splicing); rows resting on it alone are removed (45 SCZ rows)",
  "and on rows that also have other studies it is taken out of Studies and N_Studies is recounted. Rank is left as in the workbook (gaps where rows were removed).",
  "Columns: Rank, Gene_Symbol, Transcript_ID, N_Studies, Studies, Timepoint, Best_Method_Category, Best_Method, Best_Stat_Metric, Best_Stat_Value,",
  "Ensembl_Gene_ID, Transcript_Biotype, Chromosomes. Metadata sheet: ranking scheme of the workbook."))
fwrite(readme, file.path(OUT, "README.csv"))
for (d in DIS) fwrite(x[disorder == d][, disorder := NULL], file.path(OUT, paste0(d, ".csv")))
args <- c(file.path(OUT, "Table_S6_psychiatric_risk_isoforms.xlsx"), paste0("README=", file.path(OUT, "README.csv")),
          paste0(DIS, "=", file.path(OUT, paste0(DIS, ".csv"))), paste0("Metadata=", file.path(OUT, "Metadata.csv")))
rc <- system2("python3", c("-I", shQuote(file.path(ROOT, "analysis/figures/fig3/updated/write_xlsx_minimal.py")), shQuote(args))); stopifnot(rc == 0)
cat("wrote", args[1], "\n")
