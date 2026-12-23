#!/usr/bin/env Rscript
# =============================================================================
# Table S5 (Fig. 4), relative-specificity wording, 2026-12-18. Replaces the package's Table_S5_Fig4_specificity_advantage_enrichment.csv,
# which came from the older enrichment/ folder (GO + Enrichr ORA, "Left/Right tail", FDRs from an earlier run) and so did not match
# the final Fig. 4C (GO only, tg01_tail_GO_panel.R).
#   A_GO_enrichment  = every tested GO term from tg01_tail_GO_all_terms.csv (the run Fig. 4C plots), groups renamed
#                      "Left tail" -> "Reduced specificity", "Right tail" -> "Increased specificity", + shown_in_Fig4C;
#   B_gene_classes   = the gene-class tests quoted in the Fig. 4 text (bridge/br02_gene_classes.csv: Mantel-Haenszel odds ratios
#                      stratified by isoforms per gene x gene expression quintile, BH over the 12 tests).
# Output: tail_GO/TableS5_relative_specificity_enrichment.xlsx (+ the sheets as CSVs in tail_GO/tableS5/). Run from the project root
# (<1 min). Writer: analysis/figures/fig3/updated/write_xlsx_minimal.py (standard-library Python; no openpyxl/openxlsx here).
# =============================================================================
suppressPackageStartupMessages(library(data.table))
ROOT <- getwd(); F4 <- file.path(ROOT, "analysis/figures/fig4/updated")
OUT_DIR_S5 <- file.path(F4, "tail_GO", "tableS5"); dir.create(OUT_DIR_S5, showWarnings = FALSE)
GROUP <- c("Left tail" = "Reduced specificity", "Right tail" = "Increased specificity")

go <- fread(file.path(F4, "tail_GO", "tg01_tail_GO_all_terms.csv"))
shown <- fread(file.path(F4, "tail_GO", "tg01_panelC_plotted_terms.csv"))[status != "not tested", .(group, ID)]
stopifnot(all(go$group %in% names(GROUP)), nrow(shown) > 0)
go[, shown_in_Fig4C := paste(group, ID) %in% paste(shown$group, shown$ID)]
a <- go[, .(isoform_group = GROUP[group], ontology, go_id = ID, term = Description,
            genes_in_term = Count, genes_in_group = as.integer(sub(".*/", "", GeneRatio)),
            term_size_in_background = as.integer(sub("/.*", "", BgRatio)), background_genes = as.integer(sub(".*/", "", BgRatio)),
            fold_enrichment = signif(FoldEnrichment, 4), p_value = signif(pvalue, 4), fdr_bh = signif(p.adjust, 4),
            significant_fdr_0.05 = p.adjust < 0.05, shown_in_Fig4C, genes = geneID)]
a[, isoform_group := factor(isoform_group, c("Reduced specificity", "Increased specificity"))]
setorder(a, isoform_group, ontology, p_value)
stopifnot(a[term == "integrin-mediated signaling pathway" & isoform_group == "Reduced specificity", round(fold_enrichment, 1)] == 7.6,
          a[term == "cytosolic ribosome" & isoform_group == "Increased specificity", round(fold_enrichment, 1)] == 3.1)

cls <- fread(file.path(F4, "bridge", "br02_gene_classes.csv"))
SET <- c("genes with a lineage-specific isoform" = "Genes with an increased-specificity isoform",
         "genes with a divergent pair" = "Genes with a divergent sister pair")
stopifnot(all(cls$set %in% names(SET)))
b <- cls[, .(gene_set = SET[set], gene_class = class, genes_in_set_and_class = n,
             pct_of_set_in_class = round(pct_in, 2), pct_of_other_genes_in_class = round(pct_rest, 2),
             odds_ratio_unadjusted = signif(or_unadj, 3), odds_ratio_adjusted = signif(or_mh, 3),
             p_value = signif(p_mh, 3), fdr_bh = signif(fdr_mh, 3))]
stopifnot(b[gene_class == "Ribosomal" & gene_set == SET[[1]], round(odds_ratio_adjusted, 1)] == 4.3)

readme <- data.table(field = c("Table", "Groups", "A_GO_enrichment", "", "", "B_gene_classes", "", "", "Columns"),
  description = c(
    "Table S5. Gene Ontology and gene-class enrichment for genes with increased- or reduced-specificity isoforms (Fig. 4C).",
    paste("Relative specificity = isoform tau - gene tau across the seven URD segments, for 32,115 robustly detected isoforms.",
          "Increased specificity: >= 0.2 (1,928 isoforms); reduced specificity: <= -0.2 (340 isoforms)."),
    paste("Genes with at least one isoform in the group, tested against the genes of all 32,115 isoforms (Entrez IDs) with",
          "clusterProfiler enrichGO (org.Hs.eg.db), BP, MF and CC separately, minGSSize 10, maxGSSize 1000."),
    "fdr_bh = Benjamini-Hochberg within each group and ontology. All tested terms are listed; shown_in_Fig4C marks the terms drawn in Fig. 4C.",
    "genes = genes of the group annotated to the term.",
    paste("Gene classes (ribosomal proteins, HGNC L/S ribosomal protein groups; RNA-binding proteins, Gerstberger et al. 2014 census",
          "without ribosomal proteins; splicing, GO:0000398; transcription factors, Lambert et al. 2018; cell cycle, GO:0007049;",
          "synapse, GO:0045202) among genes with an increased-specificity isoform and among genes with a divergent sister pair (Fig. 3),",
          "each compared with all other genes of the 32,115 isoforms."),
    "odds_ratio_adjusted = Mantel-Haenszel odds ratio stratified by isoforms per gene (1, 2, 3-4, 5-9, >= 10) x gene-expression quintile.",
    "fdr_bh = Benjamini-Hochberg over the 12 tests.",
    "See the column names in each sheet."))
fwrite(readme, file.path(OUT_DIR_S5, "README.csv")); fwrite(a, file.path(OUT_DIR_S5, "A_GO_enrichment.csv"))
fwrite(b, file.path(OUT_DIR_S5, "B_gene_classes.csv"))
xlsx <- file.path(F4, "tail_GO", "TableS5_relative_specificity_enrichment.xlsx")
rc <- system2("python3", c("-I", shQuote(file.path(ROOT, "analysis/figures/fig3/updated/write_xlsx_minimal.py")), shQuote(xlsx),
                           shQuote(paste0("README=", file.path(OUT_DIR_S5, "README.csv"))),
                           shQuote(paste0("A_GO_enrichment=", file.path(OUT_DIR_S5, "A_GO_enrichment.csv"))),
                           shQuote(paste0("B_gene_classes=", file.path(OUT_DIR_S5, "B_gene_classes.csv")))))
stopifnot(rc == 0, file.exists(xlsx))
cat(sprintf("Wrote %s\n  A: %d GO rows (%d FDR < 0.05; %d shown in Fig. 4C)\n  B: %d gene-class tests\n", xlsx, nrow(a),
            sum(a$significant_fdr_0.05), sum(a$shown_in_Fig4C), nrow(b)))
