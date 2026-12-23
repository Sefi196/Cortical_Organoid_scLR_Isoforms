#!/usr/bin/env Rscript
# =============================================================================
# REVISED broad groups (reviewer response; code/broad_celltype_groups.R): copy of ../fig2_v2/f2v2_12_iso_only_marker_features.R
# reading the new Fig 2E markers (f2b_01). Run from anywhere (~10 s); then f2b_11_figS6.R.
# Fig 2 v2 text + supplement support: what distinguishes isoform-only markers (panel E)
# from isoform markers whose gene is also a marker ("shared"). Same classification as
# panel E (f2v2_03): per broad cell type, genes present in both assays only.
#
# Writes
#   f2v2_iso_only_marker_calls.csv     one row per isoform marker call (isoform x cell type)
#   f2v2_iso_only_marker_features.csv  Fisher test per biotype group, novel and canonical
#
# Test unit = unique isoforms, as in the earlier 22-cell-type analysis
# (analysis/iso_only_vs_shared_isoform_biotype_enrichment): an isoform that is
# isoform-only in any cell type counts as isoform-only, and the shared set excludes it.
# BH across the biotype groups.
# =============================================================================

suppressPackageStartupMessages(library(data.table))
ROOT_DIR <- "."
OUT_DIR_F2B <- file.path(ROOT_DIR, "analysis/figures/fig2/fig2_broad_v2")
source(file.path(ROOT_DIR, "code/broad_celltype_groups.R"))

uni <- fread(file.path(OUT_DIR_F2B, "f2b_marker_gene_universe.csv"))$gene
lgm <- fread(file.path(OUT_DIR_F2B, "f2b_gene_markers.csv"))
lim <- fread(file.path(OUT_DIR_F2B, "f2b_iso_markers.csv"))
lim[, parent := sub("^[^-]+-", "", gene)]
ann <- as.data.table(readRDS(file.path(ROOT_DIR, "data/isoform_df_ensembl_canonical_no_MT.rds")))[
  , .(feature, biotype_group, is_novel, is_canonical)]

calls <- rbindlist(lapply(unique(lim$cluster), function(l) {
  G <- intersect(lgm[cluster == l, gene], uni)
  d <- lim[cluster == l & parent %in% uni]
  d[, class := fifelse(parent %in% G, "Shared", "Isoform only")]
  d[, .(cell_type = l, feature = gene, class)]
}))
calls <- merge(calls, ann, by = "feature", all.x = TRUE)
calls[is.na(biotype_group), biotype_group := "Unannotated"]
calls[, is_canonical := is_canonical %in% TRUE]
stopifnot(!anyNA(calls$is_novel), calls[class == "Isoform only", .N] == 3861,   # = new panel E isoform-only isoforms (old 7 groups: 3,242)
          all(calls$cell_type %in% BROAD_ORDER))
fwrite(calls, file.path(OUT_DIR_F2B, "f2b_iso_only_marker_calls.csv"))

# unique isoforms: isoform-only anywhere wins
iso <- unique(calls[, .(feature, biotype_group, is_novel, is_canonical)])
iso[, class := fifelse(feature %in% calls[class == "Isoform only", feature], "Isoform only", "Shared")]
stopifnot(!anyDuplicated(iso$feature))
print(iso[, .N, by = class])

fisher_row <- function(flag, label) {
  m <- table(factor(iso$class, c("Isoform only", "Shared")), factor(flag, c(TRUE, FALSE)))
  ft <- fisher.test(m)
  data.table(feature = label,
             n_isoform_only = m["Isoform only", "TRUE"], n_shared = m["Shared", "TRUE"],
             pct_isoform_only = 100 * m["Isoform only", "TRUE"] / sum(m["Isoform only", ]),
             pct_shared = 100 * m["Shared", "TRUE"] / sum(m["Shared", ]),
             odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], p = ft$p.value)
}
res <- rbind(
  rbindlist(lapply(sort(unique(iso$biotype_group)), function(b) fisher_row(iso$biotype_group == b, b)))[, type := "biotype"],
  fisher_row(iso$is_novel, "Novel isoform")[, type := "other"],
  fisher_row(iso$is_canonical, "Ensembl canonical")[, type := "other"]
)
res[type == "biotype", fdr := p.adjust(p, "BH")]
res[type == "other", fdr := p.adjust(p, "BH")]
res <- res[order(type, -odds_ratio)]
print(res, digits = 3)
fwrite(res, file.path(OUT_DIR_F2B, "f2b_iso_only_marker_features.csv"))
