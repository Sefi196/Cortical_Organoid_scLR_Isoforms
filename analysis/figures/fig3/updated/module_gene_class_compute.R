# Gene-class enrichment of every temporal module (26 modules x 6 classes), for the Fig 3D module panel and the module table.
#
# Classes, all mapped to current HGNC symbols plus previous symbols (hgnc_complete_set.txt), so old list symbols still match:
#   TF          Lambert et al. 2018 human TF census v1.01, "Is TF?" == Yes (by Ensembl gene id)
#   RBP         Gerstberger et al. 2014 RBP census (by Ensembl gene id), cytosolic ribosomal proteins removed (own class)
#   Splicing    GO:0000398 mRNA splicing, via spliceosome, incl. descendants (org.Hs.eg.db GOALL)
#   Ribosomal   HGNC groups "L ribosomal proteins" + "S ribosomal proteins" (cytosolic)
#   Cell cycle  GO:0007049 cell cycle, incl. descendants
#   Synapse     GO:0045202 synapse (CC), incl. descendants
# Test, per lineage: universe = HGNC-mapped genes with >= 1 isoform in any of that lineage's modules (the dynamic genes); a gene is
# in a module if any of its isoforms is. RBPs and splicing factors have many isoforms and high expression, and both raise the chance
# of landing in a module (and of resolving a small-amplitude shape such as G04), so the odds ratio is a Mantel-Haenszel OR over
# strata of the gene's number of module isoforms in the lineage (1, 2, 3-4, 5+) x gene-expression quintile (sum of its fitted
# isoforms' mean expression, manifest). BH over all 156 tests. The unadjusted Fisher OR is kept for reference.
# Outputs (this folder): module_gene_class_enrichment.csv, module_gene_class_sizes.csv
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(AnnotationDbi); library(org.Hs.eg.db) })
ROOT <- "."
UPD <- file.path(ROOT, "analysis/figures/fig3/updated")
TS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms")
INPUTS <- file.path(TS, "association_npoints6_reanalysis/GO_valid_tested_background/herring_style_lineage_specific_isoform_trends/checkpoints/lineage_specific_plot_inputs.rds")
CLASSES <- c("TF", "RBP", "Splicing", "Ribosomal", "Cell cycle", "Synapse")

# ── HGNC: each record's current + previous symbols ──
hg <- read_tsv(file.path(ROOT, "data/external_annotation/hgnc/hgnc_complete_set.txt"), col_types = cols(.default = "c"), quote = "") |>
  mutate(across(everything(), ~ gsub('"', "", .x)))
syms <- hg |> transmute(hgnc_id, symbol, prev_symbol) |> separate_rows(prev_symbol, sep = "\\|") |>
  pivot_longer(c(symbol, prev_symbol), values_to = "s") |> filter(!is.na(s), s != "") |> distinct(hgnc_id, s)
by_ens <- function(ens) hg$hgnc_id[hg$ensembl_gene_id %in% ens]
by_ez <- function(ez) hg$hgnc_id[hg$entrez_id %in% ez]
go_ez <- function(id) unique(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = id, keytype = "GOALL", columns = "ENTREZID"))$ENTREZID)
ribo <- hg$hgnc_id[grepl("(^|\\|)(L|S) ribosomal proteins($|\\|)", hg$gene_group)]
tf <- read_csv(file.path(ROOT, "data/external/human_tfs_lambert2018/DatabaseExtract_v_1.01.csv"), show_col_types = FALSE, name_repair = "unique_quiet") |>
  filter(`Is TF?` == "Yes")
rbp <- readxl::read_excel(file.path(ROOT, "RBP_lists/Gerstberger_2014_RBP_census_S3.xls"), sheet = "RBP table")
class_ids <- list(TF = by_ens(tf$`Ensembl ID`), RBP = setdiff(by_ens(rbp$`gene id`), ribo), Splicing = by_ez(go_ez("GO:0000398")),
                  Ribosomal = ribo, `Cell cycle` = by_ez(go_ez("GO:0007049")), Synapse = by_ez(go_ez("GO:0045202")))
cat(sprintf("Source sizes: TF %d of %d listed, RBP %d of %d (ribosomal removed)\n", length(class_ids$TF), nrow(tf),
            length(class_ids$RBP), nrow(rbp)))
class_sym <- bind_rows(lapply(CLASSES, function(k) syms |> filter(hgnc_id %in% class_ids[[k]]) |> transmute(gene_symbol = s, class = k))) |> distinct()

# ── module membership, gene level ──
inp <- readRDS(INPUTS)
mem <- inp$membership_all |> filter(!is.na(module)) |> distinct(lineage, module, transcript_id, gene_symbol)
man <- read_csv(file.path(TS, "full_isoform_input_manifest.csv"), show_col_types = FALSE) |> distinct(transcript_id, .keep_all = TRUE)
gene_expr <- man |> group_by(gene_symbol) |> summarise(gene_expr = sum(mean_expression), .groups = "drop")
genes <- mem |> filter(gene_symbol %in% syms$s) |> group_by(lineage, gene_symbol) |>
  summarise(n_iso = n_distinct(transcript_id), .groups = "drop") |> left_join(gene_expr, by = "gene_symbol") |>
  group_by(lineage) |>
  mutate(iso_bin = cut(n_iso, c(0, 1, 2, 4, Inf), labels = c("1", "2", "3-4", "5+")), expr_q = ntile(gene_expr, 5),
         stratum = paste(iso_bin, expr_q)) |> ungroup()
cat(sprintf("Universe: %s\n", paste(sprintf("%s %d genes (of %d with a module isoform)", unique(genes$lineage),
    table(genes$lineage)[unique(genes$lineage)], table(distinct(mem, lineage, gene_symbol)$lineage)[unique(genes$lineage)]), collapse = "; ")))
flags <- class_sym |> mutate(v = TRUE) |> pivot_wider(names_from = class, values_from = v, values_fill = FALSE)
genes <- genes |> left_join(flags, by = "gene_symbol") |> mutate(across(all_of(CLASSES), ~ coalesce(.x, FALSE)))

sizes <- genes |> group_by(lineage) |> summarise(n_genes = n(), across(all_of(CLASSES), sum), .groups = "drop")
cat("\nClass genes in each lineage's universe:\n"); print(as.data.frame(sizes))

# ── tests ──
mh <- function(inm, cls, strat) {
  d <- data.frame(inm, cls, strat) |> group_by(strat) |> filter(n() >= 2, n_distinct(inm) == 2, n_distinct(cls) == 2) |> ungroup()
  if (nrow(d) < 10 || n_distinct(d$strat) < 1) return(c(NA, NA))
  t <- table(factor(d$inm, c(TRUE, FALSE)), factor(d$cls, c(TRUE, FALSE)), d$strat)
  r <- tryCatch(mantelhaen.test(t, exact = FALSE), error = function(e) NULL)
  if (is.null(r)) c(NA, NA) else c(unname(r$estimate), r$p.value)
}
res <- bind_rows(lapply(split(mem, mem$module), function(mm) {
  lin <- mm$lineage[1]; g <- genes |> filter(lineage == lin); inm <- g$gene_symbol %in% mm$gene_symbol
  bind_rows(lapply(CLASSES, function(k) {
    cls <- g[[k]]; f <- fisher.test(table(factor(inm, c(TRUE, FALSE)), factor(cls, c(TRUE, FALSE))))
    a <- mh(inm, cls, g$stratum)
    tibble(lineage = lin, module = mm$module[1], class = k, n_module_genes = sum(inm), n_class_in_module = sum(inm & cls),
           pct_class_in_module = 100 * mean(cls[inm]), pct_class_in_rest = 100 * mean(cls[!inm]),
           or_unadjusted = unname(f$estimate), p_unadjusted = f$p.value, or_mh = a[1], p_mh = a[2])
  }))
})) |> mutate(fdr_mh = p.adjust(p_mh, "BH"), fdr_unadjusted = p.adjust(p_unadjusted, "BH"), log2_or_mh = log2(or_mh))

options(width = 220)
cat("\n== Significant (MH FDR < 0.05) ==\n")
print(as.data.frame(res |> filter(fdr_mh < 0.05) |> arrange(module, class) |>
  transmute(module, class, n_class_in_module, pct_in = round(pct_class_in_module, 1), pct_rest = round(pct_class_in_rest, 1),
            or_unadj = round(or_unadjusted, 2), or_mh = round(or_mh, 2), fdr_mh = signif(fdr_mh, 2))))
cat("\n== Unadjusted-significant calls lost after adjustment ==\n")
print(as.data.frame(res |> filter(fdr_unadjusted < 0.05, !(fdr_mh < 0.05)) |>
  transmute(module, class, or_unadj = round(or_unadjusted, 2), or_mh = round(or_mh, 2), fdr_mh = signif(fdr_mh, 2))))
write_csv(res, file.path(UPD, "module_gene_class_enrichment.csv"))
write_csv(sizes, file.path(UPD, "module_gene_class_sizes.csv"))
cat("\nWrote module_gene_class_enrichment.csv, module_gene_class_sizes.csv\n")
