# 08 - How similar are the two transient-down RNA-processing modules, CFuPN-G04 and CPN-G04?
# Exact isoforms shared / unique, genes shared / unique, and for shared genes whether the two
# modules use the SAME isoform(s) or DIFFERENT isoforms of that gene. For module-unique isoforms:
# where does that isoform sit in the other lineage (other module / not significant there)?
# Done for full module membership and for the RNA-processing GO-term genes (the figure 19 UpSet sets).
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
D <- "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis"
m <- read_csv(file.path(D, "herring_style_lineage_specific_isoform_trends/tables/02_lineage_module_membership.csv"), show_col_types = FALSE)
go <- read_csv(file.path(D, "herring_style_lineage_specific_isoform_trends/tables/08_functional_enrichment_all_terms.csv"), show_col_types = FALSE)
RNA_RE <- "RNA splicing|mRNA processing|spliceosom|RNA processing|splicing|mRNA splice|ribonucleoprotein complex biogenesis"
A <- "CFuPN-G04"; B <- "CPN-G04"

compare <- function(a, b, label) {
  ia <- unique(a$transcript_id); ib <- unique(b$transcript_id)
  ga <- unique(a$gene_symbol); gb <- unique(b$gene_symbol)
  shared_g <- intersect(ga, gb)
  per_gene <- tibble(gene_symbol = shared_g) |> rowwise() |>
    mutate(iso_a = list(unique(a$transcript_id[a$gene_symbol == gene_symbol])),
           iso_b = list(unique(b$transcript_id[b$gene_symbol == gene_symbol])),
           n_same = length(intersect(iso_a, iso_b)),
           class = if (n_same == 0) "different isoforms" else if (setequal(iso_a, iso_b)) "same isoform(s)" else "partly same") |>
    ungroup()
  tibble(set = label,
         isoforms_CFuPN_G04 = length(ia), isoforms_CPN_G04 = length(ib),
         isoforms_shared_exact = length(intersect(ia, ib)),
         isoforms_only_CFuPN = length(setdiff(ia, ib)), isoforms_only_CPN = length(setdiff(ib, ia)),
         isoform_jaccard = round(length(intersect(ia, ib)) / length(union(ia, ib)), 3),
         genes_CFuPN_G04 = length(ga), genes_CPN_G04 = length(gb), genes_shared = length(shared_g),
         genes_only_CFuPN = length(setdiff(ga, gb)), genes_only_CPN = length(setdiff(gb, ga)),
         gene_jaccard = round(length(shared_g) / length(union(ga, gb)), 3),
         shared_genes_same_isoforms = sum(per_gene$class == "same isoform(s)"),
         shared_genes_partly_same = sum(per_gene$class == "partly same"),
         shared_genes_different_isoforms = sum(per_gene$class == "different isoforms")) -> s
  list(summary = s, per_gene = per_gene |> mutate(set = label,
        iso_a = sapply(iso_a, paste, collapse = ";"), iso_b = sapply(iso_b, paste, collapse = ";")) |>
        rename(isoforms_in_CFuPN_G04 = iso_a, isoforms_in_CPN_G04 = iso_b))
}
a <- m |> filter(module == A); b <- m |> filter(module == B)
rna_genes <- function(mod) unique(unlist(strsplit(go$geneID[go$module == mod & go$p.adjust < 0.05 & grepl(RNA_RE, go$Description, ignore.case = TRUE)], "/")))
full <- compare(a, b, "full module membership")
rna <- compare(a |> filter(gene_symbol %in% rna_genes(A)), b |> filter(gene_symbol %in% rna_genes(B)), "RNA-processing GO genes (figure 19 sets)")
summ <- bind_rows(full$summary, rna$summary)
write_csv(summ, file.path(D, "comparison/17_CFuPN_G04_vs_CPN_G04_overlap_summary.csv"))
write_csv(bind_rows(full$per_gene, rna$per_gene), file.path(D, "comparison/18_CFuPN_G04_vs_CPN_G04_shared_gene_isoform_classes.csv"))

# Where do the module-unique isoforms sit in the other lineage?
where <- function(ids, other_lineage, label) {
  o <- m |> filter(lineage == other_lineage, transcript_id %in% ids)
  tibble(set = label, n = length(ids), significant_in_other_lineage_other_module = nrow(o),
         not_significant_in_other_lineage = length(ids) - nrow(o),
         other_modules = paste(names(sort(table(o$module), decreasing = TRUE)), sort(table(o$module), decreasing = TRUE), sep = ":", collapse = ", "))
}
w <- bind_rows(where(setdiff(a$transcript_id, b$transcript_id), "CPN", "CFuPN-G04-only isoforms, status in CPN"),
               where(setdiff(b$transcript_id, a$transcript_id), "CFuPN", "CPN-G04-only isoforms, status in CFuPN"))
write_csv(w, file.path(D, "comparison/19_module_unique_isoforms_in_other_lineage.csv"))
print(as.data.frame(t(summ))); print(as.data.frame(w))
