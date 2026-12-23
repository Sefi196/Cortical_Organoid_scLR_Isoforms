#!/usr/bin/env Rscript
# 62 - numbers for the Fig 3 results text. Read-only: collects counts from the current tables so every number in the text has one
#   source.
#   1 association counts      2 G04 spliceosome genes + CFuPN-G04 / CPN-G04 overlap (Fisher, universe = dynamic in both lineages)
#   3 splicing-regulator genes by module   4 significant gene-class tiles   5 CPN-G03 TFs   6 top GO BP per module
#   7 sister-pair classes (49a) + structure vs chance (60b)   8 G-I example curves (47 cache: start / end / share of gene)
#   9 PTBP1 / PTBP2 isoforms: module, start -> end fitted reads per cell (the PTBP1 -> PTBP2 switch)
# Output: printed log only (exploration/logs/62_fig3_results_numbers.log when run with tee).
suppressPackageStartupMessages({ library(data.table) })
ROOT <- "."
TS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms")
RE <- file.path(TS, "association_npoints6_reanalysis")
SIS <- file.path(RE, "exploration/sister_isoforms")
UPD <- file.path(ROOT, "analysis/figures/fig3/updated")
LIN <- c("CFuPN", "CPN", "Astroglia", "GlialPrec")
hdr <- function(x) cat(sprintf("\n==== %s ====\n", x))

m <- fread(file.path(RE, "herring_style_lineage_specific_isoform_trends/tables/02_lineage_module_membership.csv"))
hdr("1 association / module counts")
print(m[, .N, by = lineage])
per_iso <- m[, .(n_lin = uniqueN(lineage)), by = transcript_id]
cat(sprintf("distinct isoforms %d; one lineage %d (%.1f%%); >=2 %d; genes %d\n", nrow(per_iso), sum(per_iso$n_lin == 1),
            100 * mean(per_iso$n_lin == 1), sum(per_iso$n_lin > 1), uniqueN(m$gene_symbol)))
print(m[, .(isoforms = .N, genes = uniqueN(gene_symbol)), by = .(lineage, module, trend_class)][order(match(lineage, LIN), module)])

hdr("2 G04 spliceosome genes and overlap")
g4 <- m[module %in% c("CFuPN-G04", "CPN-G04")]
core <- c("SF3A1", "SF3B1", "DDX23", "SRRM1", "SRRM2", "SNRNP200", "PRPF8", "U2AF2", "SRSF1", "SRSF2", "SRSF3", "SRSF7", "TRA2B")
print(dcast(g4[gene_symbol %in% core, .N, by = .(gene_symbol, module)], gene_symbol ~ module, value.var = "N", fill = 0))
cat("hnRNP genes per G04:", paste(sapply(c("CFuPN-G04", "CPN-G04"), function(x)
  sprintf("%s %d (%s)", x, g4[module == x & grepl("^HNRNP", gene_symbol), uniqueN(gene_symbol)],
          paste(sort(unique(g4[module == x & grepl("^HNRNP", gene_symbol), gene_symbol])), collapse = " "))), collapse = "; "), "\n")
fish <- function(a, b, U) { a <- intersect(a, U); b <- intersect(b, U); k <- length(intersect(a, b))
  ft <- fisher.test(matrix(c(k, length(a) - k, length(b) - k, length(U) - length(a) - length(b) + k), 2), alternative = "greater")
  sprintf("shared %d of %d / %d (universe %d); expected %.0f; %.2f-fold; P %.1e", k, length(a), length(b), length(U),
          length(a) * length(b) / length(U), k / (length(a) * length(b) / length(U)), ft$p.value) }
Ug <- intersect(m[lineage == "CFuPN", gene_symbol], m[lineage == "CPN", gene_symbol])
Ui <- intersect(m[lineage == "CFuPN", transcript_id], m[lineage == "CPN", transcript_id])
cat("genes   :", fish(g4[module == "CFuPN-G04", gene_symbol], g4[module == "CPN-G04", gene_symbol], Ug), "\n")
cat("isoforms:", fish(g4[module == "CFuPN-G04", transcript_id], g4[module == "CPN-G04", transcript_id], Ui), "\n")

hdr("3 splicing regulators by module (isoforms)")
reg <- c("SRRM4", "RBFOX1", "RBFOX2", "RBFOX3", "NOVA1", "NOVA2", "CELF4", "ELAVL2", "ELAVL3", "ELAVL4", "PTBP1", "PTBP2", "QKI",
         "MBNL1", "MBNL2", "KHDRBS1")
r <- m[gene_symbol %in% reg, .(mods = paste(sprintf("%s(%s)", sub(".*-", "", module), trend_class), collapse = ", ")), by = .(gene_symbol, lineage)]
print(dcast(r, gene_symbol ~ lineage, value.var = "mods", fill = "-")[order(match(gene_symbol, reg))])
rc <- fread(file.path(RE, "exploration/regulator_targets/47d_regulator_gene_curves.csv"))
print(head(rc, 3)); cat("columns:", paste(names(rc), collapse = " "), "\n")

hdr("4 significant gene-class tiles (BH FDR < 0.05)")
gc <- fread(file.path(UPD, "module_gene_class_enrichment.csv"))
print(gc[fdr_mh < 0.05, .(module, class, OR = round(or_mh, 2), FDR = signif(fdr_mh, 2), n = n_class_in_module)][order(module, class)], nrows = 200)

hdr("5 CPN-G03 transcription factors")
tf <- fread(file.path(ROOT, "data/external/human_tfs_lambert2018/DatabaseExtract_v_1.01.csv"))
setnames(tf, make.unique(names(tf)))
tfsym <- tf[get(grep("^Is TF", names(tf), value = TRUE)[1]) == "Yes", get(grep("^HGNC symbol", names(tf), value = TRUE)[1])]
x <- m[module == "CPN-G03" & gene_symbol %in% tfsym][order(-mean_expression)]
cat(sprintf("%d TF genes: %s\n", uniqueN(x$gene_symbol), paste(unique(x$gene_symbol), collapse = " ")))

hdr("6 top GO terms per module (checkpoint used by D / S9)")
inp <- readRDS(file.path(RE, "GO_valid_tested_background/herring_style_lineage_specific_isoform_trends/checkpoints/lineage_specific_plot_inputs.rds"))
fs <- as.data.table(inp$functional_selected)
print(fs[, .SD[order(p.adjust)][1:min(.N, 4), .(source, Description, FDR = signif(p.adjust, 2), Count)], by = module][order(module)], nrows = 200)

hdr("7 sister pairs (49a) and structure vs chance (60b)")
p49 <- fread(file.path(SIS, "49a_pair_structure_all_pairs.csv"))
p49[, grp := fifelse(divergent, "divergent", pair_type)]
print(p49[, .N, by = grp][, pct := round(100 * N / sum(N), 1)][])
cat(sprintf("pairs %d; genes %d\n", nrow(p49), uniqueN(p49[[grep("gene", names(p49), value = TRUE)[1]]])))
print(dcast(p49[, .N, by = .(lineage, grp)], lineage ~ grp, value.var = "N")[, tot := `same-module` + `different-module` + divergent][,
  `:=`(pct_same = round(100 * `same-module` / tot, 1), pct_div = round(100 * divergent / tot, 1))][])
cat(sprintf("divergent share of different-module pairs: %.1f%%\n", 100 * p49[pair_type == "different-module", mean(divergent)]))
s60 <- fread(file.path(SIS, "60b_structure_vs_chance_8.csv"))
print(s60)

hdr("8 G-I examples (tradeSeq predictSmooth, 47 cache)")
cur <- readRDS(file.path(RE, "exploration/regulator_targets/cache/47_all_transcript_curves.rds"))
cat("curve object:", class(cur)[1], paste(dim(cur), collapse = " x "), "; first cols:", paste(head(colnames(cur), 3), collapse = " "), "\n")
man <- fread(file.path(TS, "full_isoform_input_manifest.csv"), select = c("transcript_id", "gene_symbol"))
EX <- list(list("HMGB1", "CPN", 2, c("ENST00000341423", "ENST00000405805", "ENST00000339872")),
           list("GPM6A", "CFuPN", 1, c("ENST00000393658", "ENST00000506894")),
           list("SRI", "Astroglia", 3, c("ENST00000265729", "ENST00000419179")))
strip <- function(x) sub("\\..*$", "", x)                                      # ids are ENST...version-GENE
for (e in EX) {
  cols <- grep(sprintf("^lineage%d_", e[[3]]), colnames(cur), value = TRUE)
  ids_gene <- intersect(man[gene_symbol == e[[1]], transcript_id], rownames(cur))
  M <- cur[ids_gene, cols, drop = FALSE]; gene <- colSums(M); n <- ncol(M); a <- 1:5; z <- (n - 4):n
  cat(sprintf("%s %s: gene %.2f -> %.2f (max %.2f at %.2f); %d fitted isoforms\n", e[[1]], e[[2]], mean(gene[a]), mean(gene[z]),
              max(gene), (which.max(gene) - 1) / (n - 1), length(ids_gene)))
  for (t in e[[4]]) { id <- ids_gene[strip(ids_gene) == t]; v <- M[id, ]
    cat(sprintf("   %s  %.2f -> %.2f (x%.2f; max %.2f at %.2f, min %.2f at %.2f); share %.0f%% -> %.0f%%\n", t, mean(v[a]), mean(v[z]),
                mean(v[z]) / mean(v[a]), max(v), (which.max(v) - 1) / (n - 1), min(v), (which.min(v) - 1) / (n - 1),
                100 * mean(v[a]) / mean(gene[a]), 100 * mean(v[z]) / mean(gene[z]))) }
}

hdr("9 PTBP1 / PTBP2 isoforms by lineage")
for (g in c("PTBP1", "PTBP2")) for (li in 1:3) {
  cols <- grep(sprintf("^lineage%d_", li), colnames(cur), value = TRUE); ids <- intersect(man[gene_symbol == g, transcript_id], rownames(cur))
  M <- cur[ids, cols, drop = FALSE]; n <- ncol(M); a <- 1:5; z <- (n - 4):n
  mm <- m[lineage == LIN[li] & transcript_id %in% ids, setNames(module, transcript_id)]
  cat(sprintf("%s %s: gene %.2f -> %.2f\n", g, LIN[li], mean(colSums(M)[a]), mean(colSums(M)[z])))
  for (id in ids) cat(sprintf("   %-28s %-16s %.3f -> %.3f\n", id, ifelse(is.na(mm[id]), "-", mm[id]), mean(M[id, a]), mean(M[id, z])))
}
