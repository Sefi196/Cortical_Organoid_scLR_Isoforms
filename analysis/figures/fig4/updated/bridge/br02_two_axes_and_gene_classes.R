#!/usr/bin/env Rscript
# br02 - do divergent sisters diverge on BOTH axes? (2026-10-21; header idea "Translation and RNA-binding/splicing genes deploy
#   lineage-restricted isoforms").
# The Fig 4 tau runs over all seven URD segments, so it mixes STAGE (root / trunks vs branch tips) with LINEAGE (which branch).
# Divergent pairs often put the faller at the root or a trunk, so part of their Fig 4 specificity is the time axis seen on the tree.
#   1 Between lineages only: tau over the four branch tips (seg1 Astroglia, seg2 CFuPN, seg3 CPN, seg4 GlialPrec), for each
#     isoform and its gene (sum of the gene's isoforms in the Fig 4 table); tip advantage = isoform tip-tau - gene tip-tau.
#     Risers and fallers of divergent vs same-module pairs (bridge_lineage_matched_pairs.csv), and whether the two sisters peak
#     in different branch tips.
#   2 Gene level: genes with a divergent pair (any lineage) - do they also have a lineage-specific (Fig 4 right-tail) isoform,
#     compared with other genes with >= 2 dynamic isoforms? Mantel-Haenszel over isoforms-per-gene bin x expression quintile.
#   3 Gene classes (as Fig 3D: TF, RBP, Splicing, Ribosomal, Cell cycle, Synapse) among genes with a lineage-specific isoform
#     and among genes with a divergent pair, vs all genes of the Fig 4 table, Mantel-Haenszel over the same strata (plain GO
#     favours isoform-rich genes; this asks the same question with isoform number held fixed).
# Output: br02_tip_specificity.csv, br02_gene_level.csv, br02_gene_classes.csv (this folder); printed summary.
suppressPackageStartupMessages({ library(data.table); library(org.Hs.eg.db) })
ROOT <- "."
SIS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis/exploration/sister_isoforms")
OUT <- file.path(ROOT, "analysis/figures/fig4/updated/bridge")
f4 <- fread(file.path(ROOT, "analysis/figures/fig4/updated/fig4_specificity_groups_annotated.csv"))
f4[, right := grepl("right tail", specificity_group)]
TIPS <- c("mean_expr_seg1_Astroglia_branch", "mean_expr_seg2_CFuPN_branch", "mean_expr_seg3_CPN_branch", "mean_expr_seg4_GlialPrec_branch")
OWN <- c(Astroglia = 1L, CFuPN = 2L, CPN = 3L, GlialPrec = 4L)
tau <- function(m) { m <- pmax(m, 0); mx <- apply(m, 1, max); ifelse(mx > 0, rowSums(1 - m / mx) / (ncol(m) - 1), NA_real_) }
iso_tip <- as.matrix(f4[, ..TIPS]); gene_tip <- rowsum(iso_tip, f4$gene_symbol)
f4[, `:=`(tau_tip = tau(iso_tip), tau_tip_gene = tau(gene_tip[gene_symbol, , drop = FALSE]), top_tip = max.col(iso_tip, "first"))]
f4[, tip_adv := tau_tip - tau_tip_gene]

# ── 1 between lineages ──
pr <- fread(file.path(ROOT, "analysis/figures/fig3/updated/bridge_lineage_matched_pairs.csv"))
cat("pair sets:", paste(names(table(pr$set)), table(pr$set), collapse = "; "), "\n")
k <- f4[, .(transcript_id, tip_adv, top_tip)]
pr <- merge(pr, setnames(copy(k), c("riser", "tip_adv_r", "top_tip_r")), by = "riser")
pr <- merge(pr, setnames(copy(k), c("faller", "tip_adv_f", "top_tip_f")), by = "faller")
pr[, `:=`(riser_own_tip = top_tip_r == OWN[lineage], diff_tip = top_tip_r != top_tip_f)]
tip <- pr[, .(pairs = .N, riser_tip_adv_med = median(tip_adv_r), faller_tip_adv_med = median(tip_adv_f),
              pct_riser_tip_adv_ge_0.2 = 100 * mean(tip_adv_r >= 0.2), pct_faller_tip_adv_ge_0.2 = 100 * mean(tip_adv_f >= 0.2),
              pct_riser_peaks_own_tip = 100 * mean(riser_own_tip), pct_sisters_peak_different_tips = 100 * mean(diff_tip)), by = set]
w <- function(x, y) signif(wilcox.test(x, y)$p.value, 2)
d <- pr[set == "Divergent"]; s <- pr[set == "Same module"]
cat(sprintf("riser tip advantage divergent vs same-module: P %.1e; faller: P %.1e; different tips: Fisher P %.1e\n",
            w(d$tip_adv_r, s$tip_adv_r), w(d$tip_adv_f, s$tip_adv_f),
            fisher.test(table(factor(pr[set %in% c("Divergent", "Same module"), set]), pr[set %in% c("Divergent", "Same module"), diff_tip]))$p.value))
fwrite(tip, file.path(OUT, "br02_tip_specificity.csv")); print(tip, digits = 3)

# ── strata shared by 2 and 3 ──
g <- f4[, .(n_iso = .N, expr = sum(mean_expression), has_right = any(right)), by = gene_symbol]
g[, stratum := paste(cut(n_iso, c(0, 1, 2, 4, 9, Inf)), cut(frank(expr) / .N, seq(0, 1, 0.2), include.lowest = TRUE))]
mh <- function(x, y, st) {
  t <- table(factor(x, c(TRUE, FALSE)), factor(y, c(TRUE, FALSE)), st)
  t <- t[, , apply(t, 3, function(z) all(rowSums(z) > 0) && all(colSums(z) > 0)), drop = FALSE]
  r <- mantelhaen.test(t, exact = FALSE); c(or = unname(r$estimate), p = r$p.value)
}

# ── 2 gene level ──
p49 <- fread(file.path(SIS, "49a_pair_structure_all_pairs.csv"))
div_genes <- unique(p49[divergent == TRUE, gene_symbol]); sis_genes <- unique(p49$gene_symbol)
gl <- g[gene_symbol %in% sis_genes][, divergent := gene_symbol %in% div_genes]
r2 <- mh(gl$divergent, gl$has_right, gl$stratum)
gene_level <- gl[, .(genes = .N, pct_with_lineage_specific_isoform = 100 * mean(has_right)), by = divergent][, `:=`(mh_or = r2[1], mh_p = r2[2])]
fwrite(gene_level, file.path(OUT, "br02_gene_level.csv")); print(gene_level, digits = 3)

# ── 3 gene classes (as module_gene_class_compute.R) ──
hg <- fread(file.path(ROOT, "data/external_annotation/hgnc/hgnc_complete_set.txt"), quote = "", colClasses = "character")
hg[, names(hg) := lapply(.SD, function(x) gsub('"', "", x))]
syms <- unique(rbind(hg[, .(hgnc_id, s = symbol)], hg[prev_symbol != "", .(s = unlist(strsplit(prev_symbol, "|", fixed = TRUE))), by = hgnc_id]))
go_ez <- function(id) unique(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = id, keytype = "GOALL", columns = "ENTREZID"))$ENTREZID)
ribo <- hg[grepl("(^|\\|)(L|S) ribosomal proteins($|\\|)", gene_group), hgnc_id]
tf <- fread(file.path(ROOT, "data/external/human_tfs_lambert2018/DatabaseExtract_v_1.01.csv"))
tf <- tf[get(grep("^Is TF", names(tf), value = TRUE)[1]) == "Yes", get(grep("^Ensembl ID", names(tf), value = TRUE)[1])]
rbp <- as.data.table(readxl::read_excel(file.path(ROOT, "RBP_lists/Gerstberger_2014_RBP_census_S3.xls"), sheet = "RBP table"))$`gene id`
ids <- list(TF = hg[ensembl_gene_id %in% tf, hgnc_id], RBP = setdiff(hg[ensembl_gene_id %in% rbp, hgnc_id], ribo),
            Splicing = hg[entrez_id %in% go_ez("GO:0000398"), hgnc_id], Ribosomal = ribo,
            `Cell cycle` = hg[entrez_id %in% go_ez("GO:0007049"), hgnc_id], Synapse = hg[entrez_id %in% go_ez("GO:0045202"), hgnc_id])
gg <- g[gene_symbol %in% syms$s]
cls <- rbindlist(lapply(names(ids), function(k) {
  incls <- gg$gene_symbol %in% syms[hgnc_id %in% ids[[k]], s]
  rbind(data.table(set = "genes with a lineage-specific isoform", class = k, n = sum(gg$has_right & incls),
                   pct_in = 100 * mean(incls[gg$has_right]), pct_rest = 100 * mean(incls[!gg$has_right]),
                   or_unadj = unname(fisher.test(table(gg$has_right, incls))$estimate),
                   or_mh = mh(gg$has_right, incls, gg$stratum)[1], p_mh = mh(gg$has_right, incls, gg$stratum)[2]),
        data.table(set = "genes with a divergent pair", class = k, n = sum(gg$gene_symbol %in% div_genes & incls),
                   pct_in = 100 * mean(incls[gg$gene_symbol %in% div_genes]), pct_rest = 100 * mean(incls[!gg$gene_symbol %in% div_genes]),
                   or_unadj = unname(fisher.test(table(gg$gene_symbol %in% div_genes, incls))$estimate),
                   or_mh = mh(gg$gene_symbol %in% div_genes, incls, gg$stratum)[1], p_mh = mh(gg$gene_symbol %in% div_genes, incls, gg$stratum)[2]))
}))
cls[, fdr_mh := p.adjust(p_mh, "BH")]
fwrite(cls, file.path(OUT, "br02_gene_classes.csv")); print(cls[order(set, class)], digits = 3)
