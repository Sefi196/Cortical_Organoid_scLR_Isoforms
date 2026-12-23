#!/usr/bin/env Rscript
# =============================================================================
# rw73 - Table S9: risk isoforms whose usage switches between broad cell types (2026-11-02). Cited in the
# Draft 6 risk paragraph ("INO80E is one of 183 risk isoforms (163 genes; 107 isoforms for SCZ) ...") and in Methods "Risk isoform examples".
# Rows = rw65 (DTUrtle transcript q < 0.05 in >= 1 broad-cell-type comparison, >= 10 percentage-point change in mean organoid pseudobulk share,
# signed isoform-level association), one row per risk isoform x disorder (183 rows, 180 isoforms: RNASEH2C-203, REX1BD-203 and TACC3-215 are
# risk isoforms for two disorders), at the passing comparison with the smallest DTUrtle q (rw63). Added here:
#   usage in all 7 broad cell types (% of the gene's reads, organoid pseudobulks with gene >= 20 reads, mean over organoids; rw19 cache)
#   read check (rw69: % of reads in the gene carrying a junction used by only one of risk isoform / partner; checked pairs only)
#   locus crowding (genes with a signed isoform association for the same disorder within 500 kb, gene itself included; rw54 + GENCODE v47)
# The internal evidence score of rw65 (L1-L9) is left out; its ingredients are columns of their own.
# Outputs: output/sups/Table_S9_risk_isoform_usage_switches.csv + Table_S9_README.txt. Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages(library(data.table))
RW <- "output/risk_where_expressed"; OUTD <- "output/sups"; GTF <- "data/ref_files/gencode.v47.annotation.gtf"
# RW_GROUPS (2026-12-10, reviewer revision): "broad_v2" (default) = 9 revised broad groups, 36 comparisons, rw19b cache, rw63/rw65 *_broad_v2,
# output Table_S9_risk_isoform_usage_switches_broad_v2.csv; "old" = the 7 old lineages / 21 contrasts / original names (unchanged).
RWG <- Sys.getenv("RW_GROUPS", "broad_v2"); stopifnot(RWG %in% c("broad_v2", "old")); SFX <- if (RWG == "old") "" else "_broad_v2"
if (RWG == "old") {
  CT <- c("Progenitors", "Neural_Progenitors", "Deep_layer", "Upper_layer", "Interneurons", "Astroglia", "Oligo")
  CT_LAB <- c(Progenitors = "Progenitors", Neural_Progenitors = "Neural progenitors", Deep_layer = "Deep-layer neurons", Upper_layer = "Upper-layer neurons",
              Interneurons = "Interneurons", Astroglia = "Astroglia", Oligo = "Oligodendrocytes")
  N_CMP <- 21; PN_TXT <- "deep- and upper-layer neurons minus mean share in progenitors and neural progenitors"
} else {
  source("code/broad_celltype_groups.R"); CT <- BROAD_ORDER; CT_LAB <- BROAD_LAB
  N_CMP <- 36; PN_TXT <- "deep- and upper-layer PNs minus mean share in aRG, oRG and IPs"
}
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD")

# S9_ALL (2026-12-18): default "1" = every switching risk isoform (rw65 RW65_ALL=1 output), signed or not;
# "0" = only isoforms with a signed isoform-level association, as before (kept as Table_S9_*_signedonly.*)
S9_ALL <- Sys.getenv("S9_ALL", "1") == "1"
x <- fread(file.path(RW, paste0("rw65_example_evidence_scan", SFX, if (S9_ALL) "_all" else "", ".csv")))
if (RWG == "old") stopifnot(nrow(x) == 183, uniqueN(x$gene) == 163)
ab <- tstrsplit(x$contrast, "_vs_"); x[, `:=`(A = ab[[1]], B = ab[[2]], transcript_base = sub("\\..*", "", risk_isoform))]
stopifnot(all(c(x$A, x$B) %in% CT))

# usage per broad cell type
pb_all <- readRDS(file.path(RW, paste0("rw19_pb_risk_genes", SFX, ".rds")))[gene %in% x$gene]
pb_all[, tot := sum(count), by = .(gene, organoid, group)]
us <- pb_all[tot >= 20 & feature %in% x$risk_isoform, .(pct = round(mean(100 * count / tot), 1)), by = .(feature, group)]
usw <- dcast(us, feature ~ factor(group, levels = CT), value.var = "pct")
setnames(usw, CT, paste0("usage_pct_", CT))
x <- merge(x, usw, by.x = "risk_isoform", by.y = "feature", all.x = TRUE, sort = FALSE)

# read check (rw69 pairs, either order)
rc <- fread(file.path(RW, "rw69_read_resolvability.csv"))
rc <- rbind(rc[, .(risk_name = iso_a, partner_name = iso_b, pct_resolving)], rc[, .(risk_name = iso_b, partner_name = iso_a, pct_resolving)])
x <- merge(x, unique(rc, by = c("risk_name", "partner_name")), by = c("risk_name", "partner_name"), all.x = TRUE, sort = FALSE)

# locus crowding: genes with a signed isoform association for the same disorder within 500 kb
z <- fread(file.path(RW, "rw54_risk_isoform_direction.csv"))[!is.na(z_lead) | call %in% c("up", "down")]
x <- merge(x, z[, .(disorder, rid = tx, n_up)], by.x = c("disorder", "transcript_base"), by.y = c("disorder", "rid"), all.x = TRUE, sort = FALSE)
tx <- fread(cmd = sprintf("grep -P '\\ttranscript\\t' %s | cut -f1,4,5,9", GTF), header = FALSE, sep = "\t", col.names = c("chr", "start", "end", "attr"), quote = "")
tx[, `:=`(tx = sub('.*transcript_id "(ENST[0-9]+).*', "\\1", attr), gname = sub('.*gene_name "([^"]+)".*', "\\1", attr))][, attr := NULL]
zz <- merge(z[, .(tx, disorder)], tx, by = "tx")
gl <- tx[, .(chr = chr[1], start = min(start), end = max(end)), by = gname]
x[, signed_genes_500kb := vapply(seq_len(.N), function(i) { g <- gl[gname == gene[i]]; if (!nrow(g)) return(NA_integer_)
  zz[disorder == x$disorder[i] & chr == g$chr & end > g$start - 5e5 & start < g$end + 5e5, uniqueN(gname)] }, 1L)]

# tidy table
out <- x[, c(list(
  disorder = disorder, gene = gene, risk_isoform = risk_name, transcript_id = sub("\\..*", "", risk_isoform), biotype = risk_biotype,
  comparison = paste(CT_LAB[A], "vs", CT_LAB[B]),
  change_pct_points_A_minus_B = dIF, dtu_transcript_q = signif(tx_q, 3),
  lead_isoform_Z = z, risk_direction = fcase(call == "up", "risk raises", call == "down", "risk lowers", call == "mixed", "mixed", default = NA_character_),
  n_signed_associations = n_signed, n_signed_raising = n_up, association_sources = sources,
  partner_isoform = partner_name, partner_biotype = partner_biotype, partner_change_pct_points = partner_dIF, partner_lead_Z = partner_z,
  gene_DESeq2_padj_same_comparison = signif(gene_padj, 3), projection_neurons_minus_progenitors_pct_points = neu_minus_pro),
  .SD,
  list(fetal_GZ_CP_dIF_Patowary2024 = round(fetal_dIF, 3), fetal_q_Patowary2024 = signif(fetal_q, 3),
       finemapping_or_isoQTL_coloc = L4_evidence, junction_QTL_coloc = L5_evidence,
       postmortem_change_sign = pm_sign, postmortem_sources = pm_sources,
       reads_risk_isoform = risk_reads, reads_gene = gene_reads, read_check_pct_distinguishing = pct_resolving,
       signed_genes_same_disorder_within_500kb = signed_genes_500kb)),
  .SDcols = paste0("usage_pct_", CT)]
out[, disorder := factor(disorder, levels = DIS)]
out[, ord := abs(change_pct_points_A_minus_B)]; setorder(out, disorder, -ord); out[, ord := NULL]
for (cc in names(out)[vapply(out, is.character, TRUE)]) set(out, which(out[[cc]] == ""), cc, NA_character_)   # blank, not ""
dir.create(OUTD, showWarnings = FALSE)
fwrite(out, file.path(OUTD, paste0("Table_S9_risk_isoform_usage_switches", SFX, ".csv")), na = "")
print(out[, .(isoforms = .N, genes = uniqueN(gene)), by = disorder])
print(out[gene %in% c("INO80E", "CRELD2", "L3HYPDH", "CEBPZOS"), .(disorder, risk_isoform, comparison, change_pct_points_A_minus_B, lead_isoform_Z,
                                                               read_check_pct_distinguishing, signed_genes_same_disorder_within_500kb)])
if (RWG == "old") stopifnot(nrow(out) == 183, !anyNA(out$usage_pct_Progenitors[out$gene == "INO80E"]))
NS <- out[, .(n = .N), by = disorder][order(-n)]; MULTI <- out[, .N, by = risk_isoform][N > 1, risk_isoform]
COUNTS_TXT <- sprintf("%d rows = %d isoforms from %d genes (%s%s", nrow(out), uniqueN(out$transcript_id), uniqueN(out$gene),
  paste(NS$disorder, NS$n, collapse = ", "), if (length(MULTI)) sprintf(";\n%s %s risk isoforms for two disorders).", paste(MULTI, collapse = ", "),
  if (length(MULTI) == 1) "is a" else "are") else ").")
cat(COUNTS_TXT, "\n")

writeLines(c(
  "Table S9 | Risk isoforms with usage switches",
  "",
  if (S9_ALL) "Risk isoforms (all transcripts in the five disorders' risk lists, Table S6) whose share of their gene's reads differs between broad cell types:" else
  "Risk isoforms (all transcripts in the five disorders' risk lists, Table S6) whose share of their gene's reads differs between broad cell types and",
  if (S9_ALL) "every risk isoform was tested, whatever its type of genetic evidence (risk_direction and the Z columns are blank where the evidence has no sign," else
  "that have an isoform-level TWAS Z for the disorder (any size; it gives the predicted direction of risk; isoforms signed only by",
  paste0(if (S9_ALL) "e.g. colocalisation only): " else "Mendelian randomisation are not included): ", COUNTS_TXT, " A risk isoform is listed when DTUrtle gives a transcript-level"),
  sprintf("(stage-wise) q < 0.05 in at least one of the %d comparisons of broad cell types AND, in that same comparison, its mean share of the gene's reads", N_CMP),
  "differs by at least 10 percentage points (organoid x broad-cell-type pseudobulks with >= 20 reads for the gene, mean over organoids). One row per",
  "risk isoform and disorder, for the passing comparison with the smallest DTUrtle q. Rows are ordered by disorder, then by the size of the change.",
  "",
  "The fine-mapping, colocalisation, read-check and locus columns are descriptive; they were not used to select rows, only to choose the examples",
  "shown in Fig. 5F, G and Fig. S13.",
  "",
  "Walker et al. (2019) is not used (lists, Z values or colocalisations): its results are gene-level (TWAS / FOCUS on gene expression and",
  "intron splicing), and the transcript IDs on its rows were assigned when the risk database was built, not reported by the study.",
  "",
  "Columns",
  "disorder, gene, risk_isoform (GENCODE v47 transcript name), transcript_id, biotype (GENCODE v47 transcript type)",
  "comparison: the two broad cell types compared (A vs B)",
  "change_pct_points_A_minus_B: share of the gene's reads in A minus share in B, percentage points",
  "dtu_transcript_q: DTUrtle stage-wise transcript q value in that comparison",
  "lead_isoform_Z: lead signed isoform-level association (isoform TWAS Z); positive = higher risk predicts higher expression",
  "risk_direction: risk raises / lowers the predicted expression of this isoform (all signed associations agree), mixed = they disagree, blank = no signed association",
  "  (the lead Z then gives the direction used in the text; see n_signed_raising)",
  "n_signed_associations, n_signed_raising, association_sources: number of signed associations, how many of them have higher risk predicting",
  "  higher expression, and their sources (study, method, developing or adult brain model)",
  "partner_isoform, partner_biotype, partner_change_pct_points, partner_lead_Z: the isoform of the same gene whose share moves most in the",
  "  opposite direction in the same comparison, its change and, if it is itself a risk isoform for the disorder, its lead Z",
  "gene_DESeq2_padj_same_comparison: DESeq2 adjusted p for the gene in that comparison (Table S3)",
  paste0("projection_neurons_minus_progenitors_pct_points: mean share in ", PN_TXT),
  "usage_pct_<cell type>: mean share of the gene's reads in each broad cell type (blank, gene < 20 reads)",
  "fetal_GZ_CP_dIF_Patowary2024, fetal_q_Patowary2024: differential usage of the same transcript between germinal zones and cortical plate of",
  "  human fetal cortex (Patowary et al., 2024, Table S3); blank, not tested there",
  "finemapping_or_isoQTL_coloc: fine-mapping or colocalisation of the isoform itself (FOCUS PIP >= 0.5, credible set, COLOC PP4 >= 0.8 with an isoform",
  "  or transcript QTL, eCAVIAR CLPP >= 0.01, or Mikkelsen et al. transcript-QTL colocalisation)",
  "junction_QTL_coloc: splicing-QTL colocalisation (PP4 >= 0.8) for a junction used by exactly one of the risk isoform and its partner (junction in hg38,",
  "  matched to GENCODE v47 introns within 2 nt): source, PP4, junction, and which isoform uses it",
  "postmortem_change_sign, postmortem_sources: sign of a significant isoform change in post-mortem cortex for the same disorder, where reported",
  "reads_risk_isoform, reads_gene: total pseudobulk reads",
  "read_check_pct_distinguishing: for the pairs checked, % of primary reads in the gene (genome BAM of organoid 1A) that carry a splice junction",
  "  used by only one of the risk isoform and its partner; blank, not checked. Low values mean the split between the two isoforms rests on the",
  "  quantifier rather than on distinguishing reads",
  "signed_genes_same_disorder_within_500kb: genes with a signed isoform-level association for the same disorder within 500 kb (the gene included);",
  "  high values mark crowded loci in which the causal gene is uncertain",
  "",
  "Source: output/risk_where_expressed/rw65_example_evidence_scan.csv (analysis/iso_enrichment/risk_where_expressed/rw65_example_evidence_scan.R),",
  "formatted by rw73_table_S9_switches.R."), file.path(OUTD, paste0("Table_S9_README", SFX, ".txt")))
cat("Wrote", file.path(OUTD, paste0("Table_S9_risk_isoform_usage_switches", SFX, ".csv")), "+ README\n")
