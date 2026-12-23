#!/usr/bin/env Rscript
# =============================================================================
# rw63 - which risk isoforms meet the INO80E criteria? (2026-10-30).
#   1 switch      DTUrtle transcript q (stageR) < 0.05 in >= 1 of the 21 broad-cell-type contrasts (rw19 cache) AND |dIF| >= MIN_DIF points
#                 in that contrast (organoid pseudobulk shares, gene >= 20 reads, mean over organoids; rw19_pb)
#   2 direction   a signed lead isoform-level Z for that disorder (rw54: isoTWAS / transcript TWAS)
#   3 splice      the disorder's GWAS signal colocalises with a QTL for a splice junction that the risk isoform uses (GENCODE v47 introns,
#                 coordinates matched within 2 nt) - "unique": no other GENCODE isoform of the gene uses it; "vs canonical": the canonical
#                 isoform does not use it. Sources (Splicing_Isoform_Database_16-3-26.xlsx): Real2025_T4_junctionCOLOC (hg38), Lopes2022_T21
#                 (microglia sQTL, hg38), Goes2025 sACC / amygdala splice COLOC (MDD, hg38; PPH4 stored without its decimal point -> / 1e15),
#                 Wen2024_COLOC_sQTL (fetal sQTL, hg19), Choudhury2024_S3b (hg19; PP.H4 in %), Walker2019_S4 splicing panels (hg19; COLOC.PP4);
#                 hg19 lifted to hg38 with UCSC hg19ToHg38 (data/external/ucsc). PP4 >= 0.8 = strong, >= 0.5 = suggestive.
#   secondary     gene unchanged in the switch contrast (DESeq2 padj > 0.05); canonical isoform a risk isoform of the opposite sign
# Outputs: output/risk_where_expressed/rw63_ino80e_criteria_scan.csv (every risk isoform x disorder passing 1) and _summary.csv.
# Run from the project root (~3 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl); library(GenomicRanges); library(rtracklayer) })
ROOT <- getwd(); RW <- file.path(ROOT, "output/risk_where_expressed"); DB <- file.path(ROOT, "data/iso_risk/Splicing_Isoform_Database_16-3-26.xlsx")
GTF <- "data/ref_files/gencode.v47.annotation.gtf"; CHAIN <- file.path(ROOT, "data/external/ucsc/hg19ToHg38.over.chain")
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD"); MIN_DIF <- 10; TOL <- 2
# RW_GROUPS (2026-12-10, reviewer revision): "broad_v2" (default) = the 9 revised broad groups (code/broad_celltype_groups.R; 36 comparisons;
# rw19b cache; outputs *_broad_v2.csv); "old" = the 7 old lineages (21 contrasts; rw19 cache; original output names), unchanged.
RWG <- Sys.getenv("RW_GROUPS", "broad_v2"); stopifnot(RWG %in% c("broad_v2", "old")); SFX <- if (RWG == "old") "" else "_broad_v2"
DE_GRP <- file.path(ROOT, if (RWG == "old") "output/DE_lineage_no_mt" else "output/DE_broad_v2_no_mt")
base_id <- function(x) sub("\\..*", "", sub("-.*", "", x))
# 2026-12-10 (Fig 5 rebuild): risk lists + database read through code/risk_sources.R = WITHOUT Walker 2019; RISK_KEEP_WALKER=1 = the earlier
# output (kept as *_broad_v2_withWalker.csv)
source(file.path(ROOT, "code/risk_sources.R"))

# ---- risk isoforms (workbook All tabs) ----
risk <- rbindlist(lapply(DIS, function(d) data.table(disorder = d, rid = unique(base_id(read_risk_tab(paste0(d, "_All"))$Transcript_ID)))))

# ---- 1 DTUrtle switches with an organoid-level shift ----
dtu <- readRDS(file.path(RW, paste0("rw19_dtu_fdr_risk_genes", SFX, ".rds")))[, rid := base_id(feature)]
dtu <- dtu[rid %in% risk$rid & !is.na(tx_q) & tx_q < 0.05]
pb <- readRDS(file.path(RW, paste0("rw19_pb_risk_genes", SFX, ".rds")))
pb[, tot := sum(count), by = .(gene, organoid, group)]
sh <- pb[tot >= 20, .(share = mean(100 * count / tot)), by = .(feature, group)]
dtu <- merge(dtu, sh[, .(feature, A = group, sA = share)], by = c("feature", "A"))
dtu <- merge(dtu, sh[, .(feature, B = group, sB = share)], by = c("feature", "B"))
dtu[, dIF := sA - sB]
sw <- dtu[abs(dIF) >= MIN_DIF][order(tx_q)][, .SD[1], by = .(feature, rid, gene)]          # best contrast per isoform
sw <- merge(sw, risk, by = "rid", allow.cartesian = TRUE)
cat(sprintf("risk isoforms with a DTUrtle switch (q < 0.05, |dIF| >= %d): %d isoforms / %d genes\n", MIN_DIF, uniqueN(sw$rid), uniqueN(sw$gene)))

# ---- 2 direction ----
z <- fread(file.path(RW, "rw54_risk_isoform_direction.csv"))[, .(disorder, rid = tx, z_lead)]
sw <- merge(sw, z, by = c("disorder", "rid"), all.x = TRUE)

# ---- 3 splice-junction colocalisation ----
rd <- function(s) read_risk_db(s, col_types = "text")
num <- function(x) suppressWarnings(as.numeric(x))
J <- list()
x <- rd("Real2025_T4_junctionCOLOC")
J$real <- x[, .(source = "Real2025 junction QTL", disease = Disease, gene = gene_name, chr = sub("_.*", "", Junctions),
                js = as.integer(sub("^[^_]+_([0-9]+)_.*", "\\1", Junctions)), je = as.integer(sub(".*_([0-9]+)$", "\\1", Junctions)), pp4 = num(PPH4), build = "hg38")]
x <- rd("Lopes2022_T21_COLOC_sQTL")
J$lopes <- x[, .(source = paste("Lopes2022", QTL), disease, gene = QTL_Gene, chr = sub(":.*", "", QTL_junction),
                 js = as.integer(sub(".*:([0-9]+)-.*", "\\1", QTL_junction)), je = as.integer(sub(".*-([0-9]+)$", "\\1", QTL_junction)), pp4 = num(PP.H4.abf), build = "hg38")]
goes_pp4 <- function(v) { n <- num(v); fifelse(grepl("^[0-9]+$", v) & n > 1, n / 1e15, n) }      # decimal point lost in the sheet
for (s in c("Goes2025_COLOC_sACC_splice", "Goes2025_COLOC_amyg_splice")) {
  x <- rd(s)
  J[[s]] <- x[, .(source = sub("_COLOC_", " ", sub("_splice", " splice QTL", s)), disease = "MDD", gene = Symbol, chr = sub(":.*", "", leafcutID),
                  js = as.integer(sub("^[^:]+:([0-9]+):.*", "\\1", leafcutID)), je = as.integer(sub("^[^:]+:[0-9]+:([0-9]+):.*", "\\1", leafcutID)),
                  pp4 = goes_pp4(PPH4abf), build = "hg38")]
}
x <- rd("Wen2024_COLOC_sQTL")
J$wen <- x[, .(source = paste("Wen2024", QTL), disease = fifelse(grepl("SCZ", GWAS), "SCZ", fifelse(grepl("BIP|BD", GWAS), "BD", fifelse(grepl("MDD|MD", GWAS), "MDD",
                                                                 fifelse(grepl("ASD|aut", GWAS), "ASD", fifelse(grepl("ADHD", GWAS), "ADHD", GWAS))))),
               gene = GeneSymbol, chr = paste0("chr", sub(":.*", "", file)), js = as.integer(sub("^[^:]+:([0-9]+):.*", "\\1", file)),
               je = as.integer(sub("^[^:]+:[0-9]+:([0-9]+):.*", "\\1", file)), pp4 = num(PP4), build = "hg19")]
x <- rd("Choudhury2024_S3b_sQTL")
J$chou <- x[, .(source = "Choudhury2024 sQTL", disease = fifelse(grepl("SCZ", GWAS_INFO), "SCZ", GWAS_INFO), gene = sQTL_gene, chr = sub(":.*", "", sQTL_intron),
                js = as.integer(sub(".*:([0-9]+)-.*", "\\1", sQTL_intron)), je = as.integer(sub(".*-([0-9]+)$", "\\1", sQTL_intron)), pp4 = num(PP.H4) / 100, build = "hg19")]
x <- rd("Walker2019_S4_sQTL_TWAS")
J$walker <- x[grepl("splicing", PANEL), .(source = paste("Walker2019", PANEL), disease = Trait, gene = Gene, chr = paste0("chr", CHR),
                                           js = as.integer(`gene/intron start`), je = as.integer(`gene/intron end`), pp4 = num(COLOC.PP4), build = "hg19")]
J <- rbindlist(J, fill = TRUE)[!is.na(js) & !is.na(je) & !is.na(pp4) & gene %in% sw$gene]
chain <- import.chain(CHAIN)
h19 <- J[build == "hg19"]
if (nrow(h19)) {
  lo <- function(pos) { g <- GRanges(h19$chr, IRanges(pos, pos)); l <- liftOver(g, chain)
    vapply(seq_along(l), function(i) if (length(l[[i]]) == 1) start(l[[i]]) else NA_integer_, 1L) }
  h19[, `:=`(js = lo(js), je = lo(je), build = "hg38 (lifted)")]
  J <- rbind(J[build == "hg38"], h19[!is.na(js) & !is.na(je)])
}
cat(sprintf("junction coloc rows for switch genes: %d (%d genes)\n", nrow(J), uniqueN(J$gene)))

# GENCODE introns of these genes
tmp <- tempfile(); writeLines(sprintf('gene_name "%s";', unique(J$gene)), tmp)
gx <- fread(cmd = sprintf("grep -P '\\texon\\t' %s | grep -F -f %s", GTF, tmp), header = FALSE, sep = "\t", select = c(1, 4, 5, 9), quote = "")
gx[, `:=`(gene = sub('.*gene_name "([^"]+)".*', "\\1", V9), rid = sub('.*transcript_id "(ENST[0-9]+).*', "\\1", V9))]
intr <- gx[order(rid, V4), .(chr = V1[1], ist = head(V5, -1) + 1, ien = tail(V4, -1) - 1), by = .(gene, rid)]
canon <- fread(cmd = sprintf("grep -P '\\ttranscript\\t' %s | grep -F -f %s | grep -F Ensembl_canonical", GTF, tmp), header = FALSE, sep = "\t", select = 9, quote = "")
canon <- canon[, .(gene = sub('.*gene_name "([^"]+)".*', "\\1", V9), canon_rid = sub('.*transcript_id "(ENST[0-9]+).*', "\\1", V9))]
J[, k := .I]
users <- rbindlist(lapply(seq_len(nrow(J)), function(i) { h <- intr[gene == J$gene[i] & chr == J$chr[i] & abs(ist - J$js[i]) <= TOL & abs(ien - J$je[i]) <= TOL]
  data.table(k = i, rids = list(unique(h$rid)), n_use = uniqueN(h$rid)) }))
J <- merge(J, users, by = "k")

# per risk isoform x disorder: best junction coloc that the risk isoform uses (same disease)
sw <- merge(sw, canon, by = "gene", all.x = TRUE)
best <- rbindlist(lapply(seq_len(nrow(sw)), function(i) {
  r <- sw[i]; j <- J[gene == r$gene & disease == r$disorder & vapply(rids, function(x) r$rid %in% x, TRUE)]
  if (!nrow(j)) return(data.table(i = i, coloc_pp4 = NA_real_, coloc_source = NA_character_, junction = NA_character_, unique = NA, vs_canon = NA))
  j[, `:=`(unique = n_use == 1, vs_canon = vapply(rids, function(x) !(r$canon_rid %in% x), TRUE))]
  j <- j[order(-vs_canon, -pp4)][1]
  data.table(i = i, coloc_pp4 = j$pp4, coloc_source = j$source, junction = sprintf("%s:%d-%d", j$chr, j$js, j$je), unique = j$unique, vs_canon = j$vs_canon) }))
sw[, i := .I]; sw <- merge(sw, best, by = "i")

# ---- secondary: gene unchanged; canonical risk isoform of the opposite sign ----
dirs <- list.dirs(DE_GRP, recursive = FALSE, full.names = FALSE)
gq <- rbindlist(lapply(unique(sw$contrast), function(ct) { ab <- strsplit(ct, "_vs_")[[1]]; f <- intersect(c(ct, paste(rev(ab), collapse = "_vs_")), dirs)[1]
  if (is.na(f)) return(NULL); fread(file.path(DE_GRP, f, "RNA_full_results.csv"))[feature %in% sw$gene, .(contrast = ct, gene = feature, gene_padj = padj)] }))
sw <- merge(sw, gq, by = c("contrast", "gene"), all.x = TRUE)
sw <- merge(sw, z[, .(disorder, canon_rid = rid, z_canon = z_lead)], by = c("disorder", "canon_rid"), all.x = TRUE)
sw[, `:=`(c1 = TRUE, c2 = !is.na(z_lead), c3_strong = !is.na(coloc_pp4) & coloc_pp4 >= 0.8 & vs_canon %in% TRUE,
          c3_sugg = !is.na(coloc_pp4) & coloc_pp4 >= 0.5 & vs_canon %in% TRUE, gene_flat = !is.na(gene_padj) & gene_padj > 0.05,
          canon_opposite = !is.na(z_canon) & !is.na(z_lead) & sign(z_canon) == -sign(z_lead))]
out <- sw[order(-c3_strong, -c3_sugg, -c2, -abs(z_lead))][, .(disorder, gene, risk_isoform = feature, contrast, dIF = round(dIF), tx_q = signif(tx_q, 2),
  z = round(z_lead, 1), coloc_pp4 = round(coloc_pp4, 2), coloc_source, junction, junction_unique = unique, not_in_canonical = vs_canon,
  gene_padj = signif(gene_padj, 2), z_canonical = round(z_canon, 1), c2, c3_strong, c3_sugg, gene_flat, canon_opposite)]
fwrite(out, file.path(RW, paste0("rw63_ino80e_criteria_scan", SFX, ".csv")))
summ <- out[, .(isoforms = uniqueN(risk_isoform), with_direction = uniqueN(risk_isoform[c2]), plus_coloc_sugg = uniqueN(risk_isoform[c2 & c3_sugg]),
                plus_coloc_strong = uniqueN(risk_isoform[c2 & c3_strong]), strong_and_gene_flat = uniqueN(risk_isoform[c2 & c3_strong & gene_flat]),
                all_incl_canon_opposite = uniqueN(risk_isoform[c2 & c3_strong & gene_flat & canon_opposite])), by = disorder]
summ <- rbind(summ, out[, .(disorder = "any", isoforms = uniqueN(risk_isoform), with_direction = uniqueN(risk_isoform[c2]), plus_coloc_sugg = uniqueN(risk_isoform[c2 & c3_sugg]),
                            plus_coloc_strong = uniqueN(risk_isoform[c2 & c3_strong]), strong_and_gene_flat = uniqueN(risk_isoform[c2 & c3_strong & gene_flat]),
                            all_incl_canon_opposite = uniqueN(risk_isoform[c2 & c3_strong & gene_flat & canon_opposite]))])
fwrite(summ, file.path(RW, paste0("rw63_ino80e_criteria_summary", SFX, ".csv")))
options(width = 250); print(summ)
cat("\nIsoforms with a signed association and a colocalised junction not used by the canonical (PP4 >= 0.5):\n")
print(out[c2 & c3_sugg])
