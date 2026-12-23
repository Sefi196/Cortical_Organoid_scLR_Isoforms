#!/usr/bin/env Rscript
# =============================================================================
# rw65 - wider search for INO80E-quality examples (2026-10-30). Starts from every risk isoform x disorder with an organoid switch (rw63
# rule: DTUrtle transcript q < 0.05 and |dIF| >= 10 points in that contrast) and scores independent lines of evidence:
#   L1 switch     |dIF| >= 20 points (the bar of the 62 validated switches)
#   L2 replicated every signed genetic row agrees in sign and there are >= 2 (rw54: isoTWAS adult / dev, Wen isoTWAS, Walker txTWAS, SMR, MR)
#   L3 strong Z   |lead Z| >= 5
#   L4 isoform    fine-mapping or colocalisation of the isoform itself (same disorder): FOCUS PIP >= 0.5 (Wen2024, Deng2025), Walker2019
#                 credible set, COLOC PP4 >= 0.8 with an isoQTL / txQTL (Wen2024 fetal, Goes2025, Deng2025), eCAVIAR CLPP >= 0.01 (Wen2024),
#                 or listed as a txQTL colocalisation by Mikkelsen2025 (no PP4 given)
#   L5 junction   GWAS - junction QTL colocalisation PP4 >= 0.8 (rw63 sources and liftover) for a junction that separates the risk isoform
#                 from its switch partner (used by exactly one of the two)
#   L6 ratio      the switch partner (the isoform of the gene whose share moves most the other way in the same contrast) is a risk isoform
#                 of the same disorder with the opposite sign: risk tracks the ratio between the two isoforms
#   L7 patients   post-mortem isoform change in the same disorder (DE_Adult_Isoform_Summary: Gandal2018 DTE/DTU, Akula2021, Goes2025;
#                 FDR < 0.05 where given) whose sign matches the genetic sign (Log2FC or dIF in cases, vs Z)
#   L8 fetal      Patowary et al. 2024 GZ vs CP switch (DTU q < 0.05) with the same sign as the organoid neuron - progenitor usage difference
#   L9 gene flat  gene unchanged in the switch contrast (DESeq2 padj > 0.05; rw63)
# Plus expression (risk isoform and gene reads over all pseudobulks) and the Ensembl biotype of risk isoform and partner.
# Outputs: output/risk_where_expressed/rw65_example_evidence_scan.csv. Run from the project root (~3 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl); library(GenomicRanges); library(rtracklayer) })
ROOT <- getwd(); RW <- file.path(ROOT, "output/risk_where_expressed"); PW <- file.path(ROOT, "data/external/patowary2024")
DB <- file.path(ROOT, "data/iso_risk/Splicing_Isoform_Database_16-3-26.xlsx")
# RW_GROUPS (2026-12-10, reviewer revision): "broad_v2" (default) = the 9 revised broad groups (code/broad_celltype_groups.R; 36 comparisons;
# rw19b cache; outputs *_broad_v2.csv); "old" = the 7 old lineages (21 contrasts; rw19 cache; original output names), unchanged.
RWG <- Sys.getenv("RW_GROUPS", "broad_v2"); stopifnot(RWG %in% c("broad_v2", "old")); SFX <- if (RWG == "old") "" else "_broad_v2"
# progenitor and projection-neuron groups for neu_minus_pro (L8 fetal sign check, Table S9 column)
NEU_G <- if (RWG == "old") c("Deep_layer", "Upper_layer") else c("DL_PN", "UL_PN")
PRO_G <- if (RWG == "old") c("Progenitors", "Neural_Progenitors") else c("aRG", "oRG", "IP")
GTF <- "data/ref_files/gencode.v47.annotation.gtf"; CHAIN <- file.path(ROOT, "data/external/ucsc/hg19ToHg38.over.chain")
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD"); TOL <- 2
base_id <- function(x) sub("\\..*", "", sub("-.*", "", x))
num <- function(x) suppressWarnings(as.numeric(x))
# 2026-12-10 (Fig 5 rebuild): risk lists + database read through code/risk_sources.R = WITHOUT Walker 2019; RISK_KEEP_WALKER=1 = the earlier
# output (kept as *_broad_v2_withWalker.csv)
source(file.path(ROOT, "code/risk_sources.R"))
rd <- function(s) read_risk_db(s, col_types = "text")

sw <- fread(file.path(RW, paste0("rw63_ino80e_criteria_scan", SFX, ".csv")))[, rid := base_id(risk_isoform)]
dirs <- fread(file.path(RW, "rw54_risk_isoform_direction.csv"))[, .(disorder, rid = tx, call, n_signed, z_lead, sources)]
sw <- merge(sw, dirs[, .(disorder, rid, call, n_signed, sources)], by = c("disorder", "rid"), all.x = TRUE)

# ---- partner, expression (rw19 pseudobulks; shares as rw63) ----
pb <- readRDS(file.path(RW, paste0("rw19_pb_risk_genes", SFX, ".rds")))[gene %in% sw$gene]
pb[, tot := sum(count), by = .(gene, organoid, group)]
sh <- pb[tot >= 20, .(share = mean(100 * count / tot)), by = .(feature, gene, group)]
reads <- pb[, .(reads = sum(count)), by = .(feature, gene)][, gene_reads := sum(reads), by = gene]
sw[, c("A", "B") := tstrsplit(contrast, "_vs_", fixed = TRUE)]
part <- rbindlist(lapply(seq_len(nrow(sw)), function(i) {
  r <- sw[i]; s <- dcast(sh[gene == r$gene & group %in% c(r$A, r$B)], feature ~ group, value.var = "share")
  if (!all(c(r$A, r$B) %in% names(s))) return(data.table(i = i, partner = NA_character_, partner_dIF = NA_real_))
  s[, d := get(r$A) - get(r$B)]; s <- s[feature != r$risk_isoform & sign(d) == -sign(r$dIF)][order(-abs(d))]
  data.table(i = i, partner = s$feature[1], partner_dIF = s$d[1]) }))
sw[, i := .I]; sw <- merge(sw, part, by = "i")
sw[, prid := base_id(partner)]
sw <- merge(sw, dirs[, .(disorder, prid = rid, partner_z = z_lead)], by = c("disorder", "prid"), all.x = TRUE)
sw <- merge(sw, reads[, .(risk_isoform = feature, risk_reads = reads, gene_reads)], by = "risk_isoform", all.x = TRUE)
neu <- sh[, .(neu_minus_pro = mean(share[group %in% NEU_G]) - mean(share[group %in% PRO_G])), by = feature]
sw <- merge(sw, neu[, .(risk_isoform = feature, neu_minus_pro)], by = "risk_isoform", all.x = TRUE)

# ---- L4 isoform-level fine-mapping / colocalisation ----
ci <- rbind(rd("CI_Adult_Isoform_Summary"), rd("CI_Dev_Isoform_Summary"), fill = TRUE)
ci[, rid := base_id(Transcript_ID)]
ci <- ci[rid %in% sw$rid]
ci[, dis := lapply(strsplit(Disease_Trait, "/"), function(v) intersect(v, DIS))]
ci <- ci[, .(dis = unlist(dis)), by = setdiff(names(ci), "dis")]
ci[, pass := fcase(Paper %in% c("Wen2024", "Deng2025") & !is.na(num(PIP_FOCUS)) & num(PIP_FOCUS) >= 0.5, sprintf("%s FOCUS PIP %.2f", Paper, num(PIP_FOCUS)),
                   Paper == "Walker2019" & In_Credible_Set %in% "1", "Walker2019 credible set",
                   !is.na(num(PP4_COLOC)) & num(PP4_COLOC) >= 0.8, sprintf("%s %s COLOC PP4 %.2f", Paper, Tissue_Dataset, num(PP4_COLOC)),
                   !is.na(num(CLPP)) & num(CLPP) >= 0.01, sprintf("Wen2024 %s eCAVIAR CLPP %.2f", Tissue_Dataset, num(CLPP)),
                   Paper == "Mikkelsen2025", "Mikkelsen2025 txQTL coloc", default = NA_character_)]
L4 <- ci[!is.na(pass), .(L4_evidence = paste(unique(pass), collapse = "; ")), by = .(disorder = dis, rid)]
sw <- merge(sw, L4, by = c("disorder", "rid"), all.x = TRUE)

# ---- L7 post-mortem patients ----
de <- rd("DE_Adult_Isoform_Summary")[, rid := base_id(Transcript_ID)][rid %in% sw$rid & Disease_Trait %in% DIS]
de[, chg := fifelse(!is.na(num(Log2FC)), num(Log2FC), num(dIF))]
de <- de[!is.na(chg) & (is.na(num(FDR)) | num(FDR) < 0.05)]
L7 <- de[, .(pm_sign = paste(unique(sign(chg)), collapse = ","), pm_sources = paste(unique(paste(Paper, Analysis_Method)), collapse = "; ")),
         by = .(disorder = Disease_Trait, rid)]
sw <- merge(sw, L7, by = c("disorder", "rid"), all.x = TRUE)

# ---- L8 fetal ----
s3 <- fread(file.path(PW, "TableS3_v3.tsv.gz"))[, rid := base_id(isoform_id)]
s3 <- unique(s3[grepl("^ENST", rid), .(rid, fetal_dIF = DTU_dIF, fetal_q = DTU_qval)], by = "rid")
sw <- merge(sw, s3, by = "rid", all.x = TRUE)

# ---- L5 junction colocalisation separating risk isoform and partner (rw63 sources) ----
goes_pp4 <- function(v) { n <- num(v); fifelse(grepl("^[0-9]+$", v) & n > 1, n / 1e15, n) }
J <- list()
x <- rd("Real2025_T4_junctionCOLOC")
J$real <- x[, .(source = "Real2025 junction QTL", disease = Disease, gene = gene_name, chr = sub("_.*", "", Junctions),
                js = as.integer(sub("^[^_]+_([0-9]+)_.*", "\\1", Junctions)), je = as.integer(sub(".*_([0-9]+)$", "\\1", Junctions)), pp4 = num(PPH4), build = "hg38")]
x <- rd("Lopes2022_T21_COLOC_sQTL")
J$lopes <- x[, .(source = paste("Lopes2022", QTL), disease, gene = QTL_Gene, chr = sub(":.*", "", QTL_junction),
                 js = as.integer(sub(".*:([0-9]+)-.*", "\\1", QTL_junction)), je = as.integer(sub(".*-([0-9]+)$", "\\1", QTL_junction)), pp4 = num(PP.H4.abf), build = "hg38")]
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
J <- rbindlist(J, fill = TRUE)[!is.na(js) & !is.na(je) & !is.na(pp4) & pp4 >= 0.5 & gene %in% sw$gene]
chain <- import.chain(CHAIN)
h19 <- J[build == "hg19"]
if (nrow(h19)) {
  lo <- function(pos) { g <- GRanges(h19$chr, IRanges(pos, pos)); l <- liftOver(g, chain)
    vapply(seq_along(l), function(i) if (length(l[[i]]) == 1) start(l[[i]]) else NA_integer_, 1L) }
  h19[, `:=`(js = lo(js), je = lo(je))]
  J <- rbind(J[build == "hg38"], h19[!is.na(js) & !is.na(je)])
}
tmp <- tempfile(); writeLines(sprintf('gene_name "%s";', unique(sw$gene)), tmp)
gx <- fread(cmd = sprintf("grep -P '\\texon\\t' %s | grep -F -f %s", GTF, tmp), header = FALSE, sep = "\t", select = c(1, 4, 5, 9), quote = "")
gx[, `:=`(gene = sub('.*gene_name "([^"]+)".*', "\\1", V9), rid = sub('.*transcript_id "(ENST[0-9]+).*', "\\1", V9))]
intr <- gx[order(rid, V4), .(chr = V1[1], ist = head(V5, -1) + 1, ien = tail(V4, -1) - 1), by = .(gene, rid)]
uses <- function(g, tx, chr, js, je) nrow(intr[gene == g & rid == tx & chr == chr & abs(ist - js) <= TOL & abs(ien - je) <= TOL]) > 0
L5 <- rbindlist(lapply(seq_len(nrow(sw)), function(i) {
  r <- sw[i]; j <- J[gene == r$gene & disease == r$disorder]
  if (!nrow(j) || is.na(r$prid)) return(NULL)
  j[, `:=`(in_risk = mapply(uses, gene, r$rid, chr, js, je), in_partner = mapply(uses, gene, r$prid, chr, js, je))]
  j <- j[in_risk != in_partner][order(-pp4)]
  if (!nrow(j)) return(NULL)
  data.table(i = r$i, L5_pp4 = j$pp4[1], L5_evidence = sprintf("%s PP4 %.2f (%s:%d-%d, used by %s)", j$source[1], j$pp4[1], j$chr[1], j$js[1], j$je[1],
                                                             fifelse(j$in_risk[1], "risk isoform", "partner")))
}))
sw <- merge(sw, L5, by = "i", all.x = TRUE)

# ---- biotypes ----
writeLines(unique(c(sw$rid, sw$prid[!is.na(sw$prid)])), tmp)
bt <- fread(cmd = sprintf("grep -P '\\ttranscript\\t' %s | grep -F -f %s", GTF, tmp), header = FALSE, sep = "\t", select = 9, quote = "")
bt <- bt[, .(rid = sub('.*transcript_id "(ENST[0-9]+).*', "\\1", V9), biotype = sub('.*transcript_type "([^"]+)".*', "\\1", V9),
             tname = sub('.*transcript_name "([^"]+)".*', "\\1", V9))]
sw <- merge(sw, bt[, .(rid, risk_name = tname, risk_biotype = biotype)], by = "rid", all.x = TRUE)
sw <- merge(sw, bt[, .(prid = rid, partner_name = tname, partner_biotype = biotype)], by = "prid", all.x = TRUE)

# ---- score ----
sw[, `:=`(L1 = abs(dIF) >= 20, L2 = !is.na(n_signed) & n_signed >= 2 & call %in% c("up", "down"), L3 = !is.na(z) & abs(z) >= 5,
          L4 = !is.na(L4_evidence), L5 = !is.na(L5_pp4) & L5_pp4 >= 0.8,
          L6 = !is.na(partner_z) & !is.na(z) & sign(partner_z) == -sign(z),
          L7 = !is.na(pm_sign) & !is.na(z) & pm_sign == as.character(sign(z)),
          L8 = !is.na(fetal_q) & fetal_q < 0.05 & !is.na(neu_minus_pro) & sign(fetal_dIF) == sign(neu_minus_pro),
          L9 = gene_flat %in% TRUE)]
sw[, score := L1 + L2 + L3 + L4 + L5 + L6 + L7 + L8 + L9]
sw[, signed := !is.na(z)]
# RW65_ALL=1 (2026-12-18): keep every switching risk isoform, signed or not (unsigned = colocalisation-only evidence; z and call blank),
# written to rw65_example_evidence_scan<SFX>_all.csv; default = signed only, as before
ALL <- Sys.getenv("RW65_ALL", "0") == "1"
out <- sw[signed == TRUE | ALL][order(-score, -abs(z), na.last = TRUE)][, .(disorder, gene, risk_name, risk_isoform, risk_biotype, contrast, dIF, tx_q, z, call, n_signed,
  partner_name, partner_biotype, partner_dIF = round(partner_dIF), partner_z = round(partner_z, 1), risk_reads = round(risk_reads), gene_reads = round(gene_reads),
  gene_padj, fetal_dIF, fetal_q = signif(fetal_q, 2), neu_minus_pro = round(neu_minus_pro, 1), L4_evidence, L5_evidence, pm_sign, pm_sources,
  L1, L2, L3, L4, L5, L6, L7, L8, L9, score, sources)]
fwrite(out, file.path(RW, paste0("rw65_example_evidence_scan", SFX, if (ALL) "_all" else "", ".csv")))
options(width = 260)
cat(sprintf("signed switch rows: %d (%d isoforms)\n", nrow(out), uniqueN(out$risk_isoform)))
print(table(score = out$score))
print(out[, lapply(.SD, sum), .SDcols = paste0("L", 1:9)])
print(head(out[, .(disorder, gene, risk_name, risk_biotype, contrast, dIF, z, n_signed, partner_name, partner_z, risk_reads, gene_padj, fetal_dIF,
                   L = paste0(fifelse(L1, "1", "."), fifelse(L2, "2", "."), fifelse(L3, "3", "."), fifelse(L4, "4", "."), fifelse(L5, "5", "."),
                              fifelse(L6, "6", "."), fifelse(L7, "7", "."), fifelse(L8, "8", "."), fifelse(L9, "9", ".")), score)], 40))
