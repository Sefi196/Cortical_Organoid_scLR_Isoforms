#!/usr/bin/env Rscript
# =============================================================================
# rw51 - GO enrichment of the parent genes of each disorder's risk isoforms (2026-10-29).
#   genes      parent genes of every risk transcript of the disorder (All tabs, base ENST -> GENCODE v47 gene), found in the atlas or not
#   universe   the atlas's entire gene set: the genes of all 223,447 atlas isoforms (annotated via v47, novel via their gene label), plus
#              any risk gene the atlas lacks (counted in the log)
#   GO         exactly the Fig 3 / Fig 4 module method: clusterProfiler::enrichGO, org.Hs.eg.db, ENTREZID (SYMBOL, then ENSEMBL), BP / MF /
#              CC separately, BH, minGSSize 10, maxGSSize 1000
#   plain GO only; n_loci = separate loci among a
#   term's risk genes (genes within 1 Mb merged), reported in the table only
# Outputs: output/risk_where_expressed/rw51_go_all_terms.csv (every tested term, all disorders and ontologies), rw51_go_gene_lists.csv
# Run from the project root (~3 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl); library(clusterProfiler); library(org.Hs.eg.db) })
ROOT <- getwd(); OUT <- file.path(ROOT, "output/risk_where_expressed")
# 2026-12-18: risk lists read through code/risk_sources.R (Walker 2019 excluded; RISK_KEEP_WALKER=1 restores it). Old outputs: *_withWalker.csv
source(file.path(ROOT, "code/risk_sources.R"))
WB <- file.path(ROOT, "data/iso_risk/isoform_level_corroborated_hits_10-4-26.xlsx")
GTF <- "data/ref_files/gencode.v47.annotation.gtf"
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD"); ONT <- c("BP", "MF", "CC"); LOCUS_BP <- 1e6
base_enst <- function(x) sub("^(ENST[0-9]+).*", "\\1", x)

# ---- v47 transcripts -> genes (+ gene positions for the locus count) ----
gtx <- fread(cmd = sprintf("awk -F'\\t' '$3==\"transcript\"' %s | cut -f1,4,9", GTF), header = FALSE, sep = "\t", col.names = c("chr", "start", "a"))
gtx[, `:=`(tx = sub('.*transcript_id "([^".]+).*', "\\1", a), ensg = sub('.*gene_id "([^".]+).*', "\\1", a),
          sym = sub('.*gene_name "([^"]+)".*', "\\1", a))][, a := NULL]
gpos <- gtx[, .(chr = chr[1], start = min(start), n_tx = .N, sym = sym[1]), by = ensg]

# ---- universe: every gene of the atlas ----
iso <- fread(file.path(OUT, "rw22_atlas_isoform_expression.csv.gz"))[, label := sub("^[^-]+-", "", feature)]
iso[, ensg := fifelse(grepl("^ENST", feature), gtx$ensg[match(base_enst(feature), gtx$tx)],
                      fifelse(grepl("^ENSG[0-9]+$", label), label, gpos$ensg[match(label, gpos$sym)]))]
stopifnot(!anyNA(iso[grepl("^ENST", feature), ensg]))
cat(sprintf("atlas: %s isoforms, %s gene labels, %s v47 genes (%s novel isoforms with no v47 gene)\n", format(nrow(iso), big.mark = ","),
            format(uniqueN(iso$label), big.mark = ","), format(uniqueN(iso$ensg, na.rm = TRUE), big.mark = ","), sum(is.na(iso$ensg))))

# ---- risk genes ----
rk <- rbindlist(lapply(DIS, function(d) {
  x <- read_risk_tab(paste0(d, "_All"))
  data.table(disorder = d, tx = unique(base_enst(x$Transcript_ID)))
}))
rk[, ensg := gtx$ensg[match(tx, gtx$tx)]]
wb_gene <- rbindlist(lapply(DIS, function(d) read_risk_tab(paste0(d, "_All"))[, .(tx = base_enst(Transcript_ID), wb = sub("\\..*", "", Ensembl_Gene_ID))]))
rk[is.na(ensg), ensg := wb_gene$wb[match(tx, wb_gene$tx)]]                  # transcripts retired before v47: the workbook's gene
cat("risk transcripts without a gene:", sum(is.na(rk$ensg)), "\n")
rk <- unique(rk[!is.na(ensg), .(disorder, ensg)])

uni_ensg <- union(unique(na.omit(iso$ensg)), rk$ensg)
cat(sprintf("risk genes not in the atlas (added to the universe): %s\n",
            paste(rk[!ensg %in% iso$ensg, .N, by = disorder][, sprintf("%s %d", disorder, N)], collapse = ", ")))

# ---- ENSG -> ENTREZ: symbol first (as Fig 3 / 4), then Ensembl ID ----
g <- data.table(ensg = uni_ensg)[, sym := gpos$sym[match(ensg, gpos$ensg)]]
m1 <- unique(as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(na.omit(g$sym)), keytype = "SYMBOL",
                                                                   columns = "ENTREZID")))[!is.na(ENTREZID)])
m2 <- unique(as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = g$ensg, keytype = "ENSEMBL",
                                                                   columns = "ENTREZID")))[!is.na(ENTREZID)])
g <- merge(g, m1[, .(sym = SYMBOL, e1 = ENTREZID)][!duplicated(sym)], by = "sym", all.x = TRUE)
g <- merge(g, m2[, .(ensg = ENSEMBL, e2 = ENTREZID)][!duplicated(ensg)], by = "ensg", all.x = TRUE)
g[, entrez := fifelse(!is.na(e1), e1, e2)]
g <- g[!is.na(entrez)]
universe <- unique(g$entrez)
cat(sprintf("universe: %s Entrez genes\n", format(length(universe), big.mark = ",")))
rk <- merge(rk, g[, .(ensg, entrez, sym)], by = "ensg")
fwrite(rk[, .(disorder, ensg, entrez, symbol = sym)], file.path(OUT, "rw51_go_gene_lists.csv"))
print(rk[, .(risk_genes_with_entrez = uniqueN(entrez)), by = disorder])

# ---- loci: genes within LOCUS_BP of each other on a chromosome form one locus ----
n_loci <- function(ids) {
  p <- gpos[match(g$ensg[match(ids, g$entrez)], ensg), .(chr, start)][!is.na(chr)][order(chr, start)]
  if (!nrow(p)) return(NA_integer_)
  p[, new := c(TRUE, diff(start) > LOCUS_BP), by = chr][, sum(new)]
}

res <- rbindlist(lapply(ONT, function(ont) {
  rbindlist(lapply(DIS, function(d) {
    ids <- unique(rk[disorder == d, entrez])
    e <- enrichGO(gene = ids, universe = universe, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = ont, pvalueCutoff = 1,
                  pAdjustMethod = "BH", qvalueCutoff = 1, minGSSize = 10, maxGSSize = 1000, readable = FALSE)
    r <- as.data.table(as.data.frame(e))
    if (!nrow(r)) return(NULL)
    r[, `:=`(disorder = d, ontology = ont, n_list = length(ids),
             n_loci = vapply(strsplit(geneID, "/"), n_loci, 1L),
             genes = vapply(strsplit(geneID, "/"), function(v) paste(g$sym[match(v, g$entrez)], collapse = "/"), ""))]
    cat(sprintf("%s %s: %d terms tested, %d FDR < 0.05\n", d, ont, nrow(r), sum(r$p.adjust < 0.05)))
    r[, .(disorder, ontology, ID, Description, Count, n_list, GeneRatio, BgRatio, FoldEnrichment, pvalue, p.adjust, n_loci, genes)]
  }))
}))
setorder(res, disorder, ontology, p.adjust)
fwrite(res, file.path(OUT, "rw51_go_all_terms.csv"))
cat("\ntop BP terms per disorder (FDR < 0.05):\n")
print(res[ontology == "BP" & p.adjust < 0.05, head(.SD, 6), by = disorder][
  , .(disorder, Description, Count, FE = round(FoldEnrichment, 2), fdr = signif(p.adjust, 2), n_loci)])
cat("wrote rw51 outputs\n")
