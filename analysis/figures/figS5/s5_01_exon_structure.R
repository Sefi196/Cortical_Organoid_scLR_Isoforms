#!/usr/bin/env Rscript
# =============================================================================
# Fig S5 stage 1: novel-exon structure (a few minutes; no Seurat object).
#
# Novel exon loci are taken as-is from analysis/novel_exons_enrich/novel_exon_enrich.qmd
# (6,800 reduced loci: query exons overlapping no GENCODE v47 exon on either strand).
#
#   loci      position of each locus: internal in at least one isoform, or terminal only;
#             internal loci split into microexons (< 50 nt) and longer exons
#   isoforms  every novel (BambuTx) isoform: internal novel exon / terminal novel exon only /
#             splice-different only (no novel exon), with its SQANTI category
#   features  internal exons of three kinds, unique coordinates:
#               novel internal exons (from BambuTx isoforms, overlapping a novel locus)
#               annotated internal exons (ENST isoforms in the no-MT GTF)
#               annotated cassette-like exons (annotated internal exons lying inside an intron
#               of another annotated isoform of the same gene)
#             length, length divisible by 3, and splice-site dinucleotides (hg38)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(BSgenome.Hsapiens.UCSC.hg38)
})

ROOT_DIR <- "."
OUT_DIR_S5 <- file.path(ROOT_DIR, "analysis/figures/figS5")
GTF <- file.path(ROOT_DIR, "output/sqanti/no_mt_for_sqanti.gtf")
EXON_DIR <- file.path(ROOT_DIR, "output/exon_enrich/no_mt")
MICRO_NT <- 50

# ---- exons of every isoform, with position --------------------------------------------------------
ex <- fread(cmd = sprintf("awk -F'\\t' '$3==\"exon\"' %s", GTF), header = FALSE, sep = "\t",
            select = c(1, 4, 5, 7, 9), col.names = c("chr", "start", "end", "strand", "attr"))
ex[, `:=`(tx = sub('.*transcript_id "([^"]+)".*', "\\1", attr),
          gene_id = sub('.*gene_id "([^"]+)".*', "\\1", attr))][, attr := NULL]
setorder(ex, tx, start)
ex[, `:=`(idx = seq_len(.N), n_exons = .N), by = tx]
ex[, position := fifelse(n_exons == 1, "Single-exon", fifelse(idx == 1 | idx == n_exons, "Terminal", "Internal"))]
ex[, novel_tx := grepl("^BambuTx", tx)]
message("exons: ", nrow(ex), " in ", uniqueN(ex$tx), " isoforms")

# ---- novel loci -> novel exons of novel isoforms ---------------------------------------------------
loci <- as.data.table(readRDS(file.path(EXON_DIR, "novel_reduced_df.rds")))
loci[, locus := seq_len(.N)]
stopifnot(nrow(loci) == 6800)
loci_gr <- GRanges(loci$seqnames, IRanges(loci$start, loci$end))
nex <- ex[novel_tx == TRUE]
hits <- findOverlaps(GRanges(nex$chr, IRanges(nex$start, nex$end)), loci_gr, ignore.strand = TRUE)
nov <- cbind(nex[queryHits(hits)], locus = subjectHits(hits))

locus_pos <- nov[, .(internal_any = any(position == "Internal"), single_any = any(position == "Single-exon")), by = locus]
loci <- merge(loci, locus_pos, by = "locus", all.x = TRUE)
loci[, length := end - start + 1]
loci[, class := fcase(
  is.na(internal_any), "Unmatched",
  internal_any & length < MICRO_NT, "Internal microexon",
  internal_any, "Internal exon",
  default = "Terminal only")]
message("loci by class:"); print(loci[, .N, by = class])
fwrite(loci[, .(locus, chr = seqnames, start, end, strand, length, class)],
       file.path(OUT_DIR_S5, "s5_novel_exon_loci.csv"))

# ---- novel isoforms by class -------------------------------------------------------------------------
sq <- fread(file.path(ROOT_DIR, "output/sqanti/remove_unknownstrand_classification_no_mt.txt"),
            select = c("isoform", "structural_category"))
micro_novel <- as.data.table(readRDS(file.path(EXON_DIR, "micro_novel_df.rds")))
iso <- data.table(tx = unique(ex[novel_tx == TRUE, tx]))
iso_nov <- nov[, .(internal = any(position == "Internal"), any_novel = TRUE), by = tx]
iso <- merge(iso, iso_nov, by = "tx", all.x = TRUE)
iso[is.na(any_novel), `:=`(any_novel = FALSE, internal = FALSE)]
iso[, class := fifelse(!any_novel, "Splice-different only",
                       fifelse(internal, "Internal novel exon", "Terminal novel exon only"))]
iso[, novel_microexon := tx %in% micro_novel$transcript_id]
iso <- merge(iso, sq, by.x = "tx", by.y = "isoform", all.x = TRUE)
iso[, sqanti := fcase(structural_category == "novel_in_catalog", "NIC",
                      structural_category == "novel_not_in_catalog", "NNC",
                      is.na(structural_category), "Not classified",
                      default = "Other")]
message("novel isoforms: ", nrow(iso)); print(iso[, .N, by = .(class)][order(-N)])
print(dcast(iso[, .N, by = .(sqanti, class)], sqanti ~ class, value.var = "N", fill = 0))
fwrite(iso[, .(tx, class, novel_microexon, sqanti)], file.path(OUT_DIR_S5, "s5_novel_isoform_classes.csv"))

# ---- internal exon features --------------------------------------------------------------------------
novel_int <- unique(nov[position == "Internal", .(chr, start, end, strand)])
ann <- ex[novel_tx == FALSE]
ann_int <- unique(ann[position == "Internal", .(chr, start, end, strand, gene_id)])

# cassette-like: annotated internal exon inside an intron of another annotated isoform of the same gene
introns <- ann[order(tx, start), .(chr = chr[1], strand = strand[1], gene_id = gene_id[1],
                                   istart = head(end, -1) + 1L, iend = tail(start, -1) - 1L), by = tx]
introns <- introns[iend >= istart]
h <- findOverlaps(GRanges(ann_int$chr, IRanges(ann_int$start, ann_int$end), strand = ann_int$strand),
                  GRanges(introns$chr, IRanges(introns$istart, introns$iend), strand = introns$strand),
                  type = "within")
same_gene <- ann_int$gene_id[queryHits(h)] == introns$gene_id[subjectHits(h)]
ann_int[, cassette := seq_len(.N) %in% queryHits(h)[same_gene]]

feat <- rbind(
  novel_int[, .(chr, start, end, strand, set = "Novel internal")],
  unique(ann_int[, .(chr, start, end, strand)])[, set := "Annotated internal"],
  unique(ann_int[cassette == TRUE, .(chr, start, end, strand)])[, set := "Annotated cassette"]
)
feat <- feat[chr %in% seqlevels(BSgenome.Hsapiens.UCSC.hg38) & strand %in% c("+", "-")]
feat[, length := end - start + 1L]
feat[, in_frame := length %% 3 == 0]

dinuc <- function(s, e, strand) as.character(getSeq(BSgenome.Hsapiens.UCSC.hg38,
                                                     GRanges(feat$chr, IRanges(s, e), strand = strand)))
plus <- feat$strand == "+"
feat[, acceptor := dinuc(fifelse(plus, start - 2L, end + 1L), fifelse(plus, start - 1L, end + 2L), strand)]
feat[, donor    := dinuc(fifelse(plus, end + 1L, start - 2L), fifelse(plus, end + 2L, start - 1L), strand)]
feat[, canonical := acceptor == "AG" & donor %in% c("GT", "GC")]
feat[, microexon := length < MICRO_NT]

summ <- feat[, .(n = .N, median_length = as.numeric(median(length)), pct_micro = 100 * mean(microexon),
                 pct_in_frame = 100 * mean(in_frame), pct_canonical = 100 * mean(canonical),
                 pct_GT_AG = 100 * mean(acceptor == "AG" & donor == "GT")), by = set]
print(summ)
fwrite(feat, file.path(OUT_DIR_S5, "s5_internal_exon_features.csv"))
message("written stage-1 tables to ", OUT_DIR_S5)
