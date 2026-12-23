#!/usr/bin/env Rscript
# =============================================================================
# Fig. S4B IsoVis input on the 9 broad cell types (2026-12-16). Fig. S4B's IsoVis heatmaps still show the OLD lineage groups
# (output/pseudobulk/all_isoforms_lineage_pseudobulk_mean_logCPM_for_isoviz.csv, 2026-07-03); these files replace that input.
#   * cells: the merged no-MT object (= Fig. 1 object, 9,613 cells); broad groups from code/broad_celltype_groups.R; "Other" cells
#     (subcortical progenitors, Cajal-Retzius, cortical hem, neural crest, unknown) left out, as in every broad-cell-type analysis;
#   * isoforms: every isoform in the object's isoform assay (223,447 = output/sqanti/no_mt_for_sqanti.gtf);
#   * pseudobulk = isoform counts summed over all cells of a broad type (all organoids and time points);
#     counts file rounded AFTER summing (Bambu counts are fractional; same choice as the DTU analyses);
#     CPM file = summed counts / the type's total isoform counts x 1e6 (unrounded sums), so types with many cells don't dominate;
#   * GTF = output/sqanti/no_mt_for_sqanti.gtf with gene_name added to every line (symbol from the object's feature names; novel
#     Bambu genes keep their ID), so genes can be searched by symbol in IsoVis. Transcript IDs identical to the matrices.
# Outputs (this folder): FigS4_isovis_broad_pseudobulk_counts.csv, FigS4_isovis_broad_pseudobulk_CPM.csv,
#   FigS4_isovis_isoforms_no_mt.gtf, FigS4_isovis_broad_cell_numbers.csv. Run from the project root (~10 min; loads the merged object).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(qs); library(SeuratObject) })
ROOT <- getwd(); OUT_DIR_S4 <- file.path(ROOT, "analysis/figures/figS4_isovis")
source(file.path(ROOT, "code/broad_celltype_groups.R"))
GTF_IN <- file.path(ROOT, "output/sqanti/no_mt_for_sqanti.gtf")

obj <- qread(file.path(ROOT, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"))
cat("assays:", paste(Assays(obj), collapse = ", "), "\n")
ISO <- intersect(c("iso", "ISO", "isoform", "Isoform"), Assays(obj))[1]; stopifnot(!is.na(ISO))
if (length(Layers(obj[[ISO]], search = "counts")) > 1) obj[[ISO]] <- JoinLayers(obj[[ISO]])
cnt <- as(LayerData(obj, assay = ISO, layer = "counts"), "CsparseMatrix")
md <- data.table(cell = colnames(obj), celltype = as.character(obj$celltype))
stopifnot(identical(colnames(cnt), md$cell), ncol(cnt) == 9613)
md[, broad := broad_group(celltype)]
cat("features:", nrow(cnt), "; first:", paste(head(rownames(cnt), 3), collapse = ", "), "\n")
rm(obj); invisible(gc())

keep <- md$broad != "Other"
f <- factor(md$broad[keep], levels = BROAD_ORDER)
pb <- as.matrix(cnt[, keep] %*% t(fac2sparse(f)))
colnames(pb) <- BROAD_LAB[levels(f)]
stopifnot(abs(sum(pb) - sum(cnt[, keep])) < 1e-6 * sum(pb))
ncell <- md[keep, .N, by = broad][match(BROAD_ORDER, broad)][, .(broad_cell_type = BROAD_LAB[broad], cells = N,
                                                                 total_isoform_counts = round(colSums(pb)))]
print(ncell); stopifnot(sum(ncell$cells) == sum(keep))

# feature name -> GTF transcript_id (Seurat features are "<transcript>-<gene symbol>" or bare IDs)
fid <- rownames(pb)
gtf <- fread(GTF_IN, sep = "\t", header = FALSE, quote = "", col.names = c("seqname", "source", "feature", "start", "end", "score",
                                                                            "strand", "frame", "attr"))
gtf[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]
gtf[, gene_id := sub('.*gene_id "([^"]+)".*', "\\1", attr)]
tx <- unique(gtf[feature == "transcript", transcript_id])
txd <- gsub("_", "-", tx)                                  # Seurat turns "_" into "-" in feature names (e.g. _PAR_Y)
cand <- sub("^(ENST[0-9]+\\.[0-9]+|BambuTx[0-9]+)-.*$", "\\1", fid)
tid <- tx[match(ifelse(fid %in% txd, fid, cand), txd)]
miss <- which(is.na(tid))                                  # e.g. PAR_Y IDs: longest GTF ID that prefixes the feature name
if (length(miss)) tid[miss] <- vapply(fid[miss], function(x) { h <- which(startsWith(x, paste0(txd, "-")) | x == txd)
  if (length(h)) tx[h[which.max(nchar(txd[h]))]] else NA_character_ }, "")
stopifnot(!anyNA(tid), !anyDuplicated(tid), setequal(tid, tx))
sym <- substring(fid, nchar(gsub("_", "-", tid)) + 2); sym[sym == ""] <- NA
cat(sprintf("matched %d features to %d GTF transcripts; %d with a gene symbol\n", length(fid), length(tx), sum(!is.na(sym))))

cpm <- t(t(pb) / colSums(pb)) * 1e6
out_counts <- data.table(transcript_id = tid, round(pb))
out_cpm <- data.table(transcript_id = tid, signif(cpm, 5))
setorder(out_counts, transcript_id); setorder(out_cpm, transcript_id)
fwrite(out_counts, file.path(OUT_DIR_S4, "FigS4_isovis_broad_pseudobulk_counts.csv"))
fwrite(out_cpm, file.path(OUT_DIR_S4, "FigS4_isovis_broad_pseudobulk_CPM.csv"))
fwrite(ncell, file.path(OUT_DIR_S4, "FigS4_isovis_broad_cell_numbers.csv"))

# GTF with gene_name (gene symbol of the transcript's gene; a gene keeps one name)
g2s <- unique(data.table(transcript_id = tid, sym = sym)[gtf[feature == "transcript", .(transcript_id, gene_id)], on = "transcript_id"][
  !is.na(sym), .(gene_id, sym)])[, .(gene_name = sym[1], n_names = uniqueN(sym)), by = gene_id]
cat("genes with >1 symbol among their isoforms:", g2s[n_names > 1, .N], "\n")
gtf <- g2s[, .(gene_id, gene_name)][gtf, on = "gene_id"]
gtf[is.na(gene_name), gene_name := gene_id]
gtf[, attr := paste0(sub(";\\s*$", "", attr), sprintf('; gene_name "%s";', gene_name))]
fwrite(gtf[, .(seqname, source, feature, start, end, score, strand, frame, attr)], file.path(OUT_DIR_S4, "FigS4_isovis_isoforms_no_mt.gtf"),
       sep = "\t", col.names = FALSE, quote = FALSE)
cat("Wrote", file.path(OUT_DIR_S4, c("FigS4_isovis_broad_pseudobulk_counts.csv", "FigS4_isovis_broad_pseudobulk_CPM.csv",
                                     "FigS4_isovis_isoforms_no_mt.gtf", "FigS4_isovis_broad_cell_numbers.csv")), sep = "\n")
