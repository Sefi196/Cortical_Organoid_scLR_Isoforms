#!/usr/bin/env Rscript
# =============================================================================
# Fig 2 with the REVISED broad cell-type groups (reviewer response, 2026-12-09; code/broad_celltype_groups.R: aRG, oRG, IP, preplate,
# deep-layer PNs, upper-layer PNs, interneurons, astroglia, OPC; Other excluded). Stage 1 (slow part, loads the Seurat object once):
#   1. Fig 2E markers: FindAllMarkers by broad group on the RNA and iso assays, same settings as f2v2_05_lineage_markers.R
#      (wilcox, only.pos, max.cells.per.ident = 500, Seurat v5 default thresholds, p_val_adj < 0.05) + the shared gene universe
#      (genes with reads in the RNA assay AND >= 1 isoform with reads in the iso assay).
#   2. Fig 2F input: pseudobulk counts per organoid x broad group (sum of raw counts, = Seurat AggregateExpression) for RNA and iso,
#      with cells per pseudobulk, cached for the DESeq2 stage (f2b_02_deseq2.R). Summing once for all groups gives the same matrices as
#      the old per-contrast subset + AggregateExpression (code/DGE_DTE_deseq2.R).
# Object: merged no-MT object (= Fig 1 object), 9,613 cells -> 9,211 after dropping Other.
# Output: analysis/figures/fig2/fig2_broad_v2/f2b_{gene,iso}_markers.csv, f2b_marker_gene_universe.csv,
#         output/DE_broad_v2_no_mt/pseudobulk_cache.rds
# Run from the project root (~10 min):  Rscript analysis/figures/fig2/fig2_broad_v2/f2b_01_markers_and_pseudobulk.R
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(qs); library(data.table); library(Matrix) })
ROOT <- getwd(); OUT_DIR_F2B <- file.path(ROOT, "analysis/figures/fig2/fig2_broad_v2"); dir.create(OUT_DIR_F2B, showWarnings = FALSE)
DE_DIR_F2B <- file.path(ROOT, "output/DE_broad_v2_no_mt"); dir.create(DE_DIR_F2B, showWarnings = FALSE)
source(file.path(ROOT, "code/broad_celltype_groups.R"))
t0 <- Sys.time(); tick <- function(msg) message(sprintf("[%5.1f min] %s", as.numeric(difftime(Sys.time(), t0, units = "mins")), msg))

obj <- qread(file.path(ROOT, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"))
stopifnot(ncol(obj) == 9613, all(c("celltype", "orig.ident") %in% colnames(obj@meta.data)))
obj$broad <- broad_group(obj$celltype)
obj <- subset(obj, subset = broad != "Other")
obj$broad <- factor(obj$broad, levels = BROAD_ORDER)
Idents(obj) <- "broad"
obj[["RNA"]] <- JoinLayers(obj[["RNA"]]); obj[["iso"]] <- JoinLayers(obj[["iso"]])
tick(sprintf("object loaded: %d cells", ncol(obj))); print(table(Idents(obj)))

rna_counts <- LayerData(obj, assay = "RNA", layer = "counts")
iso_counts <- LayerData(obj, assay = "iso", layer = "counts")

# ---- pseudobulk cache (organoid x broad group) ----
key <- paste(obj$orig.ident, obj$broad, sep = "|")
keys <- sort(unique(key))
ind <- sparseMatrix(i = seq_along(key), j = match(key, keys), x = 1, dims = c(length(key), length(keys)), dimnames = list(NULL, keys))
pb_meta <- data.table(pb = keys, sample = sub("\\|.*$", "", keys), group = sub("^.*\\|", "", keys), n_cells = as.integer(table(key)[keys]))
pb_rna <- as.matrix(rna_counts %*% ind); pb_iso <- as.matrix(iso_counts %*% ind)
stopifnot(all.equal(sum(pb_rna), sum(rna_counts)), all.equal(sum(pb_iso), sum(iso_counts)))
saveRDS(list(meta = pb_meta, rna = pb_rna, iso = pb_iso, groups = BROAD_ORDER, built = Sys.time()), file.path(DE_DIR_F2B, "pseudobulk_cache.rds"))
fwrite(pb_meta, file.path(DE_DIR_F2B, "pseudobulk_cell_counts.csv"))
tick(sprintf("pseudobulk cache written: %d organoid x group pseudobulks (%d with >= 50 cells)", nrow(pb_meta), sum(pb_meta$n_cells >= 50)))

# ---- shared gene universe ----
genes_rna <- rownames(rna_counts)[Matrix::rowSums(rna_counts) > 0]
genes_iso <- unique(sub("^[^-]+-", "", rownames(iso_counts)[Matrix::rowSums(iso_counts) > 0]))
universe <- intersect(genes_rna, genes_iso)
fwrite(data.table(gene = universe), file.path(OUT_DIR_F2B, "f2b_marker_gene_universe.csv"))
message(sprintf("genes with reads: RNA %d | iso parents %d | shared universe %d", length(genes_rna), length(genes_iso), length(universe)))
rm(rna_counts, iso_counts, ind); invisible(gc())

# ---- markers ----
DefaultAssay(obj) <- "RNA"
gm <- as.data.table(FindAllMarkers(obj, assay = "RNA", test.use = "wilcox", only.pos = TRUE, max.cells.per.ident = 500))[p_val_adj < 0.05]
fwrite(gm, file.path(OUT_DIR_F2B, "f2b_gene_markers.csv")); tick(sprintf("gene markers: %d", nrow(gm)))
DefaultAssay(obj) <- "iso"
im <- as.data.table(FindAllMarkers(obj, assay = "iso", test.use = "wilcox", only.pos = TRUE, max.cells.per.ident = 500))[p_val_adj < 0.05]
fwrite(im, file.path(OUT_DIR_F2B, "f2b_iso_markers.csv")); tick(sprintf("isoform markers: %d", nrow(im)))
