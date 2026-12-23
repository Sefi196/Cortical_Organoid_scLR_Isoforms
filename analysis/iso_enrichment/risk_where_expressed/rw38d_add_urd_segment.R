#!/usr/bin/env Rscript
# =============================================================================
# rw38d - add the URD tree segment of each cell to the scDRS input (output/risk_where_expressed/scdrs/input/obs.csv), so rw38 can
# also group by lineage segment (2026-10-29).
#   scope    Fig 3 / rw09 rule: query_seurat_FINAL.rds `urd_in_scope`, assigned `matched_segment`, `matched_segment_conf` >= 0.4,
#            organoid known (7,645 cells). Every other cell gets "out_of_scope" (scDRS group columns cannot hold NA); the figure drops it.
#   segments Root | Neuronal trunk, CFuPN, CPN | Glial trunk, Astroglia, GlialPrec
#   pseudotime  (2026-10-29, for rw44) `urd_pseudotime` = query_seurat `matched_pseudotime` (global URD scale, never rescaled per
#            lineage; [[urd-pseudotime-scale-and-tradeseq]]) for the in-scope cells, NA otherwise.
# Rewrites obs.csv in place with new `urd_segment` and `urd_pseudotime` columns (idempotent). Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(SeuratObject) })
ROOT <- getwd()
OBS <- file.path(ROOT, "output/risk_where_expressed/scdrs/input/obs.csv")
PATH_QUERY <- file.path(ROOT, "output/uzquiano_label_transfer_new/query_seurat_FINAL.rds")
SEG_CONF_THRESHOLD <- 0.4
SEGMENT_LABELS <- c("1" = "Astroglia", "2" = "CFuPN", "3" = "CPN", "4" = "GlialPrec",
                    "5" = "Neuronal_trunk", "6" = "Glial_trunk", "7" = "Root")

obs <- fread(OBS)
for (v in intersect(c("urd_segment", "urd_pseudotime"), names(obs))) obs[, (v) := NULL]
md <- readRDS(PATH_QUERY)@meta.data
in_scope <- md$urd_in_scope & !is.na(md$matched_segment) & md$matched_segment_conf >= SEG_CONF_THRESHOLD & !is.na(md$sample)
in_scope[is.na(in_scope)] <- FALSE
seg <- data.table(cell = rownames(md)[in_scope], urd_segment = unname(SEGMENT_LABELS[as.character(md$matched_segment[in_scope])]),
                  urd_pseudotime = md$matched_pseudotime[in_scope])
stopifnot(!anyNA(seg$urd_segment), !anyNA(seg$urd_pseudotime), !anyDuplicated(seg$cell))
cat(sprintf("in-scope cells in query object: %d; matched to obs.csv: %d of %d obs cells\n",
            nrow(seg), sum(seg$cell %in% obs$cell), nrow(obs)))
obs <- merge(obs, seg, by = "cell", all.x = TRUE, sort = FALSE)[match(fread(OBS, select = "cell")$cell, cell)]
obs[is.na(urd_segment), urd_segment := "out_of_scope"]
print(obs[, .(.N, pt_min = round(min(urd_pseudotime), 3), pt_median = round(median(urd_pseudotime), 3), pt_max = round(max(urd_pseudotime), 3)), by = urd_segment][order(pt_median)])
print(dcast(obs[urd_segment != "out_of_scope", .N, by = .(organoid, urd_segment)], organoid ~ urd_segment, fill = 0))
fwrite(obs, OBS)
cat("wrote", OBS, "\n")
