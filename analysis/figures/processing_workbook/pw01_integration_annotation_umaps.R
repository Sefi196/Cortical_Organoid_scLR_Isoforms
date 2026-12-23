#!/usr/bin/env Rscript
# =============================================================================
# pw01 (2026-12-23) - panels for the code workbook's processing pages, drawn from the FINAL per-time-point objects (exported read-only by
# analysis/processing_checks/pc02_export_stage_metadata.R; nothing is re-run):
#   pw01_integration_<stage>.pdf : UMAP before integration (merged organoids) and after Harmony, cells coloured by organoid
#   pw01_annotation_<stage>.pdf  : Harmony UMAP coloured by subcluster (the IDs the annotation maps from) and by annotated cell type
#                                  (final names and colours as in Fig. 1D)
#   pw01_subcluster_to_celltype.csv : subcluster -> cell type (as annotated, as displayed), broad cell type, number of cells
# Run from the project root (~30 s): Rscript --vanilla analysis/figures/processing_workbook/pw01_integration_annotation_umaps.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork) })
ROOT <- "."
OUT_DIR_PW <- file.path(ROOT, "analysis/figures/processing_workbook")
source(file.path(ROOT, "code/broad_celltype_groups.R"))
# Fig. 1D palette and display names (analysis/figures/fig1/build_fig1DE_umaps_composition.R)
celltype_colours <- c("aRG" = "#00B2F3", "aRG (cycling)" = "#00A6FF", "Subcortical progenitors" = "#7B96FF", "oRG" = "#00BFC4", "IPs" = "#00BADE",
  "Progenitors neurons" = "#00C1A7", "CFuPNs" = "#DB8E00", "DL PNs" = "#C79800", "Preplate/Subplate Neurons" = "#AEA200", "Newborn CFuPNs" = "#8FAA00",
  "Newborn DL PNs" = "#64B200", "CPNs" = "#F8766D", "Newborn CPNs" = "#EC8239", "IN progenitors" = "#B385FF", "Immature IN" = "#D874FD",
  "oRG/Astroglia" = "#00B81B", "Astroglia" = "#00BD5C", "Oligo progenitors" = "#00C085", "Cajal-Retzius" = "#EF67EB", "CH" = "#FF6B94",
  "pre-delaminating Neural Crest" = "#8C8C8C", "Unknown" = "#C8C8C8")
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")
lab_of <- function(x) unname(ifelse(x %in% names(ct_lab), ct_lab[x], x))
ORG_COLS <- c("#1B9E77", "#D95F02", "#7570B3")
STAGES <- c(one_month = "1 month", three_month = "3 months", six_month = "6 months")

base_theme <- theme_void(base_size = 9) + theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.5),
  legend.position = "bottom", legend.title = element_blank(), plot.margin = margin(4, 4, 4, 4))
centres <- function(d, x, y, g) d[, .(x = median(get(x)), y = median(get(y))), by = g]
save_pdf <- function(p, f, w, h) { stopifnot(!file.exists(f)); ggsave(f, p, width = w, height = h, units = "mm", device = grDevices::cairo_pdf) }

map_rows <- list()
for (st in names(STAGES)) {
  d <- fread(file.path(ROOT, sprintf("analysis/processing_checks/pc02_cells_%s.csv", st)))
  oc <- setNames(ORG_COLS[seq_along(unique(d$organoid))], sort(unique(d$organoid)))
  d <- d[sample(.N)]                                                           # draw organoids in random order, not one on top
  pb <- ggplot(d, aes(umap1, umap2, colour = organoid)) + geom_point(size = 0.35, stroke = 0, alpha = 0.8) +
    scale_colour_manual(values = oc) + guides(colour = guide_legend(override.aes = list(size = 2.5))) +
    labs(title = "Before integration (organoids merged)") + base_theme
  pa <- ggplot(d, aes(harm1, harm2, colour = organoid)) + geom_point(size = 0.35, stroke = 0, alpha = 0.8) +
    scale_colour_manual(values = oc) + guides(colour = guide_legend(override.aes = list(size = 2.5))) +
    labs(title = "After Harmony integration") + base_theme
  save_pdf(pb | pa, file.path(OUT_DIR_PW, sprintf("pw01_integration_%s.pdf", st)), 170, 88)

  cs <- centres(d, "harm1", "harm2", "subcluster")
  ps <- ggplot(d, aes(harm1, harm2, colour = subcluster)) + geom_point(size = 0.35, stroke = 0, alpha = 0.8) +
    geom_text_repel(data = cs, aes(x, y, label = subcluster), colour = "black", size = 2.6, bg.colour = "white", bg.r = 0.15,
                    seed = 7, max.overlaps = Inf, min.segment.length = 0, segment.size = 0.2) +
    labs(title = "Clusters and subclusters") + base_theme + theme(legend.position = "none")
  d[, ct_disp := lab_of(celltype)]
  cc <- centres(d, "harm1", "harm2", "ct_disp")
  cols <- setNames(celltype_colours, lab_of(names(celltype_colours)))
  pc <- ggplot(d, aes(harm1, harm2, colour = ct_disp)) + geom_point(size = 0.35, stroke = 0, alpha = 0.8) +
    geom_text_repel(data = cc, aes(x, y, label = ct_disp), colour = "black", size = 2.6, bg.colour = "white", bg.r = 0.15,
                    seed = 7, max.overlaps = Inf, min.segment.length = 0, segment.size = 0.2) +
    scale_colour_manual(values = cols) + labs(title = "Annotated cell types") + base_theme + theme(legend.position = "none")
  save_pdf(ps | pc, file.path(OUT_DIR_PW, sprintf("pw01_annotation_%s.pdf", st)), 170, 85)

  m <- d[, .(cells = .N), by = .(subcluster, celltype)]
  m[, `:=`(time_point = STAGES[[st]], celltype_displayed = lab_of(celltype),
           broad_cell_type = ifelse(celltype %in% names(BROAD_MAP), BROAD_LAB[BROAD_MAP[celltype]], "Other"))]
  key <- function(x) sapply(strsplit(x, "_"), function(p) sum(as.numeric(p) * 1000^-(seq_along(p) - 1)))
  map_rows[[st]] <- m[order(key(subcluster))]
}
out <- file.path(OUT_DIR_PW, "pw01_subcluster_to_celltype.csv"); stopifnot(!file.exists(out))
fwrite(rbindlist(map_rows)[, .(time_point, subcluster, celltype_annotated = celltype, celltype_displayed, broad_cell_type, cells)], out)
cat("written:", paste(list.files(OUT_DIR_PW, pattern = "^pw01_"), collapse = ", "), "\n")
