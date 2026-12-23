#!/usr/bin/env Rscript
# Supplementary table for the temporal isoform modules,
# matching Fig S9 (same modules, same order, same GO results). Four sheets:
#   README    what each sheet and column means
#   Modules   one row per module: lineage, display order (as Fig S9: by the position of the module curve's maximum), trend
#             class, isoforms, genes, peak, dominant cell state and its share, top three GO terms
#   Isoforms  one row per isoform per lineage module, with gene, GENCODE v47 transcript name and type (annotated isoforms;
#             novel Bambu isoforms marked novel), tradeSeq association FDR, fitted amplitude, detection and distance to the
#             module mean. No SQANTI-derived coding or UTR columns.
#   GO_terms  every GO term with BH FDR < 0.05 per module (BP, MF, CC; background = genes with a valid association test in that
#             lineage), with the genes behind it
# Input: GO_valid_tested_background checkpoint (lineage_specific_plot_inputs.rds) and its 08 table; GENCODE v47 transcript lines.
# Output: TableS_temporal_isoform_modules.xlsx (+ the four sheets as CSVs in tableS_temporal_modules/). Writer: write_xlsx_minimal.py.
suppressPackageStartupMessages(library(data.table))
ROOT <- "."
GV <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis",
                "GO_valid_tested_background/herring_style_lineage_specific_isoform_trends")
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
CSV_DIR <- file.path(OUT, "tableS_temporal_modules"); dir.create(CSV_DIR, showWarnings = FALSE)
GENCODE <- "data/ref_files/gencode.v47.annotation.gtf"
LINEAGES <- c("CFuPN", "CPN", "Astroglia", "GlialPrec")

inp <- readRDS(file.path(GV, "checkpoints/lineage_specific_plot_inputs.rds"))

# ---- module order and summary (as Fig S9) --------------------------------------------------------
mods <- rbindlist(lapply(LINEAGES, function(l) {
  cen <- inp$lineage_results[[l]]$centres
  peak <- setNames((max.col(cen, ties.method = "first") - 1) / (ncol(cen) - 1), rownames(cen))
  s <- as.data.table(inp$summary_all)[lineage == l, .(lineage, module, trend_class, n_isoforms, n_genes = n_annotated_genes,
                                                      centre_expression_timing)]
  s[, peak_relative_pseudotime := round(unname(peak[module]), 3)]
  setorder(s, peak_relative_pseudotime, centre_expression_timing, module)
  s[, display_order := seq_len(.N)][, centre_expression_timing := NULL]
}))
comp <- as.data.table(inp$composition_all)[, .SD[which.max(module_expression_fraction)], by = .(lineage, module)]
comp[, share := round(100 * module_expression_fraction / 1, 1)]
tot <- as.data.table(inp$composition_all)[, .(tot = sum(module_expression_fraction)), by = .(lineage, module)]
comp <- merge(comp, tot, by = c("lineage", "module"))[, .(lineage, module, dominant_cell_state = cell_type,
                                                          dominant_cell_state_share_pct = round(100 * module_expression_fraction / tot, 1))]
mods <- merge(mods, comp, by = c("lineage", "module"), all.x = TRUE)
go_all <- fread(file.path(GV, "tables/08_functional_enrichment_all_terms.csv"))[p.adjust < 0.05]
# top three = the three terms Fig S9 draws (the curated functional_selected list, strongest by FDR), not the full list
top3 <- as.data.table(inp$functional_selected)[order(p.adjust)][, head(.SD, 3), by = .(lineage, module)][
  , .(top_GO_terms = paste(sprintf("%s (%s, FDR %s)", Description, source, signif(p.adjust, 2)), collapse = "; ")), by = .(lineage, module)]
mods <- merge(mods, top3, by = c("lineage", "module"), all.x = TRUE)
mods[is.na(top_GO_terms), top_GO_terms := "none (BH FDR < 0.05)"]
mods[, lineage := factor(lineage, LINEAGES)]; setorder(mods, lineage, display_order)
stopifnot(nrow(mods) == 26)

# ---- isoforms ---------------------------------------------------------------------------------------
iso <- rbindlist(lapply(LINEAGES, function(l) as.data.table(inp$lineage_results[[l]]$metadata)[, lineage := l]), fill = TRUE)
iso <- iso[, .(lineage, module, trend_class, transcript_id, gene_symbol, is_novel, n_isoforms_in_gene, association_FDR,
               fitted_log2fc_max_min = amplitude_log2fc, fitted_max_log1p, fitted_min_log1p, pct_cells_detecting = pct_detecting,
               mean_expression, distance_to_module_mean)]
iso[, gtf_transcript_id := sub("-.*$", "", transcript_id)]
gc <- fread(cmd = sprintf("awk -F'\\t' '$3==\"transcript\"' %s", GENCODE), sep = "\t", header = FALSE, select = 9, col.names = "attr")
gc[, `:=`(gtf_transcript_id = sub('.*transcript_id "([^"]+)".*', "\\1", attr), transcript_name = sub('.*transcript_name "([^"]+)".*', "\\1", attr),
          transcript_type_gencode_v47 = sub('.*transcript_type "([^"]+)".*', "\\1", attr))][, attr := NULL]
iso <- merge(iso, gc, by = "gtf_transcript_id", all.x = TRUE)
iso[is_novel == TRUE, `:=`(transcript_name = NA_character_, transcript_type_gencode_v47 = "novel (Bambu)")]
cat(sprintf("Isoform rows: %s; annotated without a GENCODE v47 match: %d\n", format(nrow(iso), big.mark = ","),
            iso[is_novel == FALSE & is.na(transcript_type_gencode_v47), .N]))
iso <- merge(iso, mods[, .(lineage, module, display_order)], by = c("lineage", "module"))
iso[, lineage := factor(lineage, LINEAGES)]
setorder(iso, lineage, display_order, gene_symbol, transcript_id)
iso <- iso[, .(lineage, module, module_display_order = display_order, trend_class, transcript_id, gtf_transcript_id, gene_symbol,
               transcript_name, transcript_type_gencode_v47, novel = is_novel, isoforms_of_gene_tested = n_isoforms_in_gene,
               association_FDR = signif(association_FDR, 3), fitted_log2fc_max_min = round(fitted_log2fc_max_min, 3),
               fitted_max_log1p = round(fitted_max_log1p, 3), fitted_min_log1p = round(fitted_min_log1p, 3),
               pct_cells_detecting = round(pct_cells_detecting, 2), mean_expression = signif(mean_expression, 4),
               distance_to_module_mean = round(distance_to_module_mean, 3))]
chk <- iso[, .N, by = .(lineage, module)][mods[, .(lineage, module, n_isoforms)], on = .(lineage, module)]
stopifnot(all(chk$N == chk$n_isoforms))

go_out <- go_all[, .(lineage = factor(lineage, LINEAGES), module, ontology = source, GO_ID = ID, term = Description, GeneRatio, BgRatio,
                     n_genes = Count, p_value = signif(pvalue, 3), FDR_BH = signif(p.adjust, 3), genes = geneID)]
go_out <- merge(go_out, mods[, .(lineage, module, display_order)], by = c("lineage", "module"))
setorder(go_out, lineage, display_order, FDR_BH); go_out[, display_order := NULL]

# 2026-12-16: the glial-precursor branch is called OPC in every figure, so here too: lineage "OPC", modules "OPC-G01".. (the
# upstream objects keep the key "GlialPrec")
for (d in list(mods, iso, go_out)) {
  d[, lineage := factor(sub("^GlialPrec$", "OPC", as.character(lineage)), sub("^GlialPrec$", "OPC", LINEAGES))]
  d[, module := sub("^GlialPrec-", "OPC-", module)]
}
readme <- data.table(item = c(
  "Table", "Modules", "Isoforms", "GO_terms", "Ordering", "Pseudotime", "Coding annotation", "Counts"),
  description = c(
  "Temporal isoform modules for the four URD lineages (CFuPN, CPN, astroglia, OPC); the modules shown in Fig. S9.",
  "One row per module: lineage, display order within the lineage, trend class, numbers of isoforms and genes, relative pseudotime of the module curve's maximum, the cell state carrying the largest share of the module's normalised expression signal, and the three GO terms drawn in Fig. S9 (strongest by FDR from the curated term list).",
  "One row per isoform in each lineage module (an isoform associated with several lineages appears once per lineage). association_FDR, tradeSeq association test (BH) in that lineage (0 = below numerical precision); fitted_log2fc_max_min, log2 fold change between the maximum and minimum of the fitted curve; fitted_max/min_log1p, the fitted curve's extremes; pct_cells_detecting and mean_expression over the lineage's cells; distance_to_module_mean, distance of the isoform's scaled curve to its module centre.",
  "Every GO term with BH FDR < 0.05 per module (clusterProfiler enrichGO; BP, MF and CC; background = genes with a valid association test in the same lineage; minGSSize 10, maxGSSize 1000), with the module genes behind each term.",
  "Within each lineage, modules are ordered by the position of their mean curve's maximum, earliest first, so module numbers do not run in order (as Fig. S9).",
  "Relative lineage pseudotime, 0 = root, 1 = the tip of that lineage; lineages are not aligned in time.",
  "transcript_name and transcript_type are from GENCODE v47 for annotated isoforms; novel isoforms (Bambu) are marked novel. No coding predictions from SQANTI are used.",
  sprintf("%d modules, %s isoform-lineage rows, %s distinct isoforms, %s significant GO terms.", nrow(mods), format(nrow(iso), big.mark = ","),
          format(uniqueN(iso$transcript_id), big.mark = ","), format(nrow(go_out), big.mark = ","))))

paths <- c(README = "00_README.csv", Modules = "01_modules.csv", Isoforms = "02_isoforms.csv", GO_terms = "03_GO_terms.csv")
fwrite(readme, file.path(CSV_DIR, paths[["README"]])); fwrite(mods, file.path(CSV_DIR, paths[["Modules"]]))
fwrite(iso, file.path(CSV_DIR, paths[["Isoforms"]])); fwrite(go_out, file.path(CSV_DIR, paths[["GO_terms"]]))
xlsx <- file.path(OUT, "TableS_temporal_isoform_modules.xlsx")
rc <- system2("python3", c("-I", shQuote(file.path(OUT, "write_xlsx_minimal.py")), shQuote(xlsx),
                           sprintf("%s=%s", names(paths), shQuote(file.path(CSV_DIR, paths)))))
stopifnot(rc == 0)
print(mods[, .(lineage, display_order, module, trend_class, n_isoforms, n_genes, dominant_cell_state)])
