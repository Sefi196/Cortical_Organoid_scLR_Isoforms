# tg01_tail_GO_panel.R
#
# Fig 4C: GO enrichment for genes carrying left-tail (reduced specificity) and
# right-tail (increased specificity) isoforms, run exactly like the Fig 3
# temporal-module GO: clusterProfiler::enrichGO, org.Hs.eg.db, ENTREZID,
# BP / MF / CC separately, BH, minGSSize 10, maxGSSize 1000, bare ENSG IDs
# excluded, SYMBOL -> ENTREZID with org.Hs.eg.db.
# Background: genes of all 32,115 Fig 4 isoforms.
#
# The panel shows representative terms for each theme among the significant
# terms (FDR < 0.05), both tails drawn for every term; the full list is in
# tg01_tail_GO_all_terms.csv (supplementary table).
#
# Outputs (PDF only): fig4_panelC_GO.pdf (66 mm wide), tg01_tail_GO_all_terms.csv,
#   tg01_panelC_plotted_terms.csv
#
# Run from the project root:
#   Rscript analysis/figures/fig4/updated/tail_GO/tg01_tail_GO_panel.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

ROOT_DIR <- getwd()
OUT_DIR_TG <- file.path(ROOT_DIR, "analysis/figures/fig4/updated/tail_GO")
dir.create(OUT_DIR_TG, recursive = TRUE, showWarnings = FALSE)
FIG4_TABLE <- file.path(ROOT_DIR, "analysis/figures/fig4/updated/fig4_specificity_groups_annotated.csv")
TAILS <- c(left = "Left tail", right = "Right tail")
ONTOLOGIES <- c("BP", "MF", "CC")

# ---- genes ---------------------------------------------------------------------
valid_symbol <- function(x) !is.na(x) & nzchar(x) & !grepl("^ENSG[0-9]+$", x)
fig4 <- fread(FIG4_TABLE)[valid_symbol(gene_symbol)]
sym <- fig4[, .(left = any(grepl("^Constitutive", specificity_group)),
                right = any(grepl("^Lineage-specific", specificity_group))), by = .(SYMBOL = gene_symbol)]
symbol_map <- unique(as.data.table(suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db, keys = sym$SYMBOL, keytype = "SYMBOL", columns = "ENTREZID"
)))[!is.na(ENTREZID)])
genes <- merge(symbol_map, sym, by = "SYMBOL")[, .(left = any(left), right = any(right)), by = ENTREZID]
universe <- genes$ENTREZID
message("Universe ", length(universe), " Entrez genes; left ", sum(genes$left), ", right ", sum(genes$right))

# ---- enrichGO (module settings) ---------------------------------------------------
go <- rbindlist(lapply(names(TAILS), function(tc) {
  rbindlist(lapply(ONTOLOGIES, function(ont) {
    e <- enrichGO(gene = genes$ENTREZID[genes[[tc]]], universe = universe, OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID", ont = ont, pvalueCutoff = 1, pAdjustMethod = "BH",
                  qvalueCutoff = 1, minGSSize = 10, maxGSSize = 1000, readable = TRUE)
    r <- as.data.table(as.data.frame(e))
    r[, `:=`(group = TAILS[[tc]], ontology = ont)]
    r[, .(group, ontology, ID, Description, GeneRatio, BgRatio, Count, FoldEnrichment,
          pvalue, p.adjust, geneID)]
  }))
}))
setorder(go, group, ontology, p.adjust)
fwrite(go, file.path(OUT_DIR_TG, "tg01_tail_GO_all_terms.csv"))

# ---- representative terms, one or two per theme --------------------------------------
selected <- rbindlist(list(
  list("Left tail",  "integrin-mediated signaling pathway", "Integrin-mediated signalling"),
  list("Left tail",  "focal adhesion",                      "Focal adhesion"),
  list("Left tail",  "cell cortex",                         "Cell cortex"),
  list("Left tail",  "calcium ion binding",                 "Calcium ion binding"),
  list("Left tail",  "calmodulin binding",                  "Calmodulin binding"),
  list("Left tail",  "postsynapse",                         "Postsynapse"),
  list("Right tail", "cytoplasmic translation",             "Cytoplasmic translation"),
  list("Right tail", "cytosolic ribosome",                  "Cytosolic ribosome"),
  list("Right tail", "RNA processing",                      "RNA processing"),
  list("Right tail", "mRNA binding",                        "mRNA binding"),
  list("Right tail", "DNA repair",                          "DNA repair"),
  list("Right tail", "chromatin remodeling",                "Chromatin remodelling"),
  list("Right tail", "respiratory chain complex",           "Respiratory chain complex")
))
setnames(selected, c("selected_for", "Description", "display"))
check <- go[selected, on = .(group = selected_for, Description)]
if (anyNA(check$p.adjust) || any(check$p.adjust >= 0.05)) {
  stop("Selected terms not significant in their tail: ",
       paste(check[is.na(p.adjust) | p.adjust >= 0.05, Description], collapse = "; "))
}
selected <- merge(selected, unique(go[, .(Description, ID, ontology)]), by = "Description")

plot_df <- CJ(ID = selected$ID, group = unname(TAILS), unique = TRUE)
plot_df <- merge(plot_df, selected, by = "ID")
plot_df <- merge(plot_df, go[, .(ID, group, Count, FoldEnrichment, p.adjust)], by = c("ID", "group"), all.x = TRUE)
plot_df[, status := fcase(is.na(p.adjust), "not tested", p.adjust < 0.05, "significant", default = "n.s.")]
plot_df[, neglog10_fdr := -log10(p.adjust)]

own_fdr <- go[selected, on = .(group = selected_for, ID), p.adjust]
row_order <- unique(selected[order(match(selected_for, TAILS), match(ontology, ONTOLOGIES), own_fdr)]$ID)
plot_df[, y := factor(ID, levels = rev(row_order))]
y_labels <- setNames(sprintf("%s (%s)", selected$display, selected$ontology), selected$ID)
plot_df[, x := factor(group, levels = TAILS,
                      labels = c("Reduced specificity\n(left tail)", "Increased specificity\n(right tail)"))]
plot_df[, block := factor(selected_for, levels = TAILS, labels = c("Left-tail terms", "Right-tail terms"))]
fwrite(plot_df[, !c("y", "x", "block")], file.path(OUT_DIR_TG, "tg01_panelC_plotted_terms.csv"))

# Compact, single-column panel: ~6-6.5 pt text, legends underneath. The two
# blocks (left-tail terms on top, right-tail terms below) are separated by a
# gap instead of strip labels; say so in the figure legend.
# Drawn at SCALE x and shrunk with Ghostscript: cairo_pdf rounds glyph
# positions, which gives uneven letter spacing at ~6 pt final size.
SCALE <- 4
PT_TEXT <- 6.5 * SCALE
PT_SMALL <- 6 * SCALE
MM <- function(x) unit(x * SCALE, "mm")
WIDTH_MM <- 66
HEIGHT_MM <- 19 + 3.9 * length(row_order)
plot_df[, x := factor(group, levels = TAILS, labels = c("Reduced\nspecificity", "Increased\nspecificity"))]

p <- ggplot(plot_df, aes(x = x, y = y)) +
  geom_blank() +  # trains the y scale on every row first, so the row order holds
  geom_point(data = plot_df[status == "n.s."], aes(size = Count),
             shape = 21, fill = NA, colour = "grey60", stroke = 0.3 * SCALE) +
  geom_point(data = plot_df[status == "significant"], aes(size = Count, fill = neglog10_fdr),
             shape = 21, colour = "grey15", stroke = 0.3 * SCALE) +
  scale_size_area(max_size = 3.8 * SCALE, breaks = c(10, 50, 100), name = "Genes") +
  scale_fill_gradient(low = "#D9EAF7", high = "#9B1D20", limits = c(-log10(0.05), NA),
                      breaks = c(2, 4, 6, 8), name = expression(paste("\u2212", log[10], " FDR"))) +
  scale_x_discrete(position = "top", expand = expansion(add = 0.45)) +
  scale_y_discrete(labels = y_labels) +
  facet_grid(block ~ ., scales = "free_y", space = "free_y") +
  guides(size = guide_legend(order = 1, override.aes = list(fill = "grey50", stroke = 0.3 * SCALE)),
         fill = guide_colourbar(order = 2, theme = theme(legend.key.width = MM(14),
                                                         legend.key.height = MM(1.8)))) +
  labs(x = NULL, y = NULL) +  # methods text goes in the figure legend
  theme_classic(base_size = PT_TEXT, base_family = "Arial") +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.x = element_text(size = PT_TEXT, colour = "black", lineheight = 0.9),
    axis.text.y = element_text(size = PT_TEXT, colour = "black"),
    panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25 * SCALE),
    strip.text = element_blank(), strip.background = element_blank(),
    panel.spacing.y = MM(2.2),
    legend.position = "bottom", legend.box = "vertical", legend.justification = "right",
    legend.box.just = "left",
    legend.title = element_text(size = PT_SMALL), legend.text = element_text(size = PT_SMALL),
    legend.key.size = MM(2.6), legend.key.spacing.x = MM(0.8),
    legend.spacing.y = MM(0.6), legend.box.spacing = MM(1.2), legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(2 * SCALE, 3 * SCALE, 2 * SCALE, 2 * SCALE)
  )

out_pdf <- file.path(OUT_DIR_TG, "fig4_panelC_GO.pdf")
big_pdf <- tempfile(fileext = ".pdf")
ggsave(big_pdf, p, width = WIDTH_MM * SCALE, height = HEIGHT_MM * SCALE, units = "mm", device = cairo_pdf)
gs_status <- system2("gs", c(
  "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite", "-dFIXEDMEDIA", "-dPDFFitPage",
  sprintf("-dDEVICEWIDTHPOINTS=%.2f", WIDTH_MM / 25.4 * 72),
  sprintf("-dDEVICEHEIGHTPOINTS=%.2f", HEIGHT_MM / 25.4 * 72),
  paste0("-sOutputFile=", out_pdf), big_pdf
))
stopifnot(gs_status == 0, file.exists(out_pdf))
unlink(big_pdf)

cat("\n== Significant terms per tail x ontology ==\n")
print(go[p.adjust < 0.05, .N, by = .(group, ontology)])
cat("\n== Panel C ==\n")
print(plot_df[order(block, -as.integer(y)), .(block, ontology, display, group, Count,
                                              FE = round(FoldEnrichment, 2), FDR = signif(p.adjust, 3), status)])
