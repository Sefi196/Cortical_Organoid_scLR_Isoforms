# build_risk_isoform_all_tab_universe.R
#
# Fig 5A: how many of each disorder's risk transcripts are in the organoid
# atlas and in the robust 32,115-isoform universe, using the `_All` tabs
# (developing + adult brain hits) of the isoform-level risk workbook for SCZ,
# BD, MDD, ASD and ADHD.
#
# Matching is the same as build_risk_isoform_tree_module_score.R: base ENST
# (version and any suffix stripped) against
#   atlas  = features of the "iso" assay of the merged no-MT organoid object
#   robust = the 32,115 Fig 4 isoforms (fig4_specificity_groups_annotated.csv)
# The `_Dev` tabs are run first as a check: they must reproduce the published
# draft numbers (SCZ 80.9%, ASD 75.5%, BD 79.5%, MDD 79.0%, ADHD 80.8% matched;
# 552 / 141 / 101 / 35 / 50 in the robust universe; 3,893 transcripts, 2,475 genes).
#
# Outputs
#   output/risk_isoform_all_tab_universe/risk_universe_counts.csv  (Dev check + All)
#   output/risk_isoform_all_tab_universe/iso_assay_features.rds     (cache of the atlas feature names)
#   output/risk_isoform_all_tab_universe/risk_list_metadata_summary_All.csv (+ studies_by_disorder)
#   analysis/figures/fig5/fig5a_risk_isoform_atlas_match_All.pdf (list size vs found in the atlas)
#
# Run from the project root:
#   Rscript analysis/iso_enrichment/build_risk_isoform_all_tab_universe.R

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(ggplot2)
})

ROOT_DIR <- getwd(); ROOT <- ROOT_DIR
# 2026-12-10 (Fig 5 rebuild): lists read through code/risk_sources.R, which
# drops Walker 2019 (gene-level rows with assigned transcript IDs; SCZ only). RISK_KEEP_WALKER=1 reproduces the earlier numbers; the
# Dev-tab check below matches the draft only then (SCZ Dev changes without Walker). Old outputs kept as *_withWalker.csv.
source(file.path(ROOT, "code/risk_sources.R"))
MERGED_QS <- file.path(ROOT_DIR, "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs")
FIG4_TABLE <- file.path(ROOT_DIR, "analysis/figures/fig4/updated/fig4_specificity_groups_annotated.csv")
OUT_DIR_UNIV <- file.path(ROOT_DIR, "output/risk_isoform_all_tab_universe")
FIG_DIR <- file.path(ROOT_DIR, "analysis/figures/fig5")
dir.create(OUT_DIR_UNIV, recursive = TRUE, showWarnings = FALSE)
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD")

get_base_enst <- function(x) sub("^((ENST|ENSMUST)\\d+)(?:\\.[0-9]+)?(?:[-_].*)?$", "\\1", x, perl = TRUE)

# ---- atlas features (cached: loading the merged object takes minutes) ---------
FEATURE_CACHE <- file.path(OUT_DIR_UNIV, "iso_assay_features.rds")
if (!file.exists(FEATURE_CACHE)) {
  message("Reading merged object for its iso-assay feature names (one-off)...")
  obj <- qs::qread(MERGED_QS)
  saveRDS(rownames(obj[["iso"]]), FEATURE_CACHE)
  rm(obj); invisible(gc())
}
atlas_base <- unique(get_base_enst(readRDS(FEATURE_CACHE)))
robust_base <- unique(get_base_enst(fread(FIG4_TABLE, select = "transcript_id")$transcript_id))
message("Atlas: ", length(atlas_base), " base IDs; robust universe: ", length(robust_base))

# ---- counts per disorder and tab ------------------------------------------------------
read_tab <- function(d, tab) {
  x <- read_risk_tab(paste(d, tab, sep = "_"))
  x[!is.na(Transcript_ID), .(disorder = d, tab = tab, base = get_base_enst(Transcript_ID),
                             gene = Gene_Symbol, gene_id = Ensembl_Gene_ID)]
}
lists <- rbindlist(lapply(c("Dev", "All"), function(tab) rbindlist(lapply(DIS, read_tab, tab = tab))))
lists <- unique(lists, by = c("tab", "disorder", "base"))
lists[, `:=`(in_atlas = base %in% atlas_base, in_robust = base %in% robust_base)]

per_disorder <- lists[, .(n_transcripts = .N, n_atlas = sum(in_atlas), n_robust = sum(in_robust)),
                      by = .(tab, disorder)]
union_rows <- unique(lists, by = c("tab", "base"))[, .(
  disorder = "Any (union)", n_transcripts = .N, n_atlas = sum(in_atlas), n_robust = sum(in_robust)
), by = tab]
counts <- rbind(per_disorder, union_rows)
counts[, `:=`(pct_atlas = round(100 * n_atlas / n_transcripts, 1),
              pct_robust = round(100 * n_robust / n_transcripts, 1))]
genes <- lists[, .(n_genes_symbol = uniqueN(gene), n_genes_ensembl = uniqueN(gene_id)), by = tab]
counts <- merge(counts, genes, by = "tab")
setorder(counts, tab, disorder)
fwrite(counts, file.path(OUT_DIR_UNIV, "risk_universe_counts.csv"))

# ---- check: Dev tabs reproduce the draft numbers ---------------------------------------
dev <- counts[tab == "Dev"]
expect_pct <- c(SCZ = 80.9, ASD = 75.5, BD = 79.5, MDD = 79.0, ADHD = 80.8)
expect_robust <- c(SCZ = 552, BD = 141, MDD = 101, ASD = 35, ADHD = 50)
check <- data.table(disorder = DIS,
                    pct_ok = dev[match(DIS, disorder), pct_atlas] == expect_pct[DIS],
                    robust_ok = dev[match(DIS, disorder), n_robust] == expect_robust[DIS])
cat("\n== Dev-tab check against the draft ==\n"); print(check)
cat("Dev union:", dev[disorder == "Any (union)", n_transcripts], "transcripts,",
    dev[disorder == "Any (union)", n_genes_symbol], "genes (symbol) /",
    dev[disorder == "Any (union)", n_genes_ensembl], "(Ensembl ID)\n")

cat("\n== All tabs ==\n")
print(counts[tab == "All", .(disorder, n_transcripts, n_atlas, pct_atlas, n_robust, pct_robust, n_genes_symbol, n_genes_ensembl)])

# ---- metadata of the All-tab lists, for the Results text ------------------------------
# One row per disorder x transcript (base ENST), keeping the workbook's top-ranked row.
meta <- rbindlist(lapply(DIS, function(d) {
  x <- read_risk_tab(paste0(d, "_All"))[!is.na(Transcript_ID)]
  x[, `:=`(disorder = d, base = get_base_enst(Transcript_ID))]
  x[order(Rank)][!duplicated(base)]
}))
meta[, timepoint := fifelse(grepl("Adult", Timepoint) & grepl("Dev", Timepoint), "Both",
                     fifelse(grepl("Dev", Timepoint), "Developing", "Adult"))]
studies <- meta[, .(study = trimws(unlist(strsplit(Studies, ";")))), by = .(disorder, base)]
meta_summary <- rbind(
  meta[, .(field = "Best_Method_Category", level = Best_Method_Category)],
  meta[, .(field = "Best_Method", level = Best_Method)],
  meta[, .(field = "Timepoint", level = timepoint)],
  meta[, .(field = "N_Studies", level = fifelse(N_Studies >= 2, ">= 2 studies", "1 study"))],
  studies[, .(field = "Study", level = study)]
)[, .(n = .N), by = .(field, level)]
meta_summary[field != "Study", pct := round(100 * n / nrow(meta), 1)]
setorder(meta_summary, field, -n)
fwrite(meta_summary, file.path(OUT_DIR_UNIV, "risk_list_metadata_summary_All.csv"))
fwrite(dcast(studies[, .N, by = .(study, disorder)], study ~ disorder, fill = 0, value.var = "N"),
       file.path(OUT_DIR_UNIV, "risk_list_studies_by_disorder_All.csv"))
cat("\n== All-tab metadata (", nrow(meta), " disorder x transcript associations) ==\n", sep = "")
print(meta_summary)

# ---- Fig 5A ----------------------------------------------------------------------------------
# Each disorder's list as one bar of its length (number of transcripts), in the
# disorder colour from setup.r: solid = found in the organoid atlas, pale = not found.
DISORDER_COLS <- c(SCZ = "#4E79A7", ADHD = "#F28E2B", ASD = "#E15759", BD = "#76B7B2", MDD = "#59A14F")  # setup.r disorder_cols
SCALE <- 4  # drawn large and shrunk with gs (cairo letter spacing at small sizes)
PT <- 6.5 * SCALE
PT_SMALL <- 6 * SCALE
MM <- function(x) unit(x * SCALE, "mm")
WIDTH_MM <- 80
HEIGHT_MM <- 34

allc <- counts[tab == "All" & disorder %in% DIS]
bars <- rbind(
  allc[, .(disorder, status = "Found in organoid atlas", n = n_atlas)],
  allc[, .(disorder, status = "Not found", n = n_transcripts - n_atlas)]
)
bars[, status := factor(status, levels = c("Not found", "Found in organoid atlas"))]
bars[, disorder := factor(disorder, levels = rev(DIS))]
labels <- allc[, .(disorder = factor(disorder, levels = rev(DIS)), n_transcripts,
                   lab = sprintf("%s of %s (%.1f%%)", formatC(n_atlas, format = "d", big.mark = ","),
                                 formatC(n_transcripts, format = "d", big.mark = ","), pct_atlas))]
x_max <- max(allc$n_transcripts)

p <- ggplot(bars, aes(y = disorder, x = n, fill = disorder, alpha = status)) +
  geom_col(width = 0.66, colour = "white", linewidth = 0.25 * SCALE) +
  geom_text(data = labels, aes(y = disorder, x = n_transcripts + 0.025 * x_max, label = lab), inherit.aes = FALSE,
            hjust = 0, colour = "grey20", size = PT_SMALL / .pt, family = "Arial") +
  scale_fill_manual(values = DISORDER_COLS, guide = "none") +
  scale_alpha_manual(values = c("Found in organoid atlas" = 1, "Not found" = 0.3),
                     breaks = c("Found in organoid atlas", "Not found"), name = NULL) +
  guides(alpha = guide_legend(override.aes = list(fill = "grey35", colour = NA))) +
  scale_x_continuous(breaks = seq(0, 3000, 1000), labels = function(x) formatC(x, format = "d", big.mark = ","),
                     expand = expansion(mult = c(0, 0)), limits = c(0, 1.5 * x_max)) +
  annotate("segment", x = 0, xend = x_max, y = -Inf, yend = -Inf, linewidth = 0.25 * SCALE) +  # axis line to the longest bar
  coord_cartesian(clip = "off") +
  labs(x = "Risk transcripts", y = NULL) +
  theme_classic(base_size = PT, base_family = "Arial") +
  theme(
    axis.line.y = element_blank(), axis.ticks.y = element_blank(),
    axis.line.x = element_blank(), axis.ticks.x = element_line(linewidth = 0.25 * SCALE),
    axis.ticks.length = MM(0.8),
    axis.text = element_text(size = PT, colour = "black"),
    axis.title.x = element_text(size = PT_SMALL, hjust = 0.33),
    legend.position = "top", legend.justification = "left", legend.text = element_text(size = PT_SMALL),
    legend.key.size = MM(2.4), legend.key.spacing.x = MM(1.5), legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = MM(0.8),
    plot.margin = margin(1.5 * SCALE, 2 * SCALE, 1.5 * SCALE, 1.5 * SCALE)
  )

out_pdf <- file.path(FIG_DIR, "fig5a_risk_isoform_atlas_match_All.pdf")
big_pdf <- tempfile(fileext = ".pdf")
ggsave(big_pdf, p, width = WIDTH_MM * SCALE, height = HEIGHT_MM * SCALE, units = "mm", device = cairo_pdf)
stopifnot(system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite", "-dFIXEDMEDIA", "-dPDFFitPage",
                          sprintf("-dDEVICEWIDTHPOINTS=%.2f", WIDTH_MM / 25.4 * 72),
                          sprintf("-dDEVICEHEIGHTPOINTS=%.2f", HEIGHT_MM / 25.4 * 72),
                          paste0("-sOutputFile=", out_pdf), big_pdf)) == 0)
unlink(big_pdf)
message("Saved ", out_pdf)
