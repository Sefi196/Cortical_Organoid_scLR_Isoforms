# Shared look for the Fig 5 panel builders (2026-10-27), copied from Figs 2 and 3 so the figures read as one set:
#   Arial, 6 pt base (Fig 3), bold panel titles; dark outline on bars (Fig 2 OUTLINE); broad cell-type colours = Fig 2 lineage_colours;
#   risk isoform = Fig 3 divergent red, comparison isoform = Fig 3 canonical dark grey; disorder colours = setup.r disorder_cols.
# Everything is drawn S times larger and scaled back by save_pdf_scaled() (fig3_pdf_helpers.R; cairo spacing at 5-6 pt).
source(file.path(ROOT, "analysis/figures/fig3/updated/fig3_pdf_helpers.R"))
S <- 4
FONT <- "Arial"; BASE <- 6 * S; TXT <- function(pt) pt * S / .pt
INK <- "#1A1A1A"; MUTED <- "#5A5A5A"; OUTLINE <- "#4a4a4a"; LW <- 0.25 * S
RISK_COL <- "#B2182B"; REF_COL <- "#3B3B3B"; REF_LIGHT <- "#9A9A9A"
DIS <- c("SCZ", "BD", "MDD", "ASD", "ADHD")
DISORDER_COLS <- c(SCZ = "#4E79A7", ADHD = "#F28E2B", ASD = "#E15759", BD = "#76B7B2", MDD = "#59A14F")   # setup.r disorder_cols
# Broad cell types (2026-12-10, reviewer revision): FIG5_GROUPS = "broad_v2" (default) = the 9 revised broad groups of
# code/broad_celltype_groups.R (Fig 2 colours), DESeq2 pseudobulks of output/DE_broad_v2_no_mt, DTUrtle cache rw19b (36 comparisons);
# "old" = the 7 old lineages (output/DE_lineage_no_mt, rw19 cache, 21 contrasts) for the archived builders.
FIG5_GROUPS <- Sys.getenv("FIG5_GROUPS", "broad_v2"); stopifnot(FIG5_GROUPS %in% c("broad_v2", "old"))
if (FIG5_GROUPS == "old") {
  CT <- c("Progenitors", "Neural_Progenitors", "Deep_layer", "Upper_layer", "Interneurons", "Astroglia", "Oligo")
  CT_COLS <- c(Progenitors = "#00A6FF", Neural_Progenitors = "#00BFC4", Deep_layer = "#C79800", Upper_layer = "#F8766D",
               Interneurons = "#B385FF", Astroglia = "#00BD5C", Oligo = "#00C085")                          # Fig 2 lineage_colours
  CT_LAB <- c(Progenitors = "Progenitors", Neural_Progenitors = "Neural progenitors", Deep_layer = "Deep-layer neurons",
              Upper_layer = "Upper-layer neurons", Interneurons = "Interneurons", Astroglia = "Astroglia", Oligo = "Oligodendrocytes")
  CT_SHORT <- c(Progenitors = "Prog.", Neural_Progenitors = "Neural\nprog.", Deep_layer = "Deep\nlayer", Upper_layer = "Upper\nlayer",
                Interneurons = "Inter-\nneurons", Astroglia = "Astro-\nglia", Oligo = "Oligo.")
  FIG5_DE_DIR <- file.path(ROOT, "output/DE_lineage_no_mt"); FIG5_RW19_SFX <- ""
} else {
  source(file.path(ROOT, "code/broad_celltype_groups.R"))
  CT <- BROAD_ORDER; CT_COLS <- BROAD_COLS[CT]; CT_LAB <- BROAD_LAB
  CT_SHORT <- c(aRG = "aRG", oRG = "oRG", IP = "IP", Preplate = "Pre-\nplate", DL_PN = "Deep-\nlayer", UL_PN = "Upper-\nlayer",
                IN = "Inter-\nneurons", Astroglia = "Astro-\nglia", OPC = "OPC")
  FIG5_DE_DIR <- file.path(ROOT, "output/DE_broad_v2_no_mt"); FIG5_RW19_SFX <- "_broad_v2"
}
FIG5_RW19_DTU <- file.path(ROOT, "output/risk_where_expressed", paste0("rw19_dtu_fdr_risk_genes", FIG5_RW19_SFX, ".rds"))
# Organoid x broad-cell-type isoform pseudobulks = the DESeq2 input, long format: sample ("<organoid>_<group>", parsed by the builders as
# organoid = before the first "_", group = after it), feature, count, lib (all isoform reads of the pseudobulk). keep = features to return.
fig5_iso_pb <- function(keep) {
  if (FIG5_GROUPS == "old") {
    unique(data.table::rbindlist(lapply(c("Progenitors_vs_Neural_Progenitors", "Deep_layer_vs_Upper_layer", "Astroglia_vs_Interneurons", "Oligo_vs_Deep_layer"), function(f) {
      m <- data.table::fread(file.path(FIG5_DE_DIR, f, "iso_pseudobulk_matrix.csv")); data.table::setnames(m, 1, "feature")
      lib <- colSums(as.matrix(m[, -1]))
      x <- data.table::melt(m[keep(feature)], id.vars = "feature", variable.name = "sample", value.name = "count", variable.factor = FALSE)
      merge(x, data.table::data.table(sample = names(lib), lib = lib), by = "sample") })), by = c("sample", "feature"))
  } else {
    pbc <- readRDS(file.path(FIG5_DE_DIR, "pseudobulk_cache.rds")); meta <- pbc$meta[n_cells >= 50]   # DESeq2 rule (f2b_02)
    m <- pbc$iso[, meta$pb, drop = FALSE]; lib <- colSums(m); m <- m[keep(rownames(m)), , drop = FALSE]
    smp <- paste0(sub("_", "-", meta$sample), "_", meta$group)                                    # "org-1A_DL_PN", as the old names
    data.table::data.table(sample = rep(smp, each = nrow(m)), feature = rep(rownames(m), times = ncol(m)), count = as.vector(m),
                           lib = rep(unname(lib), each = nrow(m)))
  }
}
theme_f5 <- function() theme_classic(base_family = FONT, base_size = BASE) +
  theme(axis.text = element_text(size = BASE - 0.5 * S, colour = "black"), axis.title = element_text(size = BASE - 0.5 * S, colour = "black"),
        axis.line = element_line(linewidth = 0.3 * S, colour = "black"), axis.ticks = element_line(linewidth = 0.3 * S, colour = "black"),
        axis.ticks.length = unit(1.2 * S, "pt"),
        plot.title = element_text(size = BASE + 0.5 * S, face = "bold", hjust = 0.5, margin = margin(b = 1 * S)),
        strip.background = element_blank(), strip.text = element_text(size = BASE, face = "bold"),
        legend.text = element_text(size = BASE - 0.5 * S), legend.key.size = unit(2.2 * S, "mm"))
# Same as fig3_pdf_helpers.R save_pdf_scaled() but with Ghostscript page auto-rotation off: a panel whose text is mostly vertical
# (panel D column labels) is otherwise turned 90 degrees.
save_pdf_scaled <- function(p, out, W, H, S) {
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA",
                        "-dAutoRotatePages=/None", "-dPDFFitPage", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)),
                        sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)), "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out))
  invisible(out)
}
