#!/usr/bin/env Rscript
# =============================================================================
# Fig 5 supplement (2026-10-29): scDRS by URD tree segment. Same weighted scDRS run as Fig 5C (rw38 WEIGHTED=1, urd_segment grouping added
# by rw38d: cells of the Fig 3 tree, confidence >= 0.4). Same bubble design as Fig 5C: colour = z,
# size = cells, outline = nominal MC P < 0.05; FDR = BH over the 5 disorders x 7 segments. Segments ordered root -> trunks -> tips.
# Output: analysis/figures/fig5/fig5_supp_urd_segment_scdrs.pdf (100 x 48). Run from the project root (~5 s).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); RW <- file.path(ROOT, "output/risk_where_expressed"); FIG <- file.path(ROOT, "analysis/figures/fig5")
source(file.path(ROOT, "analysis/figures/fig5/fig5_style.R"))   # defines S (draw scale), DIS
# 2026-12-18: GlialPrec shown as "OPC" (reviewer regroup: the 4th URD branch is "OPC" in every figure)
SEG <- c(Root = "Root", Neuronal_trunk = "Neuronal trunk", CFuPN = "CFuPN", CPN = "CPN", Glial_trunk = "Glial trunk", GlialPrec = "OPC",
         Astroglia = "Astroglia")
SEG_GRP <- c(Root = "Root", Neuronal_trunk = "Neuronal", CFuPN = "Neuronal", CPN = "Neuronal", Glial_trunk = "Glial", GlialPrec = "Glial",
             Astroglia = "Glial")
ZCAP <- 3
SCDRS_RUN <- Sys.getenv("SCDRS_RUN", "weighted_ctrl10000")   # 2026-11-02: 10,000 control sets; "weighted" = the 1,000-control run
# FIG5_SCDRS_FILE (2026-12-18): the Walker-free scores (scdrs_v2, group step rerun with urd_segment); default = the old run
r <- fread(Sys.getenv("FIG5_SCDRS_FILE", file.path(RW, file.path("scdrs", SCDRS_RUN, "scdrs_group_results.csv"))))[grouping == "urd_segment" & set %in% DIS & group %in% names(SEG)]
stopifnot(nrow(r) == length(DIS) * length(SEG))
r[, `:=`(fdr = p.adjust(assoc_mcp, "BH"), y = factor(set, levels = rev(DIS)), x = factor(SEG[group], levels = SEG),
         grp = factor(SEG_GRP[group], levels = c("Root", "Neuronal", "Glial")), zc = pmax(pmin(assoc_mcz, ZCAP), -ZCAP), nom = assoc_mcp < 0.05)]
cat(sprintf("min FDR %.2f; nominal: %s\n", min(r$fdr), paste(r[nom == TRUE, sprintf("%s %s z %.1f", set, group, assoc_mcz)], collapse = "; ")))
p <- ggplot(r, aes(x, y)) +
  geom_point(aes(size = n_cell, fill = zc, colour = nom, stroke = ifelse(nom, 0.45 * S, 0.12 * S)), shape = 21) +
  scale_colour_manual(values = c(`FALSE` = "white", `TRUE` = INK), breaks = "TRUE", labels = "nominal P < 0.05", name = NULL) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-ZCAP, ZCAP), breaks = c(-ZCAP, 0, ZCAP),
                       labels = c(sprintf("≤ −%d", ZCAP), "0", sprintf("≥ +%d", ZCAP)), name = "scDRS z") +
  scale_size(trans = "log10", range = c(1.2 * S, 4.6 * S), limits = c(100, 4000), breaks = c(300, 1000, 3000), labels = c("300", "1,000", "3,000"),
             name = "Cells") +
  facet_grid(. ~ grp, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL, title = "Risk isoforms along the URD tree (scDRS)") +
  theme_f5() + theme(axis.line = element_blank(), axis.ticks = element_blank(), plot.title = element_text(hjust = 0),
                     axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = BASE - 1 * S, colour = INK),
                     axis.text.y = element_text(face = "bold", size = BASE - 0.5 * S, colour = INK),
                     strip.text.x = element_text(size = BASE - 0.5 * S, face = "bold", colour = INK),
                     panel.grid.major = element_line(colour = "grey92", linewidth = 0.25 * S), legend.position = "right",
                     legend.title = element_text(size = BASE - 0.5 * S, face = "bold"), legend.text = element_text(size = BASE - 1 * S),
                     legend.key.height = unit(2.2 * S, "mm"), legend.key.width = unit(2.2 * S, "mm")) +
  guides(fill = guide_colourbar(order = 1, theme = theme(legend.key.height = unit(7 * S, "mm"), legend.key.width = unit(1.8 * S, "mm"))),
         size = guide_legend(order = 2, override.aes = list(fill = "grey60", colour = "white")),
         colour = guide_legend(order = 3, override.aes = list(size = 2.6 * S, fill = "grey85", stroke = 0.45 * S)))
save_pdf_scaled(p, file.path(FIG, "fig5_supp_urd_segment_scdrs.pdf"), W = 100, H = 52, S = S)
cat("wrote fig5_supp_urd_segment_scdrs.pdf\n")
