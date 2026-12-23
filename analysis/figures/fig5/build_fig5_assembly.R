#!/usr/bin/env Rscript
# =============================================================================
# Figure 5 assembly, v17 (2026-10-29):
#   row 1  A  risk transcripts found in the organoid atlas  fig5_panelA_atlas.pdf        (build_fig5_panelA_atlas.R, PANEL_W_MM=88 PANEL_H_MM=40)
#          B  expression percentile of risk isoforms        fig5_panelB_expression.pdf   (build_fig5_panelB_expression.R, rw22, same size)
#   row 2  C  where and when (scDRS bubbles)                fig5_panel_C_where_when.pdf  (build_fig5_panel_CDEF.R: rw38 WEIGHTED=1, rw47)
#   row 3  D  how the disorders compare                     fig5_panel_D_compare.pdf     (same builder; r triangle + BD-MDD, SCZ-ASD scatters)
#   row 4  E  one switch per disorder (v22): UMAP + structure  fig5_panel_E_blocks.pdf  (build_fig5_panelE_blocks.R: SCZ PPP2R2B-206, BD HPCA-201,
#                                                                                      ASD KPNA2-201)
#   row 5  E  their rows of the 62-switch landscape         fig5_panel_E_table.pdf       (build_fig5_panelE_switch_table.R)
#   (single-example version build_fig5_panelE_example.R and 4-example UMAP version build_fig5_panelE_umap.R are kept, not placed)
# Letters C-E are drawn inside their panels. Supplement: fig5_supp_GO_parent_genes.pdf (build_fig5_supp_GO.R, rw51),
# fig5_supp_gene_vs_isoform_scdrs.pdf (rw52), fig5_supp_level_heatmap.pdf. Usage examples and lineage modules are built but not placed.
# Older assemblies + drafts in old_v3/ (v16: A|B|C GO, D bubbles, E compare; v14; v13; v12; ...).
# Panels placed as vector PDFs with pdflatex (as build_fig3_assembly.R).
# Each panel is built at its slot size (no scaling here). Figure 180 mm wide, centred on A4 with a 15 mm top margin.
# Output: analysis/figures/fig5/Figure5_assembled.pdf. Run from the project root after the panel builders.
# =============================================================================
ROOT <- getwd(); F5 <- file.path(ROOT, "analysis/figures/fig5")
SHEET_W <- 210; SHEET_H <- 297; PAGE_W <- 180; MARGIN_TOP <- 15; LABEL_PT <- 10; LAB_DY <- 3.5   # letters sit LAB_DY mm above their panel
ROW_GAP <- 2
pdf_size_mm <- function(f) {
  s <- grep("^Page size", system2("pdfinfo", shQuote(f), stdout = TRUE), value = TRUE)
  v <- as.numeric(regmatches(s, gregexpr("[0-9.]+", s))[[1]][1:2]); v / 72 * 25.4
}
# FIG5_LAYOUT=treeF: examples out; E = risk isoforms on the URD tree (FIG5_TREE_PANEL: showcase = fig5_risk_tree_showcase.pdf from
# build_fig5_risk_tree_showcase.R, or segment = fig5_urd_tree_scdrs.pdf from build_fig5_urd_tree_scdrs.R),
# F = isoform vs gene (fig5_panel_F_isoform_vs_gene.pdf, build_fig5_panelF_isoform_vs_gene.R). Written to Figure5_assembled_treeF.pdf.
# FIG5_LAYOUT=risk2 (2026-10-30, v23): E = INO80E, F = PPP2R2B, both
# from build_fig5_panelF_ino80e.R (clean style, FIG5_EX_NOTITLE=1); drivers / top-|Z| / isoform-vs-gene go to the supplement.
# Written to Figure5_assembled_v23.pdf.
# FIG5_LAYOUT=risk3 (2026-11-02, v24): E = INO80E, F = KLC1 (same builder; FIG5_EX_PROT_NOTE marks the C-terminal tail of each coding
# isoform, rw67). Written to Figure5_assembled_v24.pdf.
# FIG5_LAYOUT=risk4 (2026-11-02, v25): E = INO80E (SCZ),
# F = KPNA2 (ASD; canonical KPNA2-201 = risk isoform, 84% of KPNA2 reads in progenitors vs 58-63% elsewhere). Writes Figure5_assembled_v25.pdf.
# FIG5_LAYOUT=final (2026-11-02, v26):
# A|B, C, D, E = INO80E heat style (gene CPM bars per cell type with DESeq2 marks above the usage heatmap). Writes Figure5_assembled_v26.pdf.
# FIG5_LAYOUT=final4 (2026-11-05, v29): as final3 with the two INO80E panels swapped, so E = structure + risk Z
# (file fig5_panel_F_ino80e_risk.pdf) and F = expression | usage heatmaps (file fig5_panel_E_ino80e_change.pdf; file names kept).
# D rebuilt without tile outlines and with larger scatters (build_fig5_panel_CDEF.R, FIG5_C_H=58 FIG5_D_H=70). Writes Figure5_assembled_v29.pdf.
# FIG5_LAYOUT=final14 (2026-12-18, v39): as final13 with A and B
# rebuilt at 87 x 36 mm (PANEL_W_MM=87; the 58 mm versions are kept as *_58mm.pdf)
# FIG5_LAYOUT=final13 (2026-12-18, v38): as final12, with the INO80E panels rebuilt: -207 on top, -201 (red) underneath, two DTU
# brackets.
# Row 1 keeps the A | gap | B layout. Writes Figure5_assembled_v38.pdf.
# FIG5_LAYOUT=final12 (2026-12-18, v37): the
# v32-style C/D/E rebuilt with FIG5_CDE_GROUPS=broad (17 cell types of the 9 broad groups, boxed + barred + E dots in the broad colours),
# fig5_panel_C_where_when_broadcol.pdf (180 x 58) + fig5_panel_D_compare_broadcol.pdf (180 x 80); F/G INO80E as v36. Writes v37.
# FIG5_LAYOUT=final11 (2026-12-18, v36): the v31/v32 C/D/E panels (build_fig5_panel_CDEF.R, 17 cell types, old group headers and
# dot colours) rebuilt on the
# Walker-free scDRS scores (FIG5_GROUPS=old FIG5_C_H=58 FIG5_D_H=72 FIG5_SCDRS_FILE=<scdrs_v2 file>), *PN shown as "Projection neurons"
# with the neurons; F/G = INO80E as v34 (risk isoform first, direction not Z). Writes Figure5_assembled_v36.pdf.
# FIG5_LAYOUT=final10 (2026-12-18, v35): as final9 with C/D/E on the 17 cell types of the 9
# broad groups (build_fig5_panel_CDE_broad.R, FIG5_C_LEVEL=celltype default: broad-group bars over C, grey dots in E). Writes v35.
# FIG5_LAYOUT=final9 (2026-12-18, v34): as final8 (no Walker, C/D/E on the 9 broad cell types), with F/G =
# INO80E again (build_fig5_panelEF_ino80e_change.R defaults): -201 = SCZ risk isoform (Wen 2024 isoform TWAS Z -7.3); -207 (canonical)
# is drawn as 'not a SCZ risk isoform' because its only evidence was the Walker 2019 gene-level row. CRELD2 stays in Fig S13.
# Writes Figure5_assembled_v34.pdf.
# FIG5_LAYOUT=final8 (2026-12-10, v33): risk lists without Walker 2019
# (code/risk_sources.R) everywhere; A/B rebuilt; C/D/E on the 9 revised broad cell types (build_fig5_panel_CDE_broad.R; scDRS rerun for SCZ,
# others regrouped, rw38e + rw38_scdrs.py -> scdrs_v2); F/G = CRELD2 (build_fig5_panelEF_ino80e_change.R with FIG_EX_OUT=fig5_panel_CRELD2;
# both isoforms SCZ risk isoforms with opposite isoform-TWAS Z, -203 includes a 49-aa exon, up in deep- and upper-layer PNs; rw76).
# Writes Figure5_assembled_v33.pdf.
# FIG5_LAYOUT=final7 (2026-12-10, v32, reviewer revision): as final6, with G (INO80E heatmaps) on the 9 revised broad cell types
# (fig5_style.R FIG5_GROUPS default). Writes Figure5_assembled_v32.pdf.
# FIG5_LAYOUT=final6 (2026-11-06, v31): D = triangle, E = scatters
# (both letters inside fig5_panel_D_compare.pdf), so the INO80E panels become F (structure + Z) and G (heatmaps). Writes Figure5_assembled_v31.pdf.
# FIG5_LAYOUT=final5 (2026-11-06, v30): same panels as final4; F has vertical colour bars (FIG_EX_VKEY, default with FIG_EX_WIDE=1), D quadrant
# labels centred
# (FIG5_D_QCENTRE=1 default). Writes Figure5_assembled_v30.pdf.
LAYOUT <- Sys.getenv("FIG5_LAYOUT", "examples"); stopifnot(LAYOUT %in% c("examples", "treeF", "risk2", "risk3", "risk4", "final", "final2", "final3", "final4", "final5", "final6", "final7", "final8", "final9", "final10", "final11", "final12", "final13", "final14"))
TREE_PANEL <- c(showcase = "fig5_risk_tree_showcase.pdf", segment = "fig5_urd_tree_scdrs.pdf")[Sys.getenv("FIG5_TREE_PANEL", "showcase")]
stopifnot(!is.na(TREE_PANEL))
row45 <- switch(LAYOUT, examples = c("fig5_panel_E_blocks.pdf", "fig5_panel_E_table.pdf"), treeF = c(TREE_PANEL, "fig5_panel_F_isoform_vs_gene.pdf"),
                risk2 = c("fig5_panel_F_ino80e_notitle.pdf", "fig5_panel_example_PPP2R2B_notitle.pdf"),
                risk3 = c("fig5_panel_F_ino80e_notitle.pdf", "fig5_panel_example_KLC1_notitle.pdf"),
                risk4 = c("fig5_panel_F_ino80e_notitle.pdf", "fig5_panel_example_KPNA2_notitle.pdf"),
                final = c("fig5_panel_E_ino80e_summary.pdf"),
                final2 = c("fig5_panel_E_ino80e_change.pdf", "fig5_panel_F_ino80e_risk.pdf"),
                final3 = c("fig5_panel_E_ino80e_change.pdf", "fig5_panel_F_ino80e_risk.pdf"),
                final4 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"),
                final5 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"),
                final6 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"),
                final7 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"),
                final8 = c("fig5_panel_CRELD2_F.pdf", "fig5_panel_CRELD2_E.pdf"),
                final9 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"),
                final10 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"),
                final11 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"),
                final12 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"),
                final13 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"),
                final14 = c("fig5_panel_F_ino80e_risk.pdf", "fig5_panel_E_ino80e_change.pdf"))   # (v28) E and F full width, stacked (FIG_EX_WIDE=1)   # (v27) E = expression | usage vs progenitors, F = structure + risk, side by side   # E = one summary panel (FIG5_F_STYLE=summary): expression-change strips + usage heatmap
n45 <- length(row45)
panels <- data.frame(
  label = c("A", "B", "", "", if (LAYOUT == "examples") c("", "") else if (LAYOUT %in% c("final6", "final7", "final8", "final9", "final10", "final11", "final12", "final13", "final14")) c("F", "G")[seq_len(n45)] else c("E", "F")[seq_len(n45)]), row = c(1, 1, 2, 3, if (LAYOUT == "final2") rep(4, n45) else 3 + seq_len(n45)),   # "" = letter inside the PDF
  file = file.path(F5, c("fig5_panelA_atlas.pdf", "fig5_panelB_expression.pdf",
                         if (LAYOUT %in% c("final8", "final9")) c("fig5_panel_C_where_when_broad.pdf", "fig5_panel_D_compare_broad.pdf") else
                           if (LAYOUT == "final10") c("fig5_panel_C_where_when_celltype.pdf", "fig5_panel_D_compare_celltype.pdf") else
                           if (LAYOUT %in% c("final12", "final13", "final14")) c("fig5_panel_C_where_when_broadcol.pdf", "fig5_panel_D_compare_broadcol.pdf") else
                           c("fig5_panel_C_where_when.pdf", "fig5_panel_D_compare.pdf"), row45)))
stopifnot(all(file.exists(panels$file)))
sz <- t(sapply(panels$file, pdf_size_mm)); panels$w <- sz[, 1]; panels$h <- sz[, 2]
panels$x <- 0; GAP <- numeric(0)                                          # panels of a row spread left to right, equal gaps
for (r in unique(panels$row)) {
  k <- which(panels$row == r)
  if (length(k) > 1) { gap <- (PAGE_W - sum(panels$w[k])) / (length(k) - 1); GAP <- c(GAP, gap)
                       panels$x[k] <- c(0, cumsum(panels$w[k] + gap)[-length(k)]) }
}
row_h <- tapply(panels$h, panels$row, max)
row_y <- LAB_DY + c(0, cumsum(row_h[-length(row_h)] + ROW_GAP) + 1)           # row 1 letters sit above; +1 mm under row 1
panels$y <- row_y[panels$row]
PAGE_H <- max(panels$y + panels$h)
stopifnot(max(panels$x + panels$w) <= PAGE_W + 0.6, all(panels$x >= 0), PAGE_H <= SHEET_H - MARGIN_TOP - 5, all(GAP >= 1))

tex <- c("\\documentclass{article}", "\\usepackage{graphicx}", "\\usepackage[scaled]{helvet}",
         "\\renewcommand\\familydefault{\\sfdefault}", "\\pagestyle{empty}",
         sprintf("\\paperwidth=%.2fmm \\paperheight=%.2fmm \\pdfpagewidth=%.2fmm \\pdfpageheight=%.2fmm", SHEET_W, SHEET_H, SHEET_W, SHEET_H),
         "\\hoffset=-1in \\voffset=-1in \\oddsidemargin=0pt \\topmargin=0pt \\headheight=0pt \\headsep=0pt \\parindent=0pt",
         sprintf("\\textwidth=%.2fmm \\textheight=%.2fmm", SHEET_W, SHEET_H),
         "\\begin{document}", "\\setlength{\\unitlength}{1mm}", sprintf("\\begin{picture}(%.2f,%.2f)", SHEET_W, SHEET_H))
OX <- (SHEET_W - PAGE_W) / 2; TOP <- SHEET_H - MARGIN_TOP
for (i in seq_len(nrow(panels))) {
  tex <- c(tex, sprintf("\\put(%.2f,%.2f){\\includegraphics[width=%.2fmm]{%s}}", OX + panels$x[i], TOP - panels$y[i] - panels$h[i],
                        panels$w[i], panels$file[i]))
  if (nzchar(panels$label[i]))
    tex <- c(tex, sprintf("\\put(%.2f,%.2f){\\fontsize{%d}{%d}\\selectfont\\bfseries %s}", OX + panels$x[i], TOP - panels$y[i] + LAB_DY - LABEL_PT * 0.3528,
                          LABEL_PT, LABEL_PT, panels$label[i]))
}
tex <- c(tex, "\\end{picture}", "\\end{document}")
work <- tempfile("fig5asm_"); dir.create(work)
writeLines(tex, file.path(work, "fig5.tex"))
system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", work), file.path(work, "fig5.tex")),
        stdout = file.path(work, "log.txt"), stderr = file.path(work, "log.txt"))
if (!file.exists(file.path(work, "fig5.pdf"))) { cat(tail(readLines(file.path(work, "log.txt")), 30), sep = "\n"); stop("pdflatex failed") }
out <- file.path(F5, switch(LAYOUT, examples = "Figure5_assembled.pdf", treeF = "Figure5_assembled_treeF.pdf", risk2 = "Figure5_assembled_v23.pdf",
                         risk3 = "Figure5_assembled_v24.pdf", risk4 = "Figure5_assembled_v25.pdf", final = "Figure5_assembled_v26.pdf", final2 = "Figure5_assembled_v27.pdf", final3 = "Figure5_assembled_v28.pdf",
                         final4 = "Figure5_assembled_v29.pdf", final5 = "Figure5_assembled_v30.pdf", final6 = "Figure5_assembled_v31.pdf", final7 = "Figure5_assembled_v32.pdf", final8 = "Figure5_assembled_v33.pdf", final9 = "Figure5_assembled_v34.pdf", final10 = "Figure5_assembled_v35.pdf", final11 = "Figure5_assembled_v36.pdf", final12 = "Figure5_assembled_v37.pdf", final13 = "Figure5_assembled_v38.pdf", final14 = "Figure5_assembled_v39.pdf"))
file.copy(file.path(work, "fig5.pdf"), out, overwrite = TRUE)
cat(sprintf("Wrote %s (A4; figure %.0f x %.0f mm)\n", out, PAGE_W, PAGE_H))
print(data.frame(panel = panels$label, file = basename(panels$file), size_mm = sprintf("%.0f x %.0f", panels$w, panels$h),
                 at = sprintf("x %.0f, y %.0f", panels$x, panels$y)), row.names = FALSE)
