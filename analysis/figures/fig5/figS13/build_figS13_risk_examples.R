#!/usr/bin/env Rscript
# =============================================================================
# Fig. S13 - further risk isoforms that switch between cell types (2026-11-02). Same layout as Fig 5E/F (build_fig5_panelEF_ino80e_change.R),
# one row per gene:
#   A  CRELD2 (SCZ)   exon-inclusion switch in neurons; Real et al., 2025 junction QTL for the exon's inclusion junction, PP4 = 0.82
#      (2026-12-18: was Walker et al., 2019 CMC splicing QTL for the skipping junction, PP4 = 0.98; Walker removed from Fig 5)
#   B  L3HYPDH (SCZ)  canonical coding isoform falls in deep-/upper-layer neurons, replaced by a retained-intron isoform; FOCUS PIP = 1.00
#   C  CEBPZOS (SCZ)  astroglia favour a 3' UTR-spliced isoform; Wen et al., 2024 fetal splicing QTL for that junction, PP4 = 0.95
# Choice: rw65 switches (usage switch + signed Z) whose isoforms are read-resolvable (rw69: 82%, 38%, 27% of reads carry a distinguishing
# junction) in loci with few other signed SCZ genes (<= 4 within 500 kb); GPM6A, NTM, ZNF445, CDK2AP1 and TMEM106B failed the read check.
# 2026-12-10 (reviewer revision): revised broad groups (fig5_style.R FIG5_GROUPS default); references aRG / astroglia; bracket q looked
# up from the DTUrtle cache ("auto"). Old 7-group figure kept as FigS13_risk_isoform_examples_old_groups.pdf.
# 2026-12-18: without Walker 2019 (CRELD2 arc = Real 2025 inclusion junction); CRELD2-201 and CEBPZOS-204 labelled as SCZ risk isoforms too
# (rw54: CRELD2-201 lead Z +4.8, 9/10 signed rows raise; CEBPZOS-204 +5.3); direction labels instead of Z (panel script default).
# Output: analysis/figures/fig5/figS13/FigS13_risk_isoform_examples.pdf (A4 page, 180 mm wide). Run from the project root (~4 min).
# =============================================================================
ROOT <- getwd(); D <- file.path(ROOT, "analysis/figures/fig5/figS13"); B <- file.path(ROOT, "analysis/figures/fig5/build_fig5_panelEF_ino80e_change.R")
EX <- list(
  CRELD2 = c(FIG_EX_GENE = "CRELD2", FIG_EX_REF = "aRG", FIG_EX_IDS = "ENST00000328268,ENST00000404488", FIG_EX_SUBS = "canonical; SCZ risk isoform|SCZ risk isoform",
             FIG_EX_RED = "2", FIG_EX_HL = "only2", FIG_EX_UNOTE = "exon included in CRELD2-203 (147 nt, 49 aa)", FIG_EX_JUNC = "49921761,49922297",
             FIG_EX_JNOTE = "inclusion junction; its splicing QTL\ncolocalises with SCZ (PP4 = 0.82)", FIG_EX_KEYS = "0",
             FIG_EX_BRACKET = "aRG,DL_PN,auto"),
  L3HYPDH = c(FIG_EX_GENE = "L3HYPDH", FIG_EX_REF = "aRG", FIG_EX_IDS = "ENST00000247194,ENST00000527981", FIG_EX_SUBS = "canonical; SCZ risk|retained intron",
              FIG_EX_RED = "1", FIG_EX_HL = "only2", FIG_EX_UNOTE = "sequence only in L3HYPDH-207", FIG_EX_JUNC = "",
              FIG_EX_JNOTE = "fine-mapping: FOCUS PIP = 1.00\nfor L3HYPDH-201 (Wen et al., 2024)", FIG_EX_KEYS = "0",
              FIG_EX_BRACKET = "aRG,DL_PN,auto"),
  CEBPZOS = c(FIG_EX_GENE = "CEBPZOS", FIG_EX_REF = "Astroglia", FIG_EX_IDS = "ENST00000402297,ENST00000392061", FIG_EX_SUBS = "canonical; SCZ risk isoform|SCZ risk isoform",
              FIG_EX_RED = "2", FIG_EX_HL = "only1", FIG_EX_UNOTE = "3′ UTR sequence spliced out of CEBPZOS-201", FIG_EX_JUNC = "37201726,37204304",
              FIG_EX_JNOTE = "3′ UTR junction; its splicing QTL\ncolocalises with SCZ (PP4 = 0.95)", FIG_EX_KEYS = "1",
              FIG_EX_BRACKET = "DL_PN,Astroglia,auto"))
# 2026-11-06: expression colour = plain CPM on
# ONE scale shared by all three genes (FIG_EX_EMAX = 60; CRELD2 tops out at 59 CPM), no per-row scaling (FIG_EX_EROW stays 0), and each
# row now reads structure + SCZ Z (left) -> expression | usage (right). FIG_S13_EMAX overrides the shared CPM maximum.
EMAX13 <- Sys.getenv("FIG_S13_EMAX", "60")
for (g in names(EX)) {
  env <- c(EX[[g]], FIG_EX_DIS = "SCZ", FIG_EX_UMAX = "100", FIG_EX_EMAX = EMAX13, FIG_EX_EROW = "0",   # one usage + one CPM scale for all rows
           FIG_EX_OUT = file.path(D, paste0("figS13_", g)))
  rc <- system2("Rscript", B, env = paste0(names(env), "=", shQuote(env)), stdout = file.path(D, paste0("figS13_", g, ".log")), stderr = file.path(D, paste0("figS13_", g, ".log")))
  stopifnot(rc == 0); cat(g, "built\n")
}
# ---- assemble: one row per gene (F-style structure + Z | E-style heatmaps), letters A-C ----
pdf_size_mm <- function(f) { s <- grep("^Page size", system2("pdfinfo", shQuote(f), stdout = TRUE), value = TRUE)
  v <- as.numeric(regmatches(s, gregexpr("[0-9.]+", s))[[1]][1:2]); v / 72 * 25.4 }
SHEET_W <- 210; SHEET_H <- 297; PAGE_W <- 180; TOPM <- 15; GAPR <- 4
tex <- c("\\documentclass{article}", "\\usepackage{graphicx}", "\\usepackage[scaled]{helvet}", "\\renewcommand\\familydefault{\\sfdefault}", "\\pagestyle{empty}",
         sprintf("\\paperwidth=%dmm \\paperheight=%dmm \\pdfpagewidth=%dmm \\pdfpageheight=%dmm", SHEET_W, SHEET_H, SHEET_W, SHEET_H),
         "\\hoffset=-1in \\voffset=-1in \\oddsidemargin=0pt \\topmargin=0pt \\headheight=0pt \\headsep=0pt \\parindent=0pt",
         sprintf("\\textwidth=%dmm \\textheight=%dmm", SHEET_W, SHEET_H), "\\begin{document}", "\\setlength{\\unitlength}{1mm}",
         sprintf("\\begin{picture}(%d,%d)", SHEET_W, SHEET_H))
y <- SHEET_H - TOPM; OX <- (SHEET_W - PAGE_W) / 2
for (i in seq_along(EX)) {
  fe <- file.path(D, sprintf("figS13_%s_E.pdf", names(EX)[i])); ff <- file.path(D, sprintf("figS13_%s_F.pdf", names(EX)[i]))
  se <- pdf_size_mm(fe); sf <- pdf_size_mm(ff); h <- max(se[2], sf[2]); y <- y - h
  tex <- c(tex, sprintf("\\put(%.2f,%.2f){\\includegraphics[width=%.2fmm]{%s}}", OX, y + h - sf[2], sf[1], ff),
           sprintf("\\put(%.2f,%.2f){\\includegraphics[width=%.2fmm]{%s}}", OX + PAGE_W - se[1], y + h - se[2], se[1], fe),
           sprintf("\\put(%.2f,%.2f){\\fontsize{10}{10}\\selectfont\\bfseries %s}", OX, y + h - 3.5, LETTERS[i]))
  y <- y - GAPR
}
tex <- c(tex, "\\end{picture}", "\\end{document}")
work <- tempfile("figS13_"); dir.create(work); writeLines(tex, file.path(work, "s13.tex"))
system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", work), file.path(work, "s13.tex")), stdout = FALSE, stderr = FALSE)
stopifnot(file.exists(file.path(work, "s13.pdf")))
out <- file.path(D, "FigS13_risk_isoform_examples.pdf"); file.copy(file.path(work, "s13.pdf"), out, overwrite = TRUE)
cat("Wrote", out, "\n")
