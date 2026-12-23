#!/usr/bin/env Rscript
# Fig. S8 combined (2026-12-16):
#   A = projected organoid cells on the URD tree, one tree per cell type (build_figS_tree_celltypes.R; FIGS8_A_MONO=1 uses the
#       one-colour version FigS_tree_celltypes_mono.pdf, built with FIGS_TREE_MONO=1)
#   B = canonical marker genes on the URD tree (build_figS8_marker_trees.R -> FigS8_marker_trees.pdf)
# Both panels placed as vector PDFs (LaTeX picture environment, as build_figure1_assembly.R), panel letters in a 4-mm left gutter.
# Output (PDF only): FigS8_tree_celltypes_and_markers.pdf (or _monoA.pdf)
ROOT <- "."
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
MONO <- Sys.getenv("FIGS8_A_MONO", "0") == "1"
A6 <- Sys.getenv("FIGS8_A_6COL") == "1"   # 2026-12-16: 6-column panel A (FIGS_TREE_NCOL=6) -> FigS8_tree_celltypes_and_markers_6col.pdf
A <- file.path(OUT, if (MONO) "FigS_tree_celltypes_mono.pdf" else if (A6) "FigS_tree_celltypes_6col.pdf" else "FigS_tree_celltypes.pdf")
# B = the compact one-row marker panel (S8B_COMPACT=1 Rscript build_figS8_marker_trees.R), 2026-12-16
B <- file.path(OUT, "FigS8B_marker_trees_compact.pdf")
stopifnot(file.exists(A), file.exists(B))
pdf_size_mm <- function(f) {
  x <- system2("pdfinfo", shQuote(f), stdout = TRUE); pg <- grep("^Page size:", x, value = TRUE)
  as.numeric(regmatches(pg, gregexpr("[0-9.]+", pg))[[1]][1:2]) / 72 * 25.4
}
# 2026-12-16: no letter gutter, both panels at their full 180 mm (= the width of Figure 2, S5-S7, S9); panel letters sit in the empty
# top-left corner of each panel
GUT <- 0; PW <- 180; CW <- PW - GUT; GAP <- 3
# both panels placed at the SAME scale (B's: CW / B width), A centred at its own width, so A's trees are the size of B's
# (2026-12-16)
SC <- CW / pdf_size_mm(B)[1]
wA <- pdf_size_mm(A)[1] * SC; hA <- pdf_size_mm(A)[2] * SC; hB <- pdf_size_mm(B)[2] * SC
stopifnot(wA <= CW + 0.01)
PH <- ceiling(1 + hA + GAP + hB + 1)
put_pdf <- function(f, ytop, h, w = CW) sprintf("\\put(%.2f,%.2f){\\includegraphics[width=%.2fmm]{%s}}", GUT + (CW - w) / 2, PH - ytop - h, w, f)
lab <- function(l, ytop) sprintf("\\put(0,%.2f){\\fontsize{10}{10}\\selectfont\\bfseries %s}", PH - ytop - 3.6, l)
yA <- 1; yB <- 1 + hA + GAP
tex <- c("\\documentclass{article}", "\\usepackage{graphicx}", "\\usepackage[scaled=0.92]{helvet}", "\\renewcommand\\familydefault{\\sfdefault}",
         "\\pagestyle{empty}", sprintf("\\paperwidth=%dmm \\paperheight=%dmm \\pdfpagewidth=%dmm \\pdfpageheight=%dmm", PW, PH, PW, PH),
         "\\hoffset=-1in \\voffset=-1in \\oddsidemargin=0pt \\topmargin=0pt \\headheight=0pt \\headsep=0pt \\parindent=0pt",
         sprintf("\\textwidth=%dmm \\textheight=%dmm", PW, PH), "\\begin{document}", "\\setlength{\\unitlength}{1mm}",
         sprintf("\\begin{picture}(%d,%d)", PW, PH),
         put_pdf(A, yA, hA, wA), lab("A", yA), put_pdf(B, yB, hB), lab("B", yB),
         "\\end{picture}", "\\end{document}")
work <- tempfile("figS8_"); dir.create(work); writeLines(tex, file.path(work, "figS8.tex"))
system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", work), file.path(work, "figS8.tex")),
        stdout = FALSE, stderr = FALSE)
stopifnot(file.exists(file.path(work, "figS8.pdf")))
out <- file.path(OUT, if (MONO) "FigS8_tree_celltypes_and_markers_monoA.pdf" else if (A6) "FigS8_tree_celltypes_and_markers_6col.pdf"
                 else "FigS8_tree_celltypes_and_markers.pdf")
file.copy(file.path(work, "figS8.pdf"), out, overwrite = TRUE)
cat(sprintf("Wrote %s (%d x %d mm)\n", out, PW, PH))
