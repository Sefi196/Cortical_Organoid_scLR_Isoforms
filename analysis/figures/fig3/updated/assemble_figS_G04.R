#!/usr/bin/env Rscript
# Combined supplementary figure for the shared projection-neuron RNA-processing program (2026-12-16):
#   A, B = two worked examples, SF3A1-201 and PRPF40A-202 (build_figS_G04_two_examples.R; tags A/B drawn inside that PDF)
#   C    = all 457 isoforms in both CFuPN-G04 and CPN-G04, observed expression along pseudotime in the CFuPN, CPN and astroglial
#          lineages (G04_HM_AONLY=1 PANEL_H_MM=100 Rscript build_figS_G04_heatmap.R -> FigS_G04_heatmap_Aonly.pdf), letter C added here.
# Both placed as vector PDFs at 180 mm width (LaTeX picture environment, as assemble_figS8_combined.R).
# Output (PDF only): FigS_G04_RNA_processing_program.pdf
ROOT <- "."
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
P1 <- file.path(OUT, "FigS_G04_two_examples.pdf"); P2 <- file.path(OUT, "FigS_G04_heatmap_Aonly.pdf")
stopifnot(file.exists(P1), file.exists(P2))
pdf_size_mm <- function(f) {
  x <- system2("pdfinfo", shQuote(f), stdout = TRUE); pg <- grep("^Page size:", x, value = TRUE)
  as.numeric(regmatches(pg, gregexpr("[0-9.]+", pg))[[1]][1:2]) / 72 * 25.4
}
PW <- 180; GAP <- 3
h1 <- pdf_size_mm(P1)[2] * PW / pdf_size_mm(P1)[1]; h2 <- pdf_size_mm(P2)[2] * PW / pdf_size_mm(P2)[1]
PH <- ceiling(h1 + GAP + h2 + 1)
put_pdf <- function(f, ytop, h) sprintf("\\put(0,%.2f){\\includegraphics[width=%dmm]{%s}}", PH - ytop - h, PW, f)
lab <- function(l, ytop) sprintf("\\put(0,%.2f){\\fontsize{11}{11}\\selectfont\\bfseries %s}", PH - ytop - 3.6, l)
tex <- c("\\documentclass{article}", "\\usepackage{graphicx}", "\\usepackage[scaled=0.92]{helvet}", "\\renewcommand\\familydefault{\\sfdefault}",
         "\\pagestyle{empty}", sprintf("\\paperwidth=%dmm \\paperheight=%dmm \\pdfpagewidth=%dmm \\pdfpageheight=%dmm", PW, PH, PW, PH),
         "\\hoffset=-1in \\voffset=-1in \\oddsidemargin=0pt \\topmargin=0pt \\headheight=0pt \\headsep=0pt \\parindent=0pt",
         sprintf("\\textwidth=%dmm \\textheight=%dmm", PW, PH), "\\begin{document}", "\\setlength{\\unitlength}{1mm}",
         sprintf("\\begin{picture}(%d,%d)", PW, PH),
         put_pdf(P1, 0, h1), put_pdf(P2, h1 + GAP, h2), lab("C", h1 + GAP),
         "\\end{picture}", "\\end{document}")
work <- tempfile("figSG04_"); dir.create(work); writeLines(tex, file.path(work, "f.tex"))
system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", work), file.path(work, "f.tex")),
        stdout = FALSE, stderr = FALSE)
stopifnot(file.exists(file.path(work, "f.pdf")))
out <- file.path(OUT, "FigS_G04_RNA_processing_program.pdf")
file.copy(file.path(work, "f.pdf"), out, overwrite = TRUE)
cat(sprintf("Wrote %s (%d x %d mm)\n", out, PW, PH))
