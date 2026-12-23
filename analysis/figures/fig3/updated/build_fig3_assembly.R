# Assemble Figure 3 from the panel PDFs. Revision 8 (the Sankey was better narrower; the structure panel should include the other
# comparisons):
#   row 1   A reference trajectory (47 mm) | B query cells by timepoint (131 mm)          (trimmed and scaled, as before)
#   row 2   C cell type -> URD segment Sankey (narrow, wrapped labels) | D shared / neuron-only / glia-only programmes (3 x 3)
#   row 3   E sister-pair classes | F sister structure vs chance, eight features (script 60, no SQANTI coding calls)
#   row 4   G two divergent sister pairs (RUFY3 CFuPN, EIF4A2 astroglia), full width
# Every panel except A and B is rebuilt by its own script at exactly the size it is placed at (text 6-7 pt, nothing rescaled
# here). The 26-module column (build_panelE_module_columns.R) is no longer placed; it can go to a supplement.
# Revision 7 (single-column module D on the right) is backed up in the session scratchpad.
# Panels are placed as vectors with LaTeX's built-in picture environment (TinyTeX has no TikZ / standalone); nothing is rasterised.
# Output (PDF only): Figure3_assembled.pdf (in this folder)
ROOT <- "."
UPD <- file.path(ROOT, "analysis/figures/fig3/updated")
LT <- file.path(ROOT, "output/uzquiano_label_transfer_new")
SHEET_W <- 210; SHEET_H <- 297; MARGIN_TOP <- 15; MARGIN_BOTTOM <- 15   # A4; the 180 mm figure is centred
PAGE_W <- 180; GUT <- 4; ROW_GAP <- 3; LABEL_PT <- 10; A_W <- 47; LAB_GUT <- 3.6   # LAB_GUT: room for the left-column labels
# FIG3_D_STYLE (2026-10-20): grid (3 x 3 curves, default) | plane (fate plane) | fork (tree diagram); non-grid styles write
# Figure3_assembled_D<style>.pdf so the alternatives can be compared without replacing the main file
# Revision 10 (2026-10-21): default D = "programs", selected Herring-style modules with gene-class enrichment and the G04 splicing
# rows (build_panelD_module_programs.R); the rev-9 grid is FIG3_D_STYLE=grid -> Figure3_assembled_Dgrid.pdf
D_GO <- Sys.getenv("FIG3_D_GO", "text"); stopifnot(D_GO %in% c("bars", "text"))   # text (default): D's GO column = term only; bars -> Figure3_assembled_GObars.pdf
D_STYLE <- Sys.getenv("FIG3_D_STYLE", "programs"); stopifnot(D_STYLE %in% c("programs", "grid", "plane", "fork", "links"))   # links = module map
# Revision 13: Sankey narrower so D fills ~68% of the width; E (bars) and F (dots) half the row each; G = the
# simplified examples (build_panelG_isoform_examples.R). Rev-12 assembly backed up in the session scratchpad.
# Revision 14: C a bit wider, C and D the same height; E narrower (it wasted space) with F taking the rest
# (F = IsoformSwitchAnalyzeR-style consequence summary, build_panelF_structure_consequences.R); G taller for the isoform stacks.
# Revision 15: Sankey shorter, D enlarged into the freed space; G shorter now its stack has 3 isoforms.
C_W <- 52; ROW2_H <- 95; ROW3_H <- 52; G_H <- 60                              # panel sizes (mm)
# FIG3_LAYOUT=across (2026-11-02): C = full-width sideways Sankey (build_panelC_sankey_across.R), D full width below it. To stay
# on A4, E/F and G are
# shortened and the bottom margin is 5 mm (as Fig 5). Writes Figure3_assembled_across.pdf; the standard layout is untouched.
LAYOUT <- Sys.getenv("FIG3_LAYOUT", "standard"); stopifnot(LAYOUT %in% c("standard", "across"))
C_H <- as.numeric(Sys.getenv("FIG3_C_H", "39")); D_H <- as.numeric(Sys.getenv("FIG3_D_H", "80"))
if (LAYOUT == "across") { ROW3_H <- as.numeric(Sys.getenv("FIG3_EF_H", "46")); G_H <- as.numeric(Sys.getenv("FIG3_G_H", "52")); MARGIN_BOTTOM <- 5 }
E_W <- 62
L_X <- LAB_GUT; R2_X <- L_X + C_W + GUT; R3_X <- L_X + E_W + GUT; FULL_W <- PAGE_W - L_X

page_mm <- function(f) {                                              # PDF page size in mm, from pdfinfo
  s <- grep("^Page size", system2("pdfinfo", shQuote(f), stdout = TRUE), value = TRUE)
  as.numeric(regmatches(s, gregexpr("[0-9.]+", s))[[1]][1:2]) / 72 * 25.4
}
PAD_BP <- 3
bbox_bp <- function(f) {                                              # drawn content (Ghostscript bbox device)
  b <- grep("HiResBoundingBox", system2("gs", c("-q", "-dBATCH", "-dNOPAUSE", "-dSAFER", "-sDEVICE=bbox", shQuote(f)),
                                         stdout = TRUE, stderr = TRUE), value = TRUE)
  as.numeric(strsplit(sub(".*: *", "", b), " +")[[1]])
}

# ---- row 1: A and B, rebuilt at their slot size by build_panelAB_trees.R (the old output/uzquiano_label_transfer_new PDFs
#      came from a session-dependent draft and were shrunk to ~43%) ----
ROW1_H <- 48
r1 <- system2("Rscript", file.path(UPD, "build_panelAB_trees.R"), stdout = TRUE, stderr = TRUE,
              env = c(sprintf("A_W_MM=%.2f", A_W), sprintf("B_W_MM=%.2f", PAGE_W - A_W - 2), sprintf("AB_H_MM=%.2f", ROW1_H)))
if (length(grep("^Wrote ", r1)) != 2) { cat(tail(r1, 20), sep = "\n"); stop("build failed: build_panelAB_trees.R") }
top <- data.frame(label = c("A", "B"), file = file.path(UPD, c("fig3_panelA_reference_tree.pdf", "fig3_panelB_query_by_age.pdf")),
                  x = c(0, A_W + 2), w = c(A_W, PAGE_W - A_W - 2), stringsAsFactors = FALSE)
sz <- t(vapply(top$file, page_mm, numeric(2)))
top$trim <- "0 0 0 0"; top$src_w <- sz[, 1]; top$src_h <- sz[, 2]; top$w <- sz[, 1]; top$h <- sz[, 2]; top$y <- 0
y0 <- max(top$h) + ROW_GAP
BODY_H <- if (LAYOUT == "across") C_H + D_H + ROW3_H + G_H + 3 * ROW_GAP else ROW2_H + ROW3_H + G_H + 2 * ROW_GAP
cat(sprintf("row 1 %.1f mm (A %.1f, B %.1f); body %.1f mm; total %.1f of %.0f mm\n", max(top$h), top$h[1], top$h[2], BODY_H, y0 + BODY_H,
            SHEET_H - MARGIN_TOP - MARGIN_BOTTOM))
stopifnot(y0 + BODY_H <= SHEET_H - MARGIN_TOP - MARGIN_BOTTOM)

# ---- body: every panel rebuilt at its slot size --------------------------------------------------------
build <- function(script, env) {
  r <- system2("Rscript", file.path(UPD, script), stdout = TRUE, stderr = TRUE, env = env)
  w <- grep("^Wrote ", r, value = TRUE)
  if (length(w) != 1) { cat(tail(r, 20), sep = "\n"); stop("build failed: ", script) }
  sub("^Wrote (.*\\.pdf) \\(.*$", "\\1", w)
}
mm <- function(k, v) sprintf("%s=%.2f", k, v)
if (LAYOUT == "across") {
  Y <- y0 + cumsum(c(0, C_H + ROW_GAP, D_H + ROW_GAP, 0, ROW3_H + ROW_GAP))
  body <- data.frame(
    label = c("C", "D", "E", "F", "G"),
    file = c(build("build_panelC_sankey_across.R", c(mm("PANEL_W_MM", FULL_W), mm("PANEL_H_MM", C_H))),
             build("build_panelD_module_programs.R", c(mm("PANEL_W_MM", FULL_W), mm("PANEL_H_MM", D_H), paste0("D_GO=", D_GO))),
             build("build_panelE_sister_classes.R", c(mm("PANEL_W_MM", E_W), mm("PANEL_H_MM", ROW3_H))),
             build("build_panelF_structure_consequences.R", c(mm("PANEL_W_MM", PAGE_W - R3_X), mm("PANEL_H_MM", ROW3_H))),
             build("build_panelG_isoform_examples.R", c(mm("PANEL_W_MM", FULL_W), mm("PANEL_H_MM", G_H)))),
    x = c(L_X, L_X, L_X, R3_X, L_X), w = c(FULL_W, FULL_W, E_W, PAGE_W - R3_X, FULL_W), y = Y, stringsAsFactors = FALSE)
} else body <- data.frame(
  label = c("C", "D", "E", "F", "G"),
  file = c(build("build_panelC_sankey_structured.R", c(mm("PANEL_W_MM", C_W), mm("PANEL_H_MM", ROW2_H), "LABEL_WRAP=14")),
           if (D_STYLE == "programs") build("build_panelD_module_programs.R", c(mm("PANEL_W_MM", PAGE_W - R2_X), mm("PANEL_H_MM", ROW2_H), paste0("D_GO=", D_GO)))
           else if (D_STYLE == "grid") build("build_panelD_shared_programs.R", c(mm("PANEL_W_MM", PAGE_W - R2_X), mm("PANEL_H_MM", ROW2_H)))
           else if (D_STYLE == "links") build("build_panelD_module_links.R", c(mm("PANEL_W_MM", PAGE_W - R2_X), mm("PANEL_H_MM", ROW2_H)))
           else build("build_panelD_alternatives.R", c(paste0("D_STYLE=", D_STYLE), mm("PANEL_W_MM", PAGE_W - R2_X), mm("PANEL_H_MM", ROW2_H))),
           build("build_panelE_sister_classes.R", c(mm("PANEL_W_MM", E_W), mm("PANEL_H_MM", ROW3_H))),
           build("build_panelF_structure_consequences.R", c(mm("PANEL_W_MM", PAGE_W - R3_X), mm("PANEL_H_MM", ROW3_H))),
           build("build_panelG_isoform_examples.R", c(mm("PANEL_W_MM", FULL_W), mm("PANEL_H_MM", G_H)))),
  x = c(L_X, R2_X, L_X, R3_X, L_X), w = c(C_W, PAGE_W - R2_X, E_W, PAGE_W - R3_X, FULL_W),
  y = y0 + c(0, 0, ROW2_H + ROW_GAP, ROW2_H + ROW_GAP, ROW2_H + ROW3_H + 2 * ROW_GAP), stringsAsFactors = FALSE)
bsz <- t(vapply(body$file, page_mm, numeric(2)))
stopifnot(all(abs(bsz[, 1] - body$w) < 0.5))   # built to size (cairo_pdf rounds pages to whole points), placed at 100%
body$w <- bsz[, 1]
body$src_w <- bsz[, 1]; body$src_h <- bsz[, 2]; body$h <- bsz[, 2]; body$trim <- "0 0 0 0"
panels <- rbind(top[, names(body)], body)
PAGE_H <- max(panels$y + panels$h)
panels$scale <- panels$w / panels$src_w

# panel labels: in the left gutter for C, E, G; in the column gutter for B, D, F
lab <- data.frame(label = panels$label, x = c(0, A_W - 0.2, 0, if (LAYOUT == "across") 0 else R2_X - GUT + 0.3, 0, R3_X - GUT + 0.3, 0),
                  y = panels$y)
# G is one PDF holding three equal columns: letter the 2nd and 3rd H and I; the G script leaves 4.5 mm for them
g_row <- panels[panels$label == "G", ]
lab <- rbind(lab, data.frame(label = c("H", "I"), x = L_X + g_row$w * c(1, 2) / 3 + 0.3, y = g_row$y))

tex <- c("\\documentclass{article}", "\\usepackage{graphicx}", "\\usepackage[scaled]{helvet}",
         "\\renewcommand\\familydefault{\\sfdefault}", "\\pagestyle{empty}",
         sprintf("\\paperwidth=%.2fmm \\paperheight=%.2fmm \\pdfpagewidth=%.2fmm \\pdfpageheight=%.2fmm", SHEET_W, SHEET_H, SHEET_W, SHEET_H),
         "\\hoffset=-1in \\voffset=-1in \\oddsidemargin=0pt \\topmargin=0pt \\headheight=0pt \\headsep=0pt \\parindent=0pt",
         sprintf("\\textwidth=%.2fmm \\textheight=%.2fmm", SHEET_W, SHEET_H),
         "\\begin{document}", "\\setlength{\\unitlength}{1mm}", sprintf("\\begin{picture}(%.2f,%.2f)", SHEET_W, SHEET_H))
OX <- (SHEET_W - PAGE_W) / 2; TOP <- SHEET_H - MARGIN_TOP              # figure coordinates -> sheet coordinates
for (i in seq_len(nrow(panels)))
  tex <- c(tex, sprintf("\\put(%.2f,%.2f){\\includegraphics[trim=%s, clip, width=%.2fmm]{%s}}", OX + panels$x[i],
                        TOP - panels$y[i] - panels$h[i], panels$trim[i], panels$w[i], panels$file[i]))
for (i in seq_len(nrow(lab)))
  tex <- c(tex, sprintf("\\put(%.2f,%.2f){\\fontsize{%d}{%d}\\selectfont\\bfseries %s}", OX + lab$x[i], TOP - lab$y[i] - LABEL_PT * 0.3528,
                        LABEL_PT, LABEL_PT, lab$label[i]))
tex <- c(tex, "\\end{picture}", "\\end{document}")

work <- tempfile("fig3asm_"); dir.create(work)
writeLines(tex, file.path(work, "fig3.tex"))
rc <- system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", work), file.path(work, "fig3.tex")),
              stdout = file.path(work, "log.txt"), stderr = file.path(work, "log.txt"))
if (!file.exists(file.path(work, "fig3.pdf"))) {
  cat(tail(readLines(file.path(work, "log.txt")), 30), sep = "\n"); stop("pdflatex failed")
}
out <- file.path(UPD, if (LAYOUT == "across") "Figure3_assembled_across.pdf" else if (D_STYLE != "programs") sprintf("Figure3_assembled_D%s.pdf", D_STYLE) else if (D_GO == "bars") "Figure3_assembled_GObars.pdf" else "Figure3_assembled.pdf")
file.copy(file.path(work, "fig3.pdf"), out, overwrite = TRUE)
cat(sprintf("Wrote %s (A4 %.0f x %.0f mm; figure %.0f x %.0f mm, %.0f mm free below it)\n", out, SHEET_W, SHEET_H, PAGE_W, PAGE_H,
            SHEET_H - MARGIN_TOP - PAGE_H - MARGIN_BOTTOM))
print(data.frame(panel = panels$label, file = basename(panels$file), placed_mm = sprintf("%.0f x %.0f", panels$w, panels$h),
                 scale = sprintf("%.0f%%", 100 * panels$scale)), row.names = FALSE)
