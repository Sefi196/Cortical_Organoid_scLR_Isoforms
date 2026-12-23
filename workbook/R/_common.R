# Helpers for every page of the code workbook.
# The workbook does not re-run the analyses: each page shows the script behind a panel (code, the files it reads and writes, how to
# run it) and the panel that script wrote, converted from its PDF for display.

suppressPackageStartupMessages({
  library(data.table)
  library(knitr)
  library(htmltools)
})

# Project root: every script is run from this folder and every path below is under it
ROOT <- "/data/scratch/projects/punim1441/Project_cortex_organoid_LRsc/2026_LR_cortex_organoids_quarto"
fp <- function(x) ifelse(grepl("^/", x), x, file.path(ROOT, x))
# code shown on the pages is read from the code repository (the folder above workbook/); data and figures from ROOT
CODE_ROOT <- normalizePath("..")
REPO_URL <- trimws(readLines("repo_url.txt", warn = FALSE)[1])   # the code repository
cp_code <- function(path) {
  p <- file.path(CODE_ROOT, path)
  cat(path, if (file.exists(p)) "repo" else "project", "\n", file = file.path(CODE_ROOT, ".release", "code_requests.log"), append = TRUE)
  if (file.exists(p)) p else fp(path)
}
# paths are shown relative to the project folder (given once, on the home page)
rel <- function(x) sub(paste0("^", ROOT, "/?"), "", x)

# The code of a script for display: the file unchanged, except that its long header comment (working notes) is left out
script_code <- function(path) {
  x <- readLines(cp_code(path), warn = FALSE)
  i <- 1
  while (i <= length(x) && (grepl("^\\s*#", x[i]) || !nzchar(trimws(x[i])))) i <- i + 1
  x[i:length(x)]                                       # the path is shown above the code (chunk option filename)
}

# Lab-book style code box: the script, the command (run from the project folder) and what it makes.
# `reads` are listed only when they are downloadable inputs (name contains "Zenodo" or "ENA"); `time` is not shown.
files_table <- function(script, run = NULL, reads = NULL, writes = NULL, time = NULL, note = NULL) {
  code_list <- function(v) tags$div(lapply(v, function(x) tags$div(class = "fp", tags$code(rel(x)))))
  dl <- if (length(reads) && !is.null(names(reads))) reads[grepl("Zenodo|ENA", names(reads))] else character(0)
  run <- run %||% sprintf("Rscript %s", script)
  rows <- list(
    tags$tr(tags$td("Script"), tags$td(tags$code(rel(script)))),
    tags$tr(tags$td("Run"), tags$td(tags$pre(class = "run", run))),
    if (length(dl)) tags$tr(tags$td("Download"), tags$td(lapply(seq_along(dl), function(i)
      tags$div(class = "fp", tags$code(rel(dl[i])), tags$span(class = "made-by", names(dl)[i]))))),
    if (length(writes)) tags$tr(tags$td("Makes"), tags$td(code_list(writes))),
    if (!is.null(note)) tags$tr(tags$td("Note"), tags$td(note)))
  browsable(tags$table(class = "files-table", `data-quarto-disable-processing` = "true", tags$tbody(rows)))
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# A panel as the script wrote it: the PDF converted to PNG for display (cached in images/panels/, redone when the PDF changes)
pdf_png <- function(pdf, page = 1, dpi = 170) {
  src <- fp(pdf); stopifnot(file.exists(src))
  out <- file.path("images/panels", sub("\\.pdf$", if (page > 1) sprintf("_p%d.png", page) else ".png", basename(src)))
  if (!file.exists(out) || file.mtime(out) < file.mtime(src))
    system2("pdftoppm", c("-png", "-r", dpi, "-f", page, "-l", page, "-singlefile", shQuote(src), shQuote(sub("\\.png$", "", out))))
  out
}
panel <- function(pdf, width = 100, page = 1) {
  pdfs <- pdf; n <- length(pdfs)
  imgs <- lapply(pdfs, function(f) tags$img(src = pdf_png(f, page), style = sprintf("width:%.1f%%;", if (n > 1) 100 / n - 1 else 100)))
  browsable(tags$figure(class = "panel-out", style = sprintf("max-width:%d%%;", width),
    tags$div(class = "panel-imgs", imgs),
    tags$figcaption(lapply(pdfs, function(f) tags$div(tags$code(rel(f)))))))
}

# Tables: small ones static, long ones searchable
show_table <- function(df, caption = NULL, max_static = 12, digits = 3) {
  df <- as.data.frame(df)
  if (nrow(df) > max_static && requireNamespace("DT", quietly = TRUE)) {
    DT::datatable(df, caption = caption, rownames = FALSE, class = "compact stripe hover",
                  options = list(pageLength = 10, scrollX = TRUE, dom = "ftip"))
  } else {
    knitr::kable(df, caption = caption, digits = digits, format.args = list(big.mark = ","))
  }
}
read_out <- function(path, ...) fread(fp(path), ...)
table_path <- function(path) browsable(tags$p(class = "out-path", "File: ", tags$code(rel(path))))

options(knitr.kable.NA = "")
fmt_p <- function(x) ifelse(is.na(x), "", ifelse(x < 0.001, formatC(x, format = "e", digits = 1), formatC(x, format = "g", digits = 2)))
fmt <- function(x, digits = 0) formatC(x, format = "f", digits = digits, big.mark = ",")

# ---- helpers for the processing pages ----
# R code of a Quarto notebook: the R chunks in order, with the notebook's section headings kept as comments
qmd_code <- function(path, from = NULL, to = NULL) {
  x <- readLines(cp_code(path), warn = FALSE); out <- character(0); inside <- FALSE; on <- is.null(from)
  for (l in x) {
    if (!on && !is.null(from) && grepl(from, l)) on <- TRUE
    if (on && !is.null(to) && grepl(to, l) && length(out)) break
    if (!on) next
    if (!inside && grepl("^```\\{r", l)) { inside <- TRUE; next }
    if (inside && grepl("^```\\s*$", l)) { inside <- FALSE; out <- c(out, ""); next }
    if (inside) { if (!grepl("^#\\|", l)) out <- c(out, l) }
    else if (grepl("^#{2,3} ", l)) out <- c(out, paste0("# ---- ", gsub("\\*", "", sub("^#+ ", "", l)), " ----"))
  }
  while (length(out) && !nzchar(out[length(out)])) out <- out[-length(out)]
  out
}
# a PNG made by an earlier run, copied into the site (images/processing/) and shown with its original path
png_copy <- function(src, name) {
  dir.create("images/processing", showWarnings = FALSE, recursive = TRUE)
  out <- file.path("images/processing", name)
  if (!file.exists(out)) file.copy(fp(src), out)
  out
}
fig_html <- function(img, path, width = 100) sprintf(
  '<figure class="panel-out" style="max-width:%d%%;"><div class="panel-imgs">%s</div><figcaption>%s</figcaption></figure>',
  width, paste(sprintf('<img src="%s" style="width:%.1f%%;">', img, if (length(img) > 1) 100 / length(img) - 1 else 100), collapse = ""),
  paste(sprintf("<div><code>%s</code></div>", rel(path)), collapse = ""))

# ---- panels that exist only on an assembled figure page ----
# crop a region of a page (fractions of the page width/height from the top left) to PNG, in images/panels/
pdf_crop <- function(pdf, name, x, y, w, h, page = 1, dpi = 200) {
  src <- fp(pdf); stopifnot(file.exists(src)); out <- file.path("images/panels", paste0(name, ".png"))
  if (!file.exists(out) || file.mtime(out) < file.mtime(src)) {
    info <- system2("pdfinfo", c("-f", page, "-l", page, shQuote(src)), stdout = TRUE)
    sz <- as.numeric(strsplit(sub(".*:\\s*([0-9.]+) x ([0-9.]+).*", "\\1 \\2", grep("^Page.*size", info, value = TRUE)[1]), " ")[[1]]) * dpi / 72
    system2("pdftoppm", c("-png", "-r", dpi, "-f", page, "-l", page, "-x", round(x * sz[1]), "-y", round(y * sz[2]),
                          "-W", round(w * sz[1]), "-H", round(h * sz[2]), "-singlefile", shQuote(src), shQuote(sub("\\.png$", "", out))))
  }
  out
}
panel_crop <- function(pdf, name, x, y, w, h, width = 100) browsable(tags$figure(class = "panel-out", style = sprintf("max-width:%d%%;", width),
  tags$div(class = "panel-imgs", tags$img(src = pdf_crop(pdf, name, x, y, w, h), style = "width:100%;")),
  tags$figcaption(tags$div("Cropped from the figure page ", tags$code(rel(pdf))))))
# only the R chunks of a notebook whose code matches `pattern`
qmd_chunks <- function(path, pattern) {
  x <- readLines(cp_code(path), warn = FALSE); s <- grep("^```\\{r", x); e <- grep("^```\\s*$", x); out <- character(0)
  for (i in s) { j <- e[e > i][1]; b <- x[(i + 1):(j - 1)]; b <- b[!grepl("^#\\|", b)]
    if (any(grepl(pattern, b))) out <- c(out, b, "") }
  out
}
# a cluster job file without account, e-mail and log-path lines
slurm_code <- function(path) { x <- readLines(cp_code(path), warn = FALSE); x[!grepl("^#SBATCH\\s+--(mail|account|output|error)", x)] }
# selected line ranges of a long script, with "# ..." where lines are left out
script_lines <- function(path, ranges, note = NULL) {
  x <- readLines(cp_code(path), warn = FALSE); if (!is.list(ranges)) ranges <- list(ranges)
  out <- if (is.null(note)) character(0) else c(paste0("# (", note, ")"), "")
  for (r in ranges) out <- c(out, x[r[1]:min(r[2], length(x))], "", "# ...", "")
  out
}
# cell-type names as shown in the figures (the objects keep the original names)
display_ct <- function(x) { m <- c("Progenitors neurons" = "Projection neurons", "CH" = "Cortical hem",
  "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons")
  ifelse(x %in% names(m), m[x], x) }
display_ct_text <- function(x) { m <- c("Progenitors neurons" = "Projection neurons", "pre-delaminating Neural Crest" = "Neural crest",
  "Preplate/Subplate Neurons" = "Preplate/subplate neurons"); for (k in names(m)) x <- gsub(k, m[[k]], x, fixed = TRUE)
  gsub("(^|[ |])CH($|[ |])", "\\1Cortical hem\\2", x) }
