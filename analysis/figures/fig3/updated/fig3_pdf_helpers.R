# Shared by the Fig 3 panel builders. cairo_pdf (Pango 1.50) rounds glyph positions to whole device points, which spaces
# letters unevenly at 5-6 pt ("pois on"). The builders therefore draw everything S times larger (font sizes, line widths,
# margins multiplied by S) on an S-times-larger page, and save_pdf_scaled() lets Ghostscript scale the vector PDF back to
# W x H mm. Text stays text and fonts stay embedded. See memory cairo-pdf-small-text-spacing.
save_pdf_scaled <- function(p, out, W, H, S) {
  big <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(big, p, width = W * S, height = H * S, units = "mm", device = grDevices::cairo_pdf)
  mm2pt <- function(mm) round(mm / 25.4 * 72, 2)
  rc <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dFIXEDMEDIA",
                        "-dPDFFitPage", sprintf("-dDEVICEWIDTHPOINTS=%s", mm2pt(W)), sprintf("-dDEVICEHEIGHTPOINTS=%s", mm2pt(H)),
                        "-dEmbedAllFonts=true", "-dSubsetFonts=true", "-o", shQuote(out), shQuote(big)))
  stopifnot(rc == 0, file.exists(out))
  invisible(out)
}

# Opt-in fix for ggrastr::rasterise (2026-11-25). ggrastr captures each rasterised layer on a transparent canvas; fully transparent
# pixels are stored as BLACK in the PDF image (alpha 0). Viewers that downsample the image (any on-screen view, most exports)
# blend that black into the dot edges, so tiny dots render far darker than their colour (#EEEEEE points showed as ~#BBBBBB). This
# re-registers ggrastr's makeContext.rasteriser so transparent pixels become white at alpha 1/255 (cairo premultiplies, so alpha 0
# would lose the colour again): dots then render at their true colour, the 0.4% white veil is invisible. Call once per session,
# before any ggsave. Existing scripts that do not call it are unchanged.
ggrastr_white_transparent <- function() {
  orig <- getFromNamespace("makeContext.rasteriser", "ggrastr")
  src <- deparse(orig); i <- grep("grid::rasterGrob\\(cap", src); stopifnot(length(i) == 1)
  src <- append(src, '    cap[toupper(cap) %in% c("TRANSPARENT", "#00000000") | substr(cap, 8, 9) == "00"] <- "#FFFFFF01"', after = i - 1)
  patched <- eval(parse(text = src)); environment(patched) <- asNamespace("ggrastr")
  registerS3method("makeContext", "rasteriser", patched, envir = asNamespace("ggrastr"))
  invisible(TRUE)
}
