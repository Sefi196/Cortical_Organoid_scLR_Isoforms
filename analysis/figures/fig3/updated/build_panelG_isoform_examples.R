#!/usr/bin/env Rscript
# Revision 15: y label "Fitted reads per cell" = predictSmooth's expected count per cell at
#   the mean offset, i.e. a cell with the geometric-mean TMM-adjusted library of ~8,320 reads (cache/tradeseq_mean_offset.rds).
# Revision 14: y = tradeSeq fitted counts exactly as predictSmooth returns them
#   (expected counts at tradeSeq's mean library offset, ~8,330 normalised reads); bands on the same scale.
# Revision 13: each isoform curve gets its pointwise 95% confidence
#   band from the tradeSeq model itself: the prediction design matrix tradeSeq builds for predictSmooth (.getPredictRangeDf +
#   predictGAM, as in plotSmoothers), its stored coefficients (rowData()$tradeSeq$beta) and their covariance (rowData()$tradeSeq$Sigma,
#   the matrix associationTest uses): eta = X beta + mean offset, se = sqrt(diag(X Sigma X')), band = exp(eta +/- 1.96 se). exp(eta)
#   reproduces predictSmooth exactly (checked per isoform). Cell-level model uncertainty: it does not include organoid-to-organoid
#   variation. No band on the gene line (its isoforms are separate models with no joint covariance). Cached:
#   cache/panelG_tradeseq_ci.rds.
# G_STYLE=smoothers draws tradeSeq's own plotSmoothers display
#   instead: one dot per cell (the cells tradeSeq assigned to the lineage, at their t_j), y = log(raw count + 1) - no binning, no
#   depth normalisation, as plotSmoothers does - with the curves as log(predictSmooth + 1) on the same axis. Output:
#   fig3_panelG_isoform_examples_smoothers.pdf (the default output is untouched).
# Revision 12 (tradeSeq output only):
#   the observed-data points (revisions 8-11) are removed. Each plot shows only tradeSeq output: the predictSmooth curves of the
#   isoforms (lines), their sum over all of the gene's fitted isoforms (dotted, "gene"), on tradeSeq's own pseudotime grid for the
#   lineage (100 points, min..max of the cells tradeSeq assigned), shown per 10,000 tradeSeq-normalised reads
#   (= predictSmooth / exp(mean offset) x 1e4; the mean offset is read from the fitted object, cache/tradeseq_mean_offset.rds).
#   The observed-overlay version is backed up in the session scratchpad.
# Revision 11: bins are now 10 EQUAL-WIDTH
#   slices of the pseudotime axis. tradeSeq itself never bins (every cell enters the GAM at its own pseudotime; knots at pseudotime
#   quantiles of all cells: 0.149 0.263 0.386 0.417 0.471 0.501 0.544 0.603). The earlier equal-COUNT bins put one point over the
#   whole first half of CFuPN, where only ~13% of its 3,544 assigned cells sit (43 217 68 42 99 | 323 705 413 865 769 per tenth).
#   Bins where no organoid has MIN_CELLS_ORG cells are left out.
# Revision 10. Everything now comes from the fitted
#   tradeSeq object (colData(sce)$tradeSeq$dm, tradeSeq 1.24): the cells tradeSeq assigned to the lineage (l1..l4; each cell to one
#   lineage, not every cell with a weight), its pseudotime t_j, and its per-cell offset (log library size x TMM factor, not the raw
#   library). Lines = predictSmooth / exp(mean offset) x 1e4 = exp(linear predictor) x 1e4 (predictSmooth sets the offset to the
#   mean over all cells and spans min..max of the assigned cells' t_j, min snapped to 0 when min/max < 0.01 - copied here for the
#   x scale). Points = 1e4 x summed reads / summed exp(offset) of the assigned cells in the bin, per organoid; so points and lines are
#   the same quantity, observed and fitted. (Revision 9 used raw library sizes, all weighted cells and a per-lineage geometric mean,
#   which put CPN curves ~17% too high and astroglia ~30% too low.)
# Revision 9: y = CP10k (counts per 10,000 reads, one reference depth for every panel and lineage). Fitted curves are rescaled from
#   tradeSeq's mean-offset scale (x 1e4 / the lineage's geometric-mean library size). Observed points are now pseudobulk: per
#   organoid, the bin's summed isoform reads / summed library x 1e4 (organoids with >= MIN_CELLS_ORG cells in the bin), plotted as
#   the mean over organoids with a bar spanning the organoids (min-max; the organoid is the replicate); bins with one organoid get
#   a point and no bar. (A t-based 95% CI was tried first: with the 2 one-month organoids that fill the early CPN and astroglia
#   bins it has 1 df and runs to the axis floor.)
# Fig 3 panels G, H, I (one PDF, three equal columns; the assembly letters them), revision 8 (2026-10-21). HMGB1 is the
# same-module example; all three show the gene as a dotted line. Each example = isoform structures over the tradeSeq fitted curves (lines) with the
# OBSERVED data underneath (points + 95% CI): depth-normalised mean expression in 8 equal-count pseudotime bins of the lineage's
# cells. Observed = count x (geometric-mean library size / library size), the scale tradeSeq predicts on (log library-size offset,
# predictions at the mean offset), so points and lines are directly comparable. CI = mean +/- 1.96 SE across cells.
#   G  HMGB1, CPN - same module (CPN-G02 early down, drawn in panel D): HMGB1-203 (canonical), -206, -202, all the same 215-aa protein,
#      differing in the first exon and 3'UTR length (resolvable at the 3' end; shares 44/36/17%), r 0.97.
#   H  GPM6A, CFuPN - divergent: canonical GPM6A-202 (278 aa, G08 late up) vs GPM6A-210 (other first exon; protein = GPM6A-202 minus aa 2-12,
#      267 aa, G03 late down). Proteins checked by translation from GENCODE v47 + hg38 (2026-10-26).
#   I  SRI, astroglia - divergent: canonical SRI-201 (198 aa, G06 late up) vs SRI-203 (alternative splice site; in-frame loss of
#      aa 102-141 = UniProt P30626 EF-hand 3 incl. Ca2+ site 2; same N- and C-terminus, 158 aa, G02 transient up).
# Structures: GENCODE v47; thick = CDS; introns shortened; exons > CAP_NT drawn shortened; black box = sequence (>= 30 nt) not
# shared by every isoform drawn. Curves: exploration script 47 cache (lineage1..4 = CFuPN, CPN, Astroglia, GlialPrec); gene = all
# fitted isoforms of the gene (dotted). Per-cell counts: tradeSeq SCE, cached to cache/panelG_percell_observed.rds.
# G_OBSERVED=0 draws the curves only. Earlier revisions (DCX heatmap, HNRNPF stack) are backed up in the session scratchpad.
# Built to its assembly slot (PANEL_W_MM x PANEL_H_MM), drawn S x larger and scaled back. Output (PDF only):
# fig3_panelG_isoform_examples.pdf
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- "."
source(file.path(ROOT, "analysis/figures/fig3/updated/fig3_pdf_helpers.R"))
TS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms")
RE <- file.path(TS, "association_npoints6_reanalysis")
OUT <- file.path(ROOT, "analysis/figures/fig3/updated")
GENCODE <- "data/ref_files/gencode.v47.annotation.gtf"
W <- as.numeric(Sys.getenv("PANEL_W_MM", "176.4")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "60"))
S <- 4
FONT <- "Arial"; BASE <- 6 * S; INK <- "#1A1A1A"; MUTED <- "#5A5A5A"
TXT <- function(pt) pt * S / .pt
LIN_IDX <- c(CFuPN = 1, CPN = 2, Astroglia = 3, GlialPrec = 4)
SAME_SHADES <- c("#3B3B3B", "#808080", "#B3B3B3"); CANON_COL <- "#3B3B3B"; DIV_COL <- "#B2182B"; GENE_COL <- "#1A1A1A"
MIN_UNIQ <- 30; CAP_NT <- 1200; STACK_ROWS <- 3
RIGHT_PT <- 62; LEFT_PT <- 21                                                   # label margin; left = the curve's y-axis width
FLOOR <- 0.01
SMOOTHERS <- Sys.getenv("G_STYLE") == "smoothers"
if (SMOOTHERS) {                                                                  # per-cell raw counts + tradeSeq assignments (cache from rev 10)
  pc <- readRDS(file.path(OUT, "cache/panelG_percell_observed.rds")); stopifnot(!is.null(pc$assigned))
}

EX <- list(
  list(gene = "HMGB1", lineage = "CPN", lin_lab = "CPN lineage", class = "same",
       ids = c("ENST00000341423.10", "ENST00000405805.5", "ENST00000339872.8"),
       note = "Same 215-aa protein; first exon and 3′UTR length differ"),
  list(gene = "GPM6A", lineage = "CFuPN", lin_lab = "CFuPN lineage", class = "divergent",
       ids = c("ENST00000393658.7", "ENST00000506894.5"), alt_type = "other first exon",
       note = "N-terminus 11 aa shorter; different first exon and 3′ end"),
  list(gene = "SRI", lineage = "Astroglia", lin_lab = "astroglial lineage", class = "divergent",
       ids = c("ENST00000265729.7", "ENST00000419179.5"), alt_type = "alt. splice site",
       note = "Lacks EF-hand 3 (40 aa); alternative splice site and 3′ end")
)
GENES <- vapply(EX, `[[`, "", "gene")

cur <- readRDS(file.path(RE, "exploration/regulator_targets/cache/47_all_transcript_curves.rds"))
gene_of <- sub("^[^-]+-", "", rownames(cur))
mem <- fread(file.path(RE, "herring_style_lineage_specific_isoform_trends/tables/02_lineage_module_membership.csv"),
             select = c("transcript_id", "lineage", "module", "trend_class"))
cols_of <- function(l) paste0("lineage", LIN_IDX[[l]], "_", 1:100)
rid <- function(tx, g) paste0(tx, "-", g)

# ── tradeSeq's mean offset (predictSmooth predicts at it); read once from the fitted object and cached ──
OFF_CACHE <- file.path(OUT, "cache/tradeseq_mean_offset.rds")
if (!file.exists(OFF_CACHE)) {
  suppressPackageStartupMessages(library(SingleCellExperiment))
  dm <- as.data.frame(colData(readRDS(file.path(TS, "full_sce_4lineage_all_isoforms.rds")))$tradeSeq$dm)
  dir.create(dirname(OFF_CACHE), showWarnings = FALSE); saveRDS(mean(dm[[grep("offset", names(dm))]]), OFF_CACHE)
}
MEAN_OFFSET <- readRDS(OFF_CACHE)                                                # 9.026 = log(~8,330 normalised reads)
gm_lib <- function(l) exp(MEAN_OFFSET)

# ── tradeSeq 95% confidence bands for every plotted isoform (cached) ──
CI_CACHE <- file.path(OUT, "cache/panelG_tradeseq_ci.rds")
need <- unlist(lapply(EX, function(e) paste(rid(e$ids, e$gene), e$lineage, sep = "|")))
ci <- if (file.exists(CI_CACHE)) readRDS(CI_CACHE) else list()
if (!all(need %in% names(ci))) {
  suppressPackageStartupMessages({ library(SingleCellExperiment); library(tradeSeq) })
  sce <- readRDS(file.path(TS, "full_sce_4lineage_all_isoforms.rds"))
  rd <- rowData(sce)$tradeSeq; beta <- as.matrix(rd$beta[[1]]); Sig <- rd$Sigma
  dm <- colData(sce)$tradeSeq$dm; Xlp <- colData(sce)$tradeSeq$X
  crv <- colData(sce)$crv; pst <- crv[, grep("pseudotime", colnames(crv))]
  for (k in setdiff(need, names(ci))) {
    id <- sub("\\|.*", "", k); l <- sub(".*\\|", "", k); i <- match(id, rownames(sce)); stopifnot(!is.na(i))
    dfp <- tradeSeq:::.getPredictRangeDf(dm, LIN_IDX[[l]], nPoints = 100)
    Xp <- tradeSeq:::predictGAM(lpmatrix = Xlp, df = dfp, pseudotime = pst)
    eta <- c(Xp %*% beta[i, ] + dfp$offset); se <- sqrt(rowSums((Xp %*% Sig[[i]]) * Xp))
    stopifnot(max(abs(exp(eta) - cur[id, cols_of(l)])) < 1e-6)                  # same curve as predictSmooth
    ci[[k]] <- data.table(fit = exp(eta), lo = exp(eta - 1.96 * se), hi = exp(eta + 1.96 * se))
  }
  dir.create(dirname(CI_CACHE), showWarnings = FALSE); saveRDS(ci, CI_CACHE); rm(sce); invisible(gc())
}

all_tx <- sub("\\..*", "", unlist(lapply(EX, `[[`, "ids")))
gtf <- fread(cmd = sprintf("grep -F %s %s | awk -F'\\t' '$3==\"exon\" || $3==\"CDS\"'",
                           paste(sprintf("-e 'transcript_id \"%s.'", all_tx), collapse = " "), GENCODE),
             header = FALSE, sep = "\t", select = c(3, 4, 5, 7, 9), col.names = c("type", "start", "end", "strand", "attr"))
gtf[, `:=`(tx = sub('.*transcript_id "([^".]+).*', "\\1", attr), tx_name = sub('.*transcript_name "([^"]+)".*', "\\1", attr),
           canonical = grepl("Ensembl_canonical", attr))][, attr := NULL]
stopifnot(setequal(unique(gtf$tx), all_tx))
info <- gtf[, .(tx_name = tx_name[1], canonical = canonical[1], aa = round(sum((end - start + 1)[type == "CDS"]) / 3)), by = tx]
inf <- function(id) info[tx == sub("\\..*", "", id)]
iso_cols <- function(e) if (e$class == "same") SAME_SHADES[seq_along(e$ids)] else c(CANON_COL, DIV_COL)

# parts of a's exons not covered by b's exons, >= MIN_UNIQ nt
only_in <- function(a, b) {
  out <- lapply(seq_len(nrow(a)), function(k) {
    segs <- data.table(s = a$start[k], e = a$end[k])
    for (j in seq_len(nrow(b))) {
      segs <- rbindlist(lapply(seq_len(nrow(segs)), function(m) {
        s0 <- segs$s[m]; e0 <- segs$e[m]
        if (b$end[j] < s0 || b$start[j] > e0) return(segs[m])
        rbind(if (b$start[j] > s0) data.table(s = s0, e = b$start[j] - 1), if (b$end[j] < e0) data.table(s = b$end[j] + 1, e = e0))
      }))
      if (!nrow(segs)) break
    }
    segs
  })
  r <- rbindlist(out)
  if (nrow(r)) r[e - s + 1 >= MIN_UNIQ] else data.table(s = integer(), e = integer())
}

structure_panel <- function(e) {
  ids <- sub("\\..*", "", e$ids); n <- length(ids)
  s <- gtf[tx %in% ids][, k := match(tx, ids)]
  if (s$strand[1] == "-") s[, c("start", "end") := .(-end, -start)]               # 5' to 3', left to right
  exn <- s[type == "exon"]
  blocks <- unique(exn[, .(start, end)])[order(start)]
  merged <- blocks[, .(start = start[1], end = max(end)), by = .(grp = cumsum(c(1, head(cummax(end), -1) < tail(start, -1))))]
  merged[, `:=`(len = end - start + 1, disp = pmin(end - start + 1, CAP_NT))]
  GAP <- max(30, 0.035 * sum(merged$disp))
  merged[, new_start := cumsum(c(0, head(disp, -1))) + (seq_len(.N) - 1) * GAP]
  to_x <- function(pos) { i <- findInterval(pos, merged$start); merged$new_start[i] + (pos - merged$start[i]) * merged$disp[i] / merged$len[i] }
  s[, y := (STACK_ROWS + 1) / 2 + (n + 1) / 2 - k]                                # centred: every structure block has the same height
  s[, `:=`(x0 = to_x(start), x1 = to_x(end) + 1)]
  exn <- s[type == "exon"]; cds <- s[type == "CDS"]
  uniq <- rbindlist(lapply(seq_len(n), function(i) {                              # sequence missing from at least one other isoform
    a <- exn[k == i]
    r <- rbindlist(lapply(setdiff(seq_len(n), i), function(j) only_in(a, exn[k == j])))
    if (!nrow(r)) return(NULL)
    unique(r)[, `:=`(k = i, y = a$y[1])]
  }))
  if (nrow(uniq)) uniq[, `:=`(x0 = to_x(s), x1 = to_x(e) + 1)]
  introns <- exn[order(k, start), .(xs = head(x1, -1), xe = tail(x0, -1)), by = .(k, y)]
  col_k <- iso_cols(e); lab_k <- if (e$class == "same") c("#3B3B3B", "#6E6E6E", "#8C8C8C")[seq_len(n)] else col_k
  lab <- unique(s[, .(k, y, tx)])[, text := sapply(tx, function(t) { f <- inf(t); sprintf("%s%s", f$tx_name, if (f$canonical) " (canonical)" else "") })]
  ggplot() +
    geom_segment(data = introns, aes(x = xs, xend = xe, y = y, yend = y), colour = col_k[introns$k], linewidth = 0.3 * S) +
    geom_rect(data = exn, aes(xmin = x0, xmax = x1, ymin = y - 0.13, ymax = y + 0.13), fill = col_k[exn$k], colour = NA) +
    geom_rect(data = cds, aes(xmin = x0, xmax = x1, ymin = y - 0.28, ymax = y + 0.28), fill = col_k[cds$k], colour = NA) +
    {if (nrow(uniq)) geom_rect(data = uniq, aes(xmin = x0, xmax = x1, ymin = y - 0.36, ymax = y + 0.36), fill = NA, colour = "black", linewidth = 0.3 * S)} +
    geom_text(data = lab, aes(x = 1.03 * max(s$x1), y = y + 0.06, label = text), colour = lab_k[lab$k], hjust = 0, vjust = 0, size = TXT(4.8), family = FONT,
              fontface = "bold") +
    geom_text(data = lab, aes(x = 1.03 * max(s$x1), y = y - 0.08, label = tx), colour = lab_k[lab$k], hjust = 0, vjust = 1, size = TXT(4.2),
              family = FONT) +                                                    # ENST ID under the name
    coord_cartesian(xlim = c(0, max(s$x1)), ylim = c(0.5, STACK_ROWS + 0.5), expand = FALSE, clip = "off") +
    theme_void(base_family = FONT) + theme(plot.margin = margin(0, RIGHT_PT * S, 0, LEFT_PT * S))   # x-range lines up with the curves
}

curve_panel <- function(e) {
  cc <- cols_of(e$lineage); t <- seq(0, 1, length.out = 100); ids <- rid(e$ids, e$gene); stopifnot(all(ids %in% rownames(cur)))
  modl <- function(id) { m <- mem[transcript_id == id & lineage == e$lineage]; if (nrow(m)) sprintf("%s %s", sub(".*-", "", m$module), m$trend_class) else "no module" }
  cols <- iso_cols(e)
  sc <- 1                                                                         # rev 14: plain tradeSeq fitted counts (no per-10,000 rescale)
  d <- rbindlist(lapply(seq_along(ids), function(i) data.table(series = as.character(i), t = t, y = pmax(cur[ids[i], cc] * sc, FLOOR))))
  tot <- data.table(t = t, y = pmax(colSums(cur[gene_of == e$gene, cc, drop = FALSE]) * sc, FLOOR))
  if (e$class == "same") {
    mods <- unique(sapply(ids, modl))
    lab <- data.table(y = exp(mean(log(d[t == 1, y]))), colour = "#6E6E6E", text = sprintf("%d isoforms\n%s", length(ids), paste(mods, collapse = "; ")))
  } else {
    # start -> end of the fitted curve, so the level of each isoform can be read despite the log axis
    se <- function(id) sprintf("%s \u2192 %s", format(signif(cur[id, cc[1]], 2), scientific = FALSE), format(signif(cur[id, cc[100]], 2), scientific = FALSE))
    lab <- data.table(y = pmax(c(tail(d[series == "1", y], 1), tail(d[series == "2", y], 1)), 0.04), colour = cols,   # 4-line label stays above the x axis
                      text = c(sprintf("Canonical\n%s aa\n%s\n%s", { stopifnot(inf(ids[1])$canonical); inf(ids[1])$aa }, modl(ids[1]), se(ids[1])),
                               sprintf("%s\n%s aa\n%s\n%s", e$alt_type, inf(ids[2])$aa, modl(ids[2]), se(ids[2]))))
  }
  ser_col <- c(setNames(cols, as.character(seq_along(ids))), gene = GENE_COL)
  p <- ggplot()
  if (SMOOTHERS) return(smoothers_panel(e, ids, cols, lab))
  band <- rbindlist(lapply(seq_along(ids), function(i) { b <- ci[[paste(ids[i], e$lineage, sep = "|")]]
    data.table(series = as.character(i), t = t, lo = pmax(b$lo * sc, FLOOR), hi = pmax(b$hi * sc, FLOOR)) }))
  p + geom_hline(yintercept = c(0.01, 0.1, 1, 10), colour = "grey90", linewidth = 0.25 * S) +   # faint guides for the log axis
    geom_ribbon(data = band, aes(t, ymin = lo, ymax = hi, group = series), fill = cols[as.integer(band$series)], alpha = 0.22) +
    geom_line(data = tot, aes(t, y), colour = GENE_COL, linetype = "22", linewidth = 0.35 * S) +
    geom_line(data = d, aes(t, y, group = series), colour = cols[as.integer(d$series)], linewidth = 0.55 * S) +
    annotate("text", x = 0.02, y = tot$y[1] * 1.55, label = "gene", hjust = 0, vjust = 0, size = TXT(4.6), colour = GENE_COL, family = FONT) +
    geom_text(data = lab, aes(x = 1.04, y = y, label = text), colour = lab$colour, hjust = 0, vjust = 0.5, size = TXT(5), family = FONT, lineheight = 0.95) +
    scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0)) +
    coord_cartesian(xlim = c(-0.02, 1.02), ylim = c(FLOOR, 60), expand = FALSE, clip = "off") +   # coord limits: bands and labels are kept
    labs(x = "Pseudotime", y = "Fitted reads per cell\n(log scale)") +   # coord (not scale) limits: labels sit outside
    theme_classic(base_family = FONT, base_size = BASE) +
    theme(axis.text = element_text(size = BASE - S, colour = "black"), axis.title = element_text(size = BASE - S),
          axis.line = element_line(linewidth = 0.3 * S), axis.ticks = element_line(linewidth = 0.3 * S),
          axis.title.y = element_text(lineheight = 0.95), axis.ticks.length = unit(1.4 * S, "pt"), plot.margin = margin(S, RIGHT_PT * S, 0, S))
}

smoothers_panel <- function(e, ids, cols, lab) {                                 # tradeSeq plotSmoothers(), drawn in this figure's style
  j <- LIN_IDX[[e$lineage]]; w <- pc$assigned[, j] == 1; pt <- pc$t[w, j]
  t0 <- if (min(pt) / max(pt) < 0.01) 0 else min(pt); x <- (pt - t0) / (max(pt) - t0)
  cc <- cols_of(e$lineage); t <- seq(0, 1, length.out = 100)
  dots <- rbindlist(lapply(seq_along(ids), function(i) data.table(series = i, x = x, y = log1p(pc$counts[ids[i], w]))))
  dots <- dots[sample(.N)]                                                       # no series always on top
  fit <- rbindlist(lapply(seq_along(ids), function(i) data.table(series = i, t = t, y = log1p(pmax(cur[ids[i], cc], 0)))))
  tot <- data.table(t = t, y = log1p(colSums(cur[gene_of == e$gene, cc, drop = FALSE])))
  lab[, y := log1p(if (e$class == "same") exp(mean(log(pmax(cur[ids, cc[100]], 1e-3)))) else pmax(cur[ids, cc[100]], 0))]
  ggplot() +
    geom_point(data = dots, aes(x, y), colour = cols[dots$series], size = 0.35 * S, alpha = 0.25, stroke = 0) +
    geom_line(data = tot, aes(t, y), colour = GENE_COL, linetype = "22", linewidth = 0.35 * S) +
    geom_line(data = fit, aes(t, y, group = series), colour = "white", linewidth = 1.0 * S) +
    geom_line(data = fit, aes(t, y, group = series), colour = cols[fit$series], linewidth = 0.55 * S) +
    annotate("text", x = 0.02, y = tot$y[1] + 0.12, label = "gene", hjust = 0, vjust = 0, size = TXT(4.6), colour = GENE_COL, family = FONT) +
    geom_text(data = lab, aes(x = 1.04, y = y, label = text), colour = lab$colour, hjust = 0, vjust = 0.5, size = TXT(5), family = FONT, lineheight = 0.95) +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0)) +
    coord_cartesian(xlim = c(-0.02, 1.02), clip = "off") + labs(x = "Pseudotime", y = "log(count + 1)") +
    theme_classic(base_family = FONT, base_size = BASE) +
    theme(axis.text = element_text(size = BASE - S, colour = "black"), axis.title = element_text(size = BASE - S),
          axis.line = element_line(linewidth = 0.3 * S), axis.ticks = element_line(linewidth = 0.3 * S),
          axis.ticks.length = unit(1.4 * S, "pt"), plot.margin = margin(S, RIGHT_PT * S, 0, S))
}

example <- function(e, i) {
  sub_col <- if (e$class == "same") "#6E6E6E" else DIV_COL
  wrap_elements(full = (structure_panel(e) / curve_panel(e)) + plot_layout(heights = c(0.27, 1)) +
                  plot_annotation(title = sprintf("%s, %s", e$gene, e$lin_lab),
                                  subtitle = sprintf("%s\n%s", if (e$class == "same") "Same module" else "Divergent pair", e$note),
                                  theme = theme(plot.title = element_text(size = BASE, face = "bold", family = FONT, margin = margin(b = 0.5 * S)),
                                                plot.subtitle = element_text(size = BASE - 1.2 * S, family = FONT, face = "bold", colour = sub_col,
                                                                             lineheight = 1.05, margin = margin(b = 1.5 * S)),
                                                plot.margin = margin(0, 2 * S, 0, if (i > 1) 4.5 / 25.4 * 72 * S else 0))))   # room for the H / I letter
}
pg <- wrap_plots(lapply(seq_along(EX), function(i) example(EX[[i]], i)), nrow = 1)
out <- file.path(OUT, if (SMOOTHERS) "fig3_panelG_isoform_examples_smoothers.pdf" else "fig3_panelG_isoform_examples.pdf")
save_pdf_scaled(pg, out, W, H, S)
cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", out, W, H))
print(info)
