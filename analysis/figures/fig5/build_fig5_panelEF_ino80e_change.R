#!/usr/bin/env Rscript
# =============================================================================
# Fig 5E + 5F, INO80E (2026-11-02, v27).
# Every earlier version marked significance on a cell-type tile although the tests are pairwise (21 comparisons), so a mark never said
# "compared with what". Here every tile is compared with ONE reference cell type (default the progenitors, the cell type neurons come from):
#   E  two heatmaps, same rows (gene, then two isoforms) and columns (7 broad cell types):
#      Expression  value = CPM (organoid pseudobulks, mean over organoids); colour = log2(CPM / reference CPM);
#                  * = DESeq2 padj < 0.05 in that cell type vs the reference (gene DGE, isoform DTE; Fig. 2 lineage analysis)
#      Usage       value = % of the gene's reads (gene >= 20 reads per pseudobulk, mean over organoids); colour = difference from the
#                  reference (percentage points); * = DTUrtle transcript q < 0.05 vs the reference (rw19 cache)
#      reference column = white. Other isoforms of the gene are not shown.
#   F  GENCODE v47 structures of the two isoforms (thick = coding; dark = highlighted sequence, see FIG_EX_HL; red arc = the junction whose
#      splicing QTL colocalises with the risk signal, FIG_EX_JUNC) and the lead isoform-level TWAS Z of each (rw54).
# Defaults draw Fig 5E/F (INO80E: Real et al., 2025 junction QTL chr16:30001040-30005220, PP4 = 0.96). Other genes (Fig. S13, built by
# build_figS13_risk_examples.R) via env:
#   FIG_EX_GENE, FIG_EX_DIS, FIG_EX_REF (reference cell type), FIG_EX_IDS (two ENST, top row first), FIG_EX_SUBS ("a|b" second-line labels),
#   FIG_EX_RED (row 1/2 drawn in the risk colour, 0 = none), FIG_EX_HL (coding1 / coding2 = coding sequence only in the top / bottom isoform; only1 / only2 = sequence
#   >= 20 nt only in the top / bottom isoform; any = either), FIG_EX_UNOTE (note for the dark sequence), FIG_EX_JUNC ("exon end,next exon start"; "" = no arc),
#   FIG_EX_JNOTE (note for the arc, or a plain text line when there is no arc), FIG_EX_KEYS (0 = no colour keys), FIG_EX_OUT (output stem).
# Outputs: analysis/figures/fig5/fig5_panel_E_ino80e_change.pdf + fig5_panel_F_ino80e_risk.pdf (same height, rows aligned; side by side in
# build_fig5_assembly.R FIG5_LAYOUT=final2), or <FIG_EX_OUT>_E.pdf / _F.pdf. Run from the project root (~1 min).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); RW <- file.path(ROOT, "output/risk_where_expressed"); FIG <- file.path(ROOT, "analysis/figures/fig5")
GTF <- "data/ref_files/gencode.v47.annotation.gtf"
source(file.path(FIG, "fig5_style.R"))
DE <- FIG5_DE_DIR   # broad groups per FIG5_GROUPS (fig5_style.R; default = 9 revised groups, 2026-12-10)
OLDG <- FIG5_GROUPS == "old"
GENE_COL <- "#6A51A3"; MIN_GENE <- 20
GENE <- Sys.getenv("FIG_EX_GENE", "INO80E"); DISX <- Sys.getenv("FIG_EX_DIS", "SCZ"); REFCT <- Sys.getenv("FIG_EX_REF", if (OLDG) "Progenitors" else "aRG")
# INO80E defaults (2026-12-18): -201 (SCZ risk isoform) on top, -207 (canonical; its only SCZ row was Walker 2019's gene-level result,
# excluded) underneath. Fig. S13 passes its own IDS/SUBS/RED/HL, so it is unaffected.
# v38 (2026-12-18): -207 (canonical, not a risk isoform) on top,
# -201 (SCZ risk isoform, red) underneath; FIG_EX_RED = 2 and FIG_EX_HL = coding1 follow the swap (the dark exon is -207's).
IDS <- strsplit(Sys.getenv("FIG_EX_IDS", "ENST00000563197,ENST00000304516"), ",")[[1]]
SUBS <- strsplit(Sys.getenv("FIG_EX_SUBS", "canonical; not a risk isoform|SCZ risk isoform"), "|", fixed = TRUE)[[1]]
RED <- as.integer(Sys.getenv("FIG_EX_RED", "2")); HL <- Sys.getenv("FIG_EX_HL", "coding1"); UNOTE <- Sys.getenv("FIG_EX_UNOTE", "")
JUNC <- suppressWarnings(as.numeric(strsplit(Sys.getenv("FIG_EX_JUNC", "30001040,30005221"), ",")[[1]]))
JNOTE <- Sys.getenv("FIG_EX_JNOTE", "skipping junction; its splicing QTL\ncolocalises with SCZ (PP4 = 0.96)")
KEYS <- Sys.getenv("FIG_EX_KEYS", "1") == "1"; OUT <- Sys.getenv("FIG_EX_OUT", "")
# FIG_EX_WIDE=1 (2026-11-02): E and F each full width (180 mm), stacked,
# text x1.25; F gets its own two-row geometry with big structures and Z bars. Default 0 = side-by-side panels (Fig. S13 rows).
WIDE <- Sys.getenv("FIG_EX_WIDE", "0") == "1"; K <- if (WIDE) 1.25 else 1
# FIG_EX_ABS=1 (default; 2026-11-02): plain values, no reference column and no
# per-tile stars; expression colour = CPM vs the row's highest, usage colour = % (0 to FIG_EX_UMAX). The tested switch is one bracket in the
# (empty) gene row of the usage heatmap: FIG_EX_BRACKET = "cell type A,cell type B,label". FIG_EX_ABS=0 = the earlier vs-reference version.
ABS <- Sys.getenv("FIG_EX_ABS", "1") == "1"
# third field "auto" (default with the revised groups) = "DTU q = <transcript q of the risk-coloured isoform (FIG_EX_RED; else the smaller q)>"
# looked up in the DTUrtle cache for that comparison, so the label always matches the run (old labels were typed in by hand).
# v38: several brackets separated by ";", drawn stacked (first = lowest)
BRKS <- lapply(strsplit(Sys.getenv("FIG_EX_BRACKET", if (OLDG) "Progenitors,Deep_layer,DTU q ≤ 3 × 10⁻⁷" else "aRG,Preplate,auto;aRG,DL_PN,auto"),
                        ";")[[1]], function(b) strsplit(b, ",")[[1]])
# FIG_EX_VKEY (v30, 2026-11-06): an ordinary vertical colour
# bar right of each heatmap (smooth gradient, ticks, short title) instead of the strips under it. Default on for the full-width Fig 5
# layout (FIG_EX_WIDE=1, plain values); Fig. S13's side-by-side rows keep the strips (no room for two bars there).
# FIG_EX_KEYSTYLE (v30b, same day):
# "short" (default for wide + plain values) = an ordinary horizontal colour bar, ~1/3 of the heatmap's width, centred under each heatmap,
# title left, ticks + labels below; "vertical" = the v30 bars right of the heatmaps; "strip" = the old full-width strips.
KSTYLE <- Sys.getenv("FIG_EX_KEYSTYLE", if (WIDE && ABS) "short" else "strip"); stopifnot(KSTYLE %in% c("short", "vertical", "strip"))
VKEY <- KSTYLE == "vertical" && KEYS && ABS; SKEY <- KSTYLE == "short" && KEYS && ABS
if (WIDE) TXT <- function(pt) pt * K * S / .pt
# column headers: the narrow Fig. S13 heatmaps (not WIDE) cannot fit "Deep-/layer" etc. side by side with 9 groups -> compact labels
CT_HDR <- if (!WIDE && !OLDG) c(aRG = "aRG", oRG = "oRG", IP = "IP", Preplate = "Pre-\nplate", DL_PN = "DL\nPNs", UL_PN = "UL\nPNs",
                                 IN = "INs", Astroglia = "Astro-\nglia", OPC = "OPC") else CT_SHORT
stopifnot(length(IDS) == 2, length(SUBS) == 2, REFCT %in% CT)
REFLAB <- tolower(CT_LAB[[REFCT]])
gtx <- fread(cmd = sprintf("grep -P '\\t(transcript|CDS)\\t' %s | grep -E 'transcript_id \"(%s)\\.'", GTF, paste(IDS, collapse = "|")),
             header = FALSE, sep = "\t", select = c(3, 4, 5, 9), col.names = c("type", "start", "end", "attr"), quote = "")
gtx[, id := sub('.*transcript_id "([^".]+).*', "\\1", attr)]
ISO <- gtx[type == "transcript", .(id, name = sub('.*transcript_name "([^"]+)".*', "\\1", attr), biotype = sub('.*transcript_type "([^"]+)".*', "\\1", attr))]
ISO <- merge(ISO, gtx[type == "CDS", .(aa = sum(end - start + 1) / 3), by = id], by = "id", all.x = TRUE)[match(IDS, id)]   # GENCODE CDS excludes the stop codon
ISO[, `:=`(sub = SUBS, col = fifelse(seq_len(.N) == RED, RISK_COL, INK),
           prot = fifelse(biotype == "protein_coding" & !is.na(aa), sprintf("%.0f aa", aa), gsub("_", " ", sub("nonsense_mediated_decay", "NMD", biotype))))]

# ---- pseudobulks: organoid x broad cell type DESeq2 input (fig5_iso_pb, fig5_style.R) ----
pb <- fig5_iso_pb(function(f) grepl(paste0("-", GENE, "$"), f))
pb[, group := gsub("-", "_", sub("^[^_]+_", "", sample))][, tot := sum(count), by = sample]
stopifnot(setequal(unique(pb$group), CT))
fid <- unique(pb$feature); ISO[, feature := fid[match(id, sub("\\..*", "", fid))]]; stopifnot(!anyNA(ISO$feature))
ex <- rbind(pb[, .(val = 1e6 * tot[1] / lib[1]), by = .(sample, group)][, .(val = mean(val)), by = group][, feature := "gene"],
            pb[feature %in% ISO$feature, .(val = 1e6 * count / lib), by = .(sample, group, feature)][, .(val = mean(val)), by = .(group, feature)])
us <- pb[feature %in% ISO$feature & tot >= MIN_GENE, .(val = mean(100 * count / tot)), by = .(group, feature)]
ex[, chg := log2(val / val[group == REFCT]), by = feature]; us[, chg := val - val[group == REFCT], by = feature]

# ---- tests vs the reference cell type ----
rdDE <- function(file, keep) rbindlist(lapply(list.dirs(DE, recursive = FALSE), function(d) { f <- file.path(d, file); if (!file.exists(f)) return(NULL)
  fread(f)[feature %in% keep & (condition_1 == REFCT | condition_2 == REFCT), .(feature, group = fifelse(condition_1 == REFCT, condition_2, condition_1), padj)] }))
de <- rbind(rdDE("RNA_full_results.csv", GENE)[, feature := "gene"], rdDE("iso_full_results.csv", ISO$feature))
ex <- merge(ex, de, by = c("feature", "group"), all.x = TRUE)[, sig := !is.na(padj) & padj < 0.05]
dtu <- readRDS(FIG5_RW19_DTU)[gene == GENE & feature %in% ISO$feature & (A == REFCT | B == REFCT)]
dtu <- dtu[, .(feature, group = fifelse(A == REFCT, B, A), q = tx_q)]
us <- merge(us, dtu, by = c("feature", "group"), all.x = TRUE)[, sig := !is.na(q) & q < 0.05]
ex[group == REFCT, sig := FALSE]; us[group == REFCT, sig := FALSE]
print(ex[order(feature, match(group, CT)), .(feature = substr(feature, 1, 15), group, cpm = round(val, 1), log2_vs_ref = round(chg, 2), padj = signif(padj, 2))])
print(us[order(feature, match(group, CT)), .(feature = substr(feature, 1, 15), group, pct = round(val), pts_vs_ref = round(chg), q = signif(q, 2))])
BRKS <- lapply(BRKS, function(BRK) { if (length(BRK) == 3 && BRK[3] == "auto") {   # bracket label from the DTUrtle cache (transcript q, stage-wise)
  bq <- readRDS(FIG5_RW19_DTU)[gene == GENE & feature %in% ISO$feature & ((A == BRK[1] & B == BRK[2]) | (A == BRK[2] & B == BRK[1]))]
  stopifnot(nrow(bq) >= 1)
  qv <- if (RED %in% 1:2 && ISO$feature[RED] %in% bq$feature) bq[feature == ISO$feature[RED], tx_q] else min(bq$tx_q, na.rm = TRUE)
  sup <- function(n) chartr("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079", as.character(n))
  e <- floor(log10(signif(qv, 1))); m1 <- round(signif(qv, 1) / 10^e)
  BRK[3] <- if (is.na(qv)) "DTU n.s." else if (qv >= 0.001) sprintf("DTU q = %s", format(signif(qv, 1))) else
    sprintf("DTU q = %s \u00d7 10%s", m1, sup(e))
  cat(sprintf("bracket %s vs %s: transcript q = %.3g -> '%s'\n", BRK[1], BRK[2], qv, BRK[3]))
}; BRK })
z <- fread(file.path(RW, "rw54_risk_isoform_direction.csv"))[disorder == DISX & tx %in% ISO$id, .(id = tx, z_lead)]
ISO <- merge(ISO, z, by = "id", all.x = TRUE, sort = FALSE)[match(IDS, id)]

# ---- geometry (mm); E and F share the row positions ----
S <- 4; RH <- 7.2; TOP <- 28; LAB <- 24; CW <- 84 / (2 * length(CT)); GH <- 5.5   # 84 mm for both heatmaps (= 6 mm x 14 with 7 groups)
if (WIDE) { RH <- 9; TOP <- 34; LAB <- 33; GH <- 8; CW <- (180 - 1 - LAB - 2 - GH) / (2 * length(CT)) }
LGW <- 11                                                                 # mm per vertical colour bar block (bar + ticks + labels)
if (VKEY) { GH <- LGW; CW <- ((if (WIDE) 180 else LAB + 2 + 2 * length(CT) * CW + GH + 1) - LAB - 2 - 2 * LGW) / (2 * length(CT)) }
rows <- data.table(feature = c("gene", ISO$feature), name = c(paste(GENE, "gene"), ISO$name), sub = c("", ISO$sub), col = c(GENE_COL, ISO$col))
rows[, y := TOP - (seq_len(.N) - 0.5) * RH - fifelse(feature == "gene", 0, 1.6 * K)]
LINE_Y <- rows$y[1] - RH / 2 - 0.8 * K; BOT <- min(rows$y) - RH / 2
CANON_ROW <- which(grepl("canonical", ISO$sub)) + 1                      # grey band behind the canonical isoform's row
X1 <- LAB + 2; x1 <- X1 + (seq_along(CT) - 0.5) * CW; X1E <- X1 + length(CT) * CW
X2 <- X1E + GH; x2 <- X2 + (seq_along(CT) - 0.5) * CW; X2E <- X2 + length(CT) * CW
W_E <- X2E + (if (VKEY) LGW else 1); YTOP <- TOP + 12 * K; KY <- BOT - 3.2 * K
SBH <- 1.6 * K; KYS <- BOT - 1.2 - SBH / 2                                   # short bar: height + centre line
YBOT <- if (SKEY) KYS - SBH / 2 - 3.6 * K else if (KEYS && !VKEY) KY - (if (ABS) 3.4 else 7.4) * K else BOT - 1.2; H <- YTOP - YBOT
EMAX <- log2(3); UMAXC <- 25
div <- scales::gradient_n_pal(c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"), seq(-1, 1, length.out = 5))
lum <- function(col) { m <- grDevices::col2rgb(col) / 255; 0.2126 * m[1, ] + 0.7152 * m[2, ] + 0.0722 * m[3, ] }
ex[, `:=`(x = x1[match(group, CT)], y = rows$y[match(feature, rows$feature)], fill = fifelse(group == REFCT, "#FFFFFF", div(pmax(-1, pmin(1, chg / EMAX)))))]
us[, `:=`(x = x2[match(group, CT)], y = rows$y[match(feature, rows$feature)], fill = fifelse(group == REFCT, "#FFFFFF", div(pmax(-1, pmin(1, chg / UMAXC)))))]
ex[, lab := paste0(fifelse(val >= 10, sprintf("%.0f", val), sprintf("%.1f", val)), fifelse(sig, "*", ""))]
us[, lab := paste0(sprintf("%.0f", val), fifelse(sig, "*", ""))]
epal <- scales::gradient_n_pal(c("#FFFFFF", "#DADAEB", "#9E9AC8", "#6A51A3", "#3F007D"), seq(0, 1, length.out = 5))
UMAX <- as.numeric(Sys.getenv("FIG_EX_UMAX", ceiling(max(us$val) / 10) * 10))
upal <- scales::gradient_n_pal(c("#FFFFFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"), seq(0, 1, length.out = 5))
# v29 (2026-11-05): expression colour = CPM on ONE scale shared
# by every tile (0 to FIG_EX_EMAX, default the highest CPM rounded up to 10). FIG_EX_EROW=1 = the earlier per-row scaling.
EROW <- Sys.getenv("FIG_EX_EROW", "0") == "1"
EMAXA <- as.numeric(Sys.getenv("FIG_EX_EMAX", ceiling(max(ex$val) / 5) * 5))
if (ABS) {
  if (EROW) ex[, fill := epal(val / max(val)), by = feature] else ex[, fill := epal(pmin(val / EMAXA, 1))]
  us[, fill := upal(pmin(val / UMAX, 1))]
  ex[, lab := fifelse(val >= 10, sprintf("%.0f", val), sprintf("%.1f", val))]; us[, lab := sprintf("%.0f", val)]; ex[, sig := FALSE]; us[, sig := FALSE]
}
nd <- CJ(feature = ISO$feature, group = CT)[!us, on = c("feature", "group")][, `:=`(x = x2[match(group, CT)], y = rows$y[match(feature, rows$feature)])]
tc <- function(d) fifelse(lum(d$fill) < 0.5, "white", INK)
TW <- CW - 0.35; TH <- RH - 0.7
band <- function(xmin, xmax) if (length(CANON_ROW)) geom_rect(aes(xmin = xmin, xmax = xmax, ymin = rows$y[CANON_ROW] - RH / 2 + 0.05,
                                                                  ymax = rows$y[CANON_ROW] + RH / 2 - 0.05), fill = "#F1F1F1")

hdr <- function(xs) list(
  annotate("tile", x = xs, y = TOP + 0.7 * K, width = CW - 0.35, height = 0.8 * K, fill = CT_COLS[CT]),
  annotate("text", x = xs, y = TOP + 1.5 * K, label = CT_HDR[CT], vjust = 0, size = TXT(4.4), family = FONT, lineheight = 0.85),
  (if (!ABS) annotate("text", x = xs[match(REFCT, CT)], y = TOP + 6.4 * K, label = "(ref.)", size = TXT(4.2), family = FONT, colour = MUTED)))
# with vertical colour bars the grey canonical band and the black separator stop at each heatmap's edge, so the bars sit on white
SPANS <- if (VKEY) list(c(0.5, X1E + 0.3), c(X2 - 0.3, X2E + 0.3)) else list(c(0.5, W_E - 0.2))
pE <- ggplot() + lapply(SPANS, function(s) band(s[1], s[2])) +
  hdr(x1) + hdr(x2) +
  annotate("text", x = (X1 + X1E) / 2, y = TOP + 9.6 * K, label = "Expression (CPM)", size = TXT(5.6), family = FONT, fontface = "bold") +
  annotate("text", x = (X2 + X2E) / 2, y = TOP + 9.6 * K, label = sprintf("Usage (%% of %s reads)", GENE), size = TXT(5.6), family = FONT, fontface = "bold") +
  annotate("text", x = LAB, y = rows$y + fifelse(nzchar(rows$sub), 1.1 * K, 0), label = rows$name, hjust = 1, size = TXT(5.6), family = FONT, fontface = "bold",
           colour = rows$col) +
  annotate("text", x = LAB, y = rows[nzchar(sub), y] - 1.6 * K, label = rows[nzchar(sub), sub], hjust = 1, size = TXT(4.5), family = FONT, colour = MUTED) +
  annotate("tile", x = ex$x, y = ex$y, width = TW, height = TH, fill = ex$fill, colour = fifelse(ex$group == REFCT & !ABS, "grey60", NA), linewidth = 0.15 * S) +
  annotate("text", x = ex$x, y = ex$y, label = ex$lab, size = TXT(5), family = FONT, colour = tc(ex), fontface = fifelse(ex$sig, "bold", "plain")) +
  annotate("tile", x = us$x, y = us$y, width = TW, height = TH, fill = us$fill, colour = fifelse(us$group == REFCT & !ABS, "grey60", NA), linewidth = 0.15 * S) +
  annotate("text", x = us$x, y = us$y, label = us$lab, size = TXT(5), family = FONT, colour = tc(us), fontface = fifelse(us$sig, "bold", "plain")) +
  (if (nrow(nd)) list(annotate("tile", x = nd$x, y = nd$y, width = TW, height = TH, fill = "#E6E6E6"),
                      annotate("text", x = nd$x, y = nd$y, label = "n.d.", size = TXT(4.2), family = FONT, colour = MUTED))) +
  lapply(SPANS, function(s) annotate("segment", x = s[1], xend = s[2], y = LINE_Y, yend = LINE_Y, colour = "black", linewidth = 0.35 * S))
BSTEP <- 3.0 * K                                                           # rise per extra bracket
for (j in seq_along(BRKS)) { BRK <- BRKS[[j]]; if (!(ABS && length(BRK) == 3)) next
  bx <- x2[match(BRK[1:2], CT)]; stopifnot(!anyNA(bx)); by0 <- rows$y[1] - 1.2 * K - (length(BRKS) - 1) * BSTEP / 2 + (j - 1) * BSTEP
  pE <- pE + annotate("segment", x = bx[1], xend = bx[2], y = by0, yend = by0, linewidth = 0.3 * S) +
    annotate("segment", x = bx, xend = bx, y = by0, yend = by0 - (if (j == 1) 1.3 * K else BSTEP - 0.4 * K), linewidth = 0.3 * S) +
    annotate("text", x = mean(bx), y = by0 + 1.3 * K, label = BRK[3], size = TXT(4.4), family = FONT)
}
# keys: two colour bars (change from the reference) + the star
kv <- seq(-1, 1, length.out = 41); KW <- length(CT) * CW - 6
RW_LAB <- if (WIDE) REFLAB else "the reference"          # Fig 5 names the reference; Fig. S13 rows mix references
key_bar <- function(x0, labs, title) list(
  annotate("tile", x = x0 + 3 + (kv + 1) / 2 * KW, y = KY, width = KW / 40 * 1.03, height = 1.2 * K, fill = div(kv)),
  annotate("text", x = x0 + 3 + c(0, 0.5, 1) * KW, y = KY - 1.75 * K, label = labs, size = TXT(4.4), family = FONT),
  annotate("text", x = x0 + 3 + KW / 2, y = KY + 1.75 * K, label = title, size = TXT(4.4), family = FONT))
kv01 <- seq(0, 1, length.out = 41)
key_seq <- function(x0, pal, labs, title) list(
  annotate("tile", x = x0 + 3 + kv01 * KW, y = KY, width = KW / 40 * 1.03, height = 1.2 * K, fill = pal(kv01)),
  annotate("text", x = x0 + 3 + c(0, 1) * KW, y = KY - 1.75 * K, label = labs, size = TXT(4.4), family = FONT),
  annotate("text", x = x0 + 3 + KW / 2, y = KY + 1.75 * K, label = title, size = TXT(4.4), family = FONT))
# vertical bar (VKEY): title on top, smooth raster gradient, ticks + labels on the right, spanning the heatmap's rows
key_vert <- function(xe, pal, vmax, title, labs = NULL) {
  bx0 <- xe + 1.8; bx1 <- bx0 + 2.4; yt <- rows$y[1] + RH / 2 - 0.35; y1 <- yt - 3.4 * K; y0 <- BOT + 0.35
  tk <- if (is.null(labs)) { v <- pretty(c(0, vmax), n = 4); v <- v[v <= vmax + 1e-9]; data.table(f = v / vmax, lab = format(v, trim = TRUE)) } else
    data.table(f = c(0, 1), lab = labs)
  tk[, y := y0 + f * (y1 - y0)]
  list(annotation_raster(matrix(pal(seq(1, 0, length.out = 256)), ncol = 1), xmin = bx0, xmax = bx1, ymin = y0, ymax = y1, interpolate = TRUE),
       annotate("segment", x = bx1, xend = bx1 + 0.6, y = tk$y, yend = tk$y, linewidth = 0.12 * S, colour = INK),
       annotate("text", x = bx1 + 1.0, y = tk$y, label = tk$lab, hjust = 0, size = TXT(4.4), family = FONT, lineheight = 0.85),
       annotate("text", x = bx0, y = yt, label = title, hjust = 0, vjust = 1, size = TXT(4.6), family = FONT))
}
if (VKEY) pE <- pE + (if (EROW) key_vert(X1E, epal, 1, "CPM", c("0", "row\nmax")) else key_vert(X1E, epal, EMAXA, "CPM")) +
  key_vert(X2E, upal, UMAX, "%")
# short horizontal bar (SKEY): centred under the heatmap, smooth raster gradient, title on the left, ticks + labels underneath
key_short <- function(xc, pal, vmax, title, labs = NULL, w = 24) {
  bx0 <- xc - w / 2; bx1 <- xc + w / 2; y0 <- KYS - SBH / 2; y1 <- KYS + SBH / 2
  tk <- if (is.null(labs)) { v <- pretty(c(0, vmax), n = 4); v <- v[v <= vmax + 1e-9]; data.table(f = v / vmax, lab = format(v, trim = TRUE)) } else
    data.table(f = c(0, 1), lab = labs)
  tk[, x := bx0 + f * w]
  list(annotation_raster(matrix(pal(seq(0, 1, length.out = 256)), nrow = 1), xmin = bx0, xmax = bx1, ymin = y0, ymax = y1, interpolate = TRUE),
       annotate("segment", x = tk$x, xend = tk$x, y = y0, yend = y0 - 0.5 * K, linewidth = 0.12 * S, colour = INK),
       annotate("text", x = tk$x, y = y0 - 0.8 * K, label = tk$lab, vjust = 1, size = TXT(4.4), family = FONT),
       annotate("text", x = bx0 - 1.5, y = KYS, label = title, hjust = 1, size = TXT(4.6), family = FONT))
}
if (SKEY) pE <- pE + (if (EROW) key_short((X1 + X1E) / 2, epal, 1, "CPM", c("0", "row max")) else key_short((X1 + X1E) / 2, epal, EMAXA, "CPM")) +
  key_short((X2 + X2E) / 2, upal, UMAX, "Usage (%)")   # v31
if (KEYS && ABS && !VKEY && !SKEY) pE <- pE + (if (EROW) key_seq(X1, epal, c("0", "row's highest"), "colour: CPM relative to the row's highest") else
                               key_seq(X1, epal, c("0", sprintf("%g CPM", EMAXA)), "colour: CPM")) +
  key_seq(X2, upal, c("0%", paste0(UMAX, "%")), "colour: % of the gene's reads")   # S13 shares this key across genes (2026-11-06)
if (KEYS && !ABS) pE <- pE + key_bar(X1, c("≤ ⅓×", "same", "≥ 3×"), paste("colour: fold change from", RW_LAB)) +
  key_bar(X2, c(sprintf("≤ −%d", UMAXC), "same", sprintf("≥ +%d", UMAXC)), paste("colour: change from", RW_LAB, "(% points)")) +
  annotate("text", x = X1, y = KY - 5.3 * K, hjust = 0, size = TXT(4.4), family = FONT,
           label = paste("* differs significantly from", RW_LAB, "(expression: DESeq2 padj < 0.05; usage: DTUrtle q < 0.05)"))
pE <- pE + scale_x_continuous(limits = c(0, W_E), expand = c(0, 0)) + scale_y_continuous(limits = c(YBOT, YTOP), expand = c(0, 0)) +
  coord_fixed(clip = "off") + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
out_e <- if (nzchar(OUT)) paste0(OUT, "_E.pdf") else file.path(FIG, "fig5_panel_E_ino80e_change.pdf")
save_pdf_scaled(pE, out_e, W_E, H, S); cat(sprintf("Wrote %s (%.0f x %.0f mm)\n", out_e, W_E, H))

# ---- F: structures + risk Z ----
g1 <- fread(cmd = sprintf("grep -F %s %s", paste(sprintf("-e %s", shQuote(sprintf('transcript_id "%s.', ISO$id))), collapse = " "), GTF),
            header = FALSE, sep = "\t", select = c(3, 4, 5, 7, 9), col.names = c("type", "start", "end", "strand", "attr"), quote = "")
g1[, id := sub('.*transcript_id "([^".]+).*', "\\1", attr)]; STR <- unique(g1$strand); stopifnot(length(STR) == 1)
e <- g1[type %in% c("exon", "CDS"), .(id, type, start, end)]
segs <- unique(e[type == "exon", .(start, end)])
bk <- sort(unique(c(segs$start, segs$end + 1, e[type == "CDS", c(start, end + 1)])))
pc <- data.table(s = head(bk, -1), e = tail(bk, -1) - 1)[, cov := vapply(seq_len(.N), function(k) any(segs$start <= s[k] & segs$end >= e[k]), TRUE)][cov == TRUE]
pc[, w := pmin(log10(e - s + 10) * 0.55, 2.2)][, gap := c(0, (tail(s, -1) - head(e, -1) - 1) > 0)][, x0 := cumsum(c(0, head(w, -1)) + gap * 0.6)][, x1 := x0 + w]
MX <- max(pc$x1); flipx <- function(x) if (STR == "-") MX - x else x            # draw 5' -> 3' left to right
inx <- function(i, ty) { r <- e[id == i & type == ty]; pc[, vapply(seq_len(.N), function(k) any(r$start <= s[k] & r$end >= e[k]), TRUE)] }
st <- rbindlist(lapply(seq_len(nrow(ISO)), function(k) { i <- ISO$id[k]; ex1 <- inx(i, "exon"); cd <- inx(i, "CDS"); oth <- inx(ISO$id[-k], "exon")
  pc[ex1, .(s, e, x0, x1, coding = cd[ex1], only = !oth[ex1], feature = ISO$feature[k], k = k)] }))
st[, y := rows$y[match(feature, rows$feature)]]
st[, dark := switch(HL, coding1 = k == 1 & only & coding, coding2 = k == 2 & only & coding, only1 = k == 1 & only & (e - s + 1) >= 20, only2 = k == 2 & only & (e - s + 1) >= 20,
                    any = only & (e - s + 1) >= 20)]
hl <- st[dark == TRUE]; hl_nt <- sum(hl$e - hl$s + 1)
cat(sprintf("highlighted sequence: %s (%d nt)\n", paste(sprintf("%d-%d (iso %d)", hl$s, hl$e, hl$k), collapse = "; "), hl_nt))
if (!nzchar(UNOTE)) UNOTE <- sprintf("exon skipped by %s (%d nt, %d aa)", ISO$name[setdiff(seq_len(nrow(ISO)), unique(hl$k))[1]], hl_nt, hl_nt / 3)
ARC <- length(JUNC) == 2 && all(is.finite(JUNC))
if (ARC) {
  kj <- st[e == JUNC[1], unique(k)]; kj <- kj[kj %in% st[s == JUNC[2], k] & vapply(kj, function(k) !any(st$k == k & st$s > JUNC[1] & st$e < JUNC[2]), TRUE)]
  stopifnot(length(kj) == 1)                                               # the isoform that splices exon end -> next exon start directly
  xa <- flipx(st[k == kj & e == JUNC[1], x1]); xb <- flipx(st[k == kj & s == JUNC[2], x0])
}
st[, c("x0", "x1") := .(pmin(flipx(x0), flipx(x1)), pmax(flipx(x0), flipx(x1)))]
out_f <- if (nzchar(OUT)) paste0(OUT, "_F.pdf") else file.path(FIG, "fig5_panel_F_ino80e_risk.pdf")
if (WIDE) {   # full-width F: two rows, big structures, wide Z axis, the two notes on one line underneath
  ZSTYLE <- Sys.getenv("FIG_EX_RISKSTYLE", "direction") == "z"   # "direction" = arrow + "lower/higher expression"
  RHF <- 9.5; ZH <- 14; fy <- -(seq_len(2) - 0.5) * RHF
  FL <- 33; SX0 <- FL + 3; SW <- 92; sk <- SW / MX; X_Z <- SX0 + SW + 12 + ZH; ZK <- ZH / 9; W_F <- 180
  st[, `:=`(y = fy[k], X0 = SX0 + x0 * sk, X1 = SX0 + x1 * sk, hh = fifelse(coding, RHF * 0.22, RHF * 0.11))]
  sb <- st[, .(X0 = min(X0), X1 = max(X1)), by = .(k, y)]
  if (ARC) arc <- data.table(t = seq(0, 1, length.out = 60))[, `:=`(x = SX0 + (xa + (xb - xa) * t) * sk, y = fy[kj] + RHF * 0.22 + 2.6 * 4 * t * (1 - t))]
  zr <- ISO[!is.na(z_lead)]; zy <- fy[match(zr$feature, ISO$feature)]
  HT <- (if (ZSTYLE) 9.6 else 4.0) * K; BT <- min(fy) - RHF / 2;   # no Z axis labels in the direction style -> header sits lower
  NY <- BT - 3.4 * K; FB <- NY - 2.4 * K; cr <- which(grepl("canonical", ISO$sub))
  JN1 <- gsub("\n", " ", JNOTE)
  pF <- ggplot() +
    (if (length(cr)) annotate("rect", xmin = 0.5, xmax = W_F - 0.5, ymin = fy[cr] - RHF / 2 + 0.05, ymax = fy[cr] + RHF / 2 - 0.05, fill = "#F1F1F1")) +
    annotate("text", x = SX0 + SW / 2, y = HT, label = "Structure", size = TXT(5.6), family = FONT, fontface = "bold") +
    (if (ZSTYLE) list(
    annotate("text", x = X_Z, y = HT, label = paste(DISX, "risk (isoform TWAS Z)"), size = TXT(5.6), family = FONT, fontface = "bold"),
    annotate("text", x = X_Z + c(-1, 1) * ZH * 0.5, y = 4.3 * K, label = c("lower", "higher"), size = TXT(4.4), family = FONT, colour = c("#2166AC", "#B2182B")),
    annotate("text", x = X_Z + c(-8, 0, 8) * ZK, y = 1.6 * K, label = c("−8", "0", "8"), size = TXT(4.3), family = FONT))) +
    (if (!ZSTYLE) annotate("text", x = X_Z, y = HT, label = paste("Predicted change with", DISX, "risk"), size = TXT(5.6), family = FONT,
                           fontface = "bold")) +
    annotate("text", x = FL, y = fy + 1.2 * K, label = ISO$name, hjust = 1, size = TXT(5.6), family = FONT, fontface = "bold", colour = ISO$col) +
    annotate("text", x = FL, y = fy - 1.7 * K, label = ISO$prot, hjust = 1, size = TXT(4.5), family = FONT, colour = MUTED) +
    annotate("segment", x = sb$X0, xend = sb$X1, y = sb$y, yend = sb$y, colour = "grey50", linewidth = 0.25 * S) +
    annotate("rect", xmin = st$X0, xmax = st$X1, ymin = st$y - st$hh, ymax = st$y + st$hh, fill = fifelse(st$dark, INK, "#A6A6A6")) +
    (if (ARC) annotate("path", x = arc$x, y = arc$y, colour = RISK_COL, linewidth = 0.45 * S)) +
    (if (ZSTYLE) list(
    annotate("segment", x = X_Z, xend = X_Z, y = BT, yend = 0, linewidth = 0.3 * S),
    annotate("segment", x = X_Z + c(-8, 8) * ZK, xend = X_Z + c(-8, 8) * ZK, y = BT, yend = 0, linewidth = 0.15 * S, colour = "grey70", linetype = "22"),
    (if (nrow(zr)) list(annotate("rect", xmin = X_Z + pmin(zr$z_lead, 0) * ZK, xmax = X_Z + pmax(zr$z_lead, 0) * ZK, ymin = zy - RHF * 0.24, ymax = zy + RHF * 0.24,
                                 fill = fifelse(zr$z_lead > 0, "#B2182B", "#2166AC")),
                        annotate("text", x = X_Z + ZH + 0.8, y = zy, label = sub("-", "−", sprintf("%+.1f", zr$z_lead)), hjust = 0, size = TXT(4.8), family = FONT,
                                 colour = fifelse(zr$z_lead > 0, "#B2182B", "#2166AC")))),
    # 2026-12-10 (Walker 2019 excluded, code/risk_sources.R): an isoform with no isoform-level risk row (INO80E-207, whose only SCZ row was
    # Walker's gene-level FOCUS result) is labelled across its Z slot, on the row's own background so the axis line does not run through it
    (if (any(is.na(ISO$z_lead))) { nz <- which(is.na(ISO$z_lead)); list(
      annotate("rect", xmin = X_Z - 9.5, xmax = X_Z + 9.5, ymin = fy[nz] - 1.6 * K, ymax = fy[nz] + 1.6 * K, fill = fifelse(nz %in% cr, "#F1F1F1", "white")),
      annotate("text", x = X_Z, y = fy[nz], label = paste("not a", DISX, "risk isoform"), size = TXT(4.4), family = FONT, colour = MUTED)) })
    )) +
    (if (!ZSTYLE && nrow(zr)) { dn <- zr$z_lead < 0; tri <- rbindlist(lapply(seq_along(zy), function(j) {
      cx <- X_Z - 11; h <- 1.15 * K; w <- 1.25 * K; sg <- if (dn[j]) -1 else 1
      data.table(g = j, x = cx + c(-w, w, 0), y = zy[j] + sg * c(-h, -h, h) * 0.75) }))
      list(annotate("polygon", x = tri$x, y = tri$y, group = tri$g, fill = rep(fifelse(dn, "#2166AC", "#B2182B"), each = 3)),
           annotate("text", x = X_Z - 8.8, y = zy, label = paste0(fifelse(dn, "lower", "higher"), " expression\nassociated with ", DISX, " risk"), hjust = 0, lineheight = 0.95,
                    size = TXT(4.8), family = FONT, colour = fifelse(dn, "#2166AC", "#B2182B"))) }) +
    (if (!ZSTYLE && any(is.na(ISO$z_lead))) annotate("text", x = X_Z, y = fy[is.na(ISO$z_lead)], label = paste("not a", DISX, "risk isoform"),
                                                    size = TXT(4.6), family = FONT, colour = MUTED)) +
    (if (nrow(hl)) list(annotate("rect", xmin = SX0, xmax = SX0 + 1.8, ymin = NY - RHF * 0.2, ymax = NY + RHF * 0.2, fill = INK),
                        annotate("text", x = SX0 + 3, y = NY, hjust = 0, size = TXT(4.4), family = FONT, label = UNOTE))) +
    (if (ARC) list(annotate("path", x = SX0 + 58 + c(0, 1, 2), y = NY + c(-0.5, 0.6, -0.5), colour = RISK_COL, linewidth = 0.45 * S),
                   annotate("text", x = SX0 + 61, y = NY, hjust = 0, size = TXT(4.4), family = FONT, label = JN1))) +
    scale_x_continuous(limits = c(0, W_F), expand = c(0, 0)) + scale_y_continuous(limits = c(FB, HT + 2.2 * K), expand = c(0, 0)) +
    coord_fixed(clip = "off") + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
  HF <- HT + 2.2 * K - FB; save_pdf_scaled(pF, out_f, W_F, HF, S)
  cat(sprintf("Wrote %s (%.0f x %.0f mm; wide)\n", out_f, W_F, HF)); quit(save = "no")
}
FL <- 13.5; SX0 <- FL + 1; SW <- 25; sk <- SW / MX; X_Z <- SX0 + SW + 9.5; ZK <- 5.8 / 9; W_F <- X_Z + 5.8 + 6.5
st[, `:=`(X0 = SX0 + x0 * sk, X1 = SX0 + x1 * sk, hh = fifelse(coding, RH * 0.2, RH * 0.1))]
sb <- st[, .(X0 = min(X0), X1 = max(X1)), by = .(k, y)]
if (ARC) { yk <- rows$y[kj + 1]; arc <- data.table(t = seq(0, 1, length.out = 40))[, `:=`(x = SX0 + (xa + (xb - xa) * t) * sk, y = yk + RH * 0.2 + 2.1 * 4 * t * (1 - t))] }
fr <- rows[-1]; zr <- ISO[!is.na(z_lead)]; zy <- fr$y[match(zr$feature, fr$feature)]
# 2026-12-18 (Z not comparable across studies): the narrow layout (Fig. S13 rows) also shows only the direction
# by default; FIG_EX_RISKSTYLE=z restores the Z bars
ZN <- Sys.getenv("FIG_EX_RISKSTYLE", "direction") == "z"
dn <- zr$z_lead < 0
triN <- rbindlist(lapply(seq_along(zy), function(j) { cx <- X_Z - 4.6; h <- 1.0; w <- 1.1; sg <- if (dn[j]) -1 else 1
  data.table(g = j, x = cx + c(-w, w, 0), y = zy[j] + sg * c(-h, -h, h) * 0.75) }))
pF <- ggplot() + band(0.2, W_F - 0.2) +
  annotate("text", x = SX0 + SW / 2, y = TOP + 9.6, label = "Structure", size = TXT(5.6), family = FONT, fontface = "bold") +
  annotate("text", x = X_Z, y = TOP + 9.6, label = paste(DISX, "risk"), size = TXT(5.6), family = FONT, fontface = "bold") +
  (if (ZN) list(
  annotate("text", x = X_Z, y = TOP + 6.6, label = "isoform TWAS Z", size = TXT(4.4), family = FONT, colour = MUTED),
  annotate("text", x = X_Z + c(-1, 1) * 3.6, y = TOP + 3.9, label = c("lower", "higher"), size = TXT(4.4), family = FONT, colour = c("#2166AC", "#B2182B")),
  annotate("text", x = X_Z + c(-8, 0, 8) * ZK, y = TOP + 1.5, label = c("−8", "0", "8"), size = TXT(4.3), family = FONT)) else
  annotate("text", x = X_Z, y = TOP + 5.6, label = "predicted change\nin expression", size = TXT(4.4), family = FONT, colour = MUTED, lineheight = 0.95)) +
  annotate("text", x = FL, y = fr$y + 1.1, label = fr$name, hjust = 1, size = TXT(4.9), family = FONT, fontface = "bold", colour = fr$col) +
  annotate("text", x = FL, y = fr$y - 1.5, label = ISO$prot, hjust = 1, size = TXT(4.5), family = FONT, colour = MUTED) +
  annotate("segment", x = sb$X0, xend = sb$X1, y = sb$y, yend = sb$y, colour = "grey50", linewidth = 0.2 * S) +
  annotate("rect", xmin = st$X0, xmax = st$X1, ymin = st$y - st$hh, ymax = st$y + st$hh, fill = fifelse(st$dark, INK, "#A6A6A6")) +
  (if (ARC) annotate("path", x = arc$x, y = arc$y, colour = RISK_COL, linewidth = 0.35 * S)) +
  (if (ZN) list(
  annotate("segment", x = X_Z, xend = X_Z, y = BOT, yend = LINE_Y + 0.4, linewidth = 0.25 * S),
  annotate("segment", x = X_Z + c(-8, 8) * ZK, xend = X_Z + c(-8, 8) * ZK, y = BOT, yend = LINE_Y + 0.4, linewidth = 0.15 * S, colour = "grey70", linetype = "22"),
  (if (nrow(zr)) list(annotate("rect", xmin = X_Z + pmin(zr$z_lead, 0) * ZK, xmax = X_Z + pmax(zr$z_lead, 0) * ZK, ymin = zy - RH * 0.22, ymax = zy + RH * 0.22,
                               fill = fifelse(zr$z_lead > 0, "#B2182B", "#2166AC")),
                      annotate("text", x = X_Z + 5.8 + 0.5, y = zy, label = sub("-", "−", sprintf("%+.1f", zr$z_lead)), hjust = 0, size = TXT(4.8), family = FONT,
                               colour = fifelse(zr$z_lead > 0, "#B2182B", "#2166AC")))),
  (if (any(is.na(ISO$z_lead))) annotate("text", x = X_Z + 5.8 + 0.5, y = fr$y[is.na(ISO$z_lead)], label = "–", hjust = 0, size = TXT(4.8),
                                        family = FONT, colour = MUTED))) else list(
  (if (nrow(zr)) list(annotate("polygon", x = triN$x, y = triN$y, group = triN$g, fill = rep(fifelse(dn, "#2166AC", "#B2182B"), each = 3)),
                      annotate("text", x = X_Z - 3.0, y = zy, label = paste0(fifelse(dn, "lower", "higher"), "\nexpression"), hjust = 0, lineheight = 0.95,
                               size = TXT(4.8), family = FONT, colour = fifelse(dn, "#2166AC", "#B2182B")))),
  (if (any(is.na(ISO$z_lead))) annotate("text", x = X_Z, y = fr$y[is.na(ISO$z_lead)], label = paste0("not a ", DISX, "\nrisk isoform"), lineheight = 0.95,
                                        size = TXT(4.6), family = FONT, colour = MUTED)))) +
  annotate("segment", x = 0.2, xend = W_F - 0.2, y = LINE_Y, yend = LINE_Y, colour = "black", linewidth = 0.35 * S) +
  # notes in the (otherwise empty) gene row: the dark sequence and the QTL junction (or a text-only evidence line)
  (if (nrow(hl)) list(annotate("rect", xmin = 1, xmax = 2.6, ymin = rows$y[1] + 2.0 - RH * 0.2, ymax = rows$y[1] + 2.0 + RH * 0.2, fill = INK),
                      annotate("text", x = 3.6, y = rows$y[1] + 2.0, hjust = 0, size = TXT(4.4), family = FONT, label = UNOTE))) +
  (if (ARC) annotate("path", x = c(1, 1.8, 2.6), y = rows$y[1] - 0.6 + c(-0.4, 0.5, -0.4), colour = RISK_COL, linewidth = 0.35 * S)) +
  (if (nzchar(JNOTE)) annotate("text", x = if (ARC) 3.6 else 1, y = rows$y[1] - 0.6, hjust = 0, vjust = 0.75, size = TXT(4.4), family = FONT,
                               lineheight = 0.95, label = JNOTE)) +
  scale_x_continuous(limits = c(0, W_F), expand = c(0, 0)) + scale_y_continuous(limits = c(YBOT, YTOP), expand = c(0, 0)) +
  coord_fixed(clip = "off") + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
save_pdf_scaled(pF, out_f, W_F, H, S); cat(sprintf("Wrote %s (%.0f x %.0f mm); E + F = %.0f mm\n", out_f, W_F, H, W_E + W_F))
