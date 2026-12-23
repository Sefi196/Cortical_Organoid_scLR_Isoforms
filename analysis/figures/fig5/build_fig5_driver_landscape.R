#!/usr/bin/env Rscript
# =============================================================================
# Fig 5 driver landscape (2026-10-30). The 62-switch landscape layout (build_fig5_panelE_switch_table.R), one
# row per risk isoform, for the 10 isoforms contributing most to each disorder's scDRS lean (rw60 / rw61 driver table).
#   expression ISOFORM expression: the risk isoform's own CPM per broad cell type (library = all isoform reads; mean over organoid
#              pseudobulks), scaled to its highest cell type (white -> purple);
#              the "Highest isoform CPM" column gives that value
#   usage      the risk isoform's share of its gene's reads in the 7 broad cell types (organoid pseudobulks of the DESeq2 lineage analysis,
#              pseudobulks with gene >= MIN_GENE reads; mean over organoids); 0% blue -> 50% white -> 100% red; n.d. = no pseudobulk
#   up / down  DTUrtle (default since 2026-11-06, see "DTUrtle marks" below): higher / lower usage than in >= 1 other cell type at
#              transcript q < 0.05. Before: DESCRIPTIVE, share >= UP_PTS points or >= UP_FOLD-fold (and >= 1 point) above / below the
#              isoform's mean share over the cell types (FIG5_DRV_MARK=desc). The organoid test (kept in the values CSV as test_call / fdr) passes in only 5 of 310 tiles: the cell type vs all
#              others, quasibinomial GLM of risk-isoform reads vs the rest of the gene's reads on the organoid
#              pseudobulks (>= 2 pseudobulks on each side); BH over all rows x cell types; drawn when FDR < 0.05 and the difference is
#              >= MIN_PTS points or >= MIN_FOLD-fold
#   Z bars     signed lead isoTWAS / TWAS Z of the risk isoform for that disorder (rw54): + higher predicted expression with risk;
#              "unsigned" = evidence without a direction (e.g. colocalisation)
#   columns    disorder; Ensembl canonical; biotype (GENCODE v47); share of the disorder's lean carried by the isoform; isoforms of the
#              gene carrying >= 5% of its reads
# Output: analysis/figures/fig5/fig5_driver_landscape.pdf + output/risk_where_expressed/fig5_driver_landscape_values.csv.
# Run from the project root (~30 s).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); FIG <- file.path(ROOT, "analysis/figures/fig5"); RW <- file.path(ROOT, "output/risk_where_expressed")
source(file.path(FIG, "fig5_style.R"))
TOP <- as.integer(Sys.getenv("FIG5_DRV_TOP", "10")); MIN_GENE <- 20; MIN_PTS <- 5; MIN_FOLD <- 1.5; ZCAP <- 8; UP_PTS <- 10; UP_FOLD <- 1.5
# broad cell types, pseudobulks and DTUrtle cache follow FIG5_GROUPS (fig5_style.R; default = 9 revised groups, 2026-12-10)
RAW_PAL <- c("#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7", "#FDDBC7", "#EF8A62", "#B2182B")   # as the landscape's raw mode
# Biotype colours = the project palette of Figs 2 and 4 (tableau10 biotype_colours in fig2/fig2_v2/f2v2_03_build_figure2.R;
# 2026-11-06); was greyscale. protein_coding_CDS_not_defined -> "Other".
BT <- c(protein_coding = "Protein coding", retained_intron = "Retained intron", nonsense_mediated_decay = "NMD", lncRNA = "lncRNA",
        protein_coding_CDS_not_defined = "Other")
BT_COL <- c(`Protein coding` = "#4E79A7", `Retained intron` = "#76B7B2", NMD = "#EDC948", lncRNA = "#F28E2B", Other = "#999999")

# ---- rows ----
# FIG5_DRV_SELECT=driver (default): the top drivers of each disorder's scDRS lean (rw61 table)
# FIG5_DRV_SELECT=z: the TOP risk
#   isoforms with the largest |lead Z| (rw54: the isoTWAS / TWAS Z of largest |Z|, uncapped) among those scored by scDRS (detected in >= 10
#   cells), ONE PER LOCUS: greedy by |Z|, skipping any isoform whose gene start lies within LOCUS_MB of one already picked on that chromosome,
#   with the MHC (chr6:25-34 Mb) one locus (one per gene was not enough: SCZ's top 10 were 7 MHC isoforms); isoforms with only unsigned
#   evidence have no Z and cannot be ranked. Selection uses no
#   expression, so the expression / usage blocks are observations. Lean column = driver rank if the isoform is in the top 50 drivers.
SELECT <- Sys.getenv("FIG5_DRV_SELECT", "driver"); stopifnot(SELECT %in% c("driver", "z"))
z <- fread(file.path(RW, "rw54_risk_isoform_direction.csv"))[, .(disorder, rid = tx, z_lead)]
drv <- fread(file.path(ROOT, "output/sups/Supplementary_Table_Fig5_risk_isoform_drivers.csv"))[, rid := sub("\\..*", "", transcript_id)]
if (SELECT == "driver") {
  R <- drv[rank <= TOP]
  R <- merge(R, z, by = c("disorder", "rid"), all.x = TRUE, sort = FALSE)[, disorder := factor(disorder, DIS)]
} else {
  GTF <- "data/ref_files/gencode.v47.annotation.gtf"
  sc <- fread(file.path(RW, "scdrs_v2/input/gene_sets_weighted.tsv"))   # 2026-12-10: Walker-free lists (rw38e)[set %in% DIS]
  sc[, `:=`(disorder = set, rid = sub("\\..*", "", sub("-.*", "", feature)), gene = sub("^[^-]+-", "", feature), transcript_id = sub("-.*", "", feature))]
  sc <- merge(sc, z, by = c("disorder", "rid"))[!is.na(z_lead)]
  LOCUS_MB <- 1
  ids <- tempfile(); writeLines(unique(sc$rid), ids)
  awk <- paste0("awk -F'\\t' 'NR==FNR{ids[$1]=1; next} $3==\"transcript\"{match($9,/transcript_id \"ENST[0-9]+/); ",
                "id=substr($9,RSTART+15,RLENGTH-15); if(id in ids){bt=$9; sub(/.*transcript_type \"/,\"\",bt); sub(/\".*/,\"\",bt); ",
                "nm=$9; sub(/.*transcript_name \"/,\"\",nm); sub(/\".*/,\"\",nm); can=($9 ~ /Ensembl_canonical/)?\"yes\":\"no\"; ",
                "print id\"\\t\"nm\"\\t\"bt\"\\t\"can\"\\t\"$1\"\\t\"$4}}' ", ids, " ", GTF)
  ann <- fread(cmd = awk, header = FALSE, col.names = c("rid", "transcript_name", "transcript_biotype", "ensembl_canonical", "chr", "start"))
  sc <- merge(sc, ann, by = "rid")
  pick <- function(x) { x <- x[order(-abs(z_lead))]; keep <- integer(0)
    mhc <- function(i) x$chr[i] == "chr6" & x$start[i] > 25e6 & x$start[i] < 34e6
    for (i in seq_len(nrow(x))) {
      clash <- any(x$chr[keep] == x$chr[i] & (abs(x$start[keep] - x$start[i]) < LOCUS_MB * 1e6 | (mhc(i) & mhc(keep))))
      if (!clash) keep <- c(keep, i)
      if (length(keep) == TOP) break }
    x[keep] }
  R <- sc[, pick(.SD), by = disorder][, rank := seq_len(.N), by = disorder]
  R <- merge(R, drv[, .(disorder, rid, driver_rank = rank)], by = c("disorder", "rid"), all.x = TRUE, sort = FALSE)
  R[, disorder := factor(disorder, DIS)]
  stopifnot(!anyNA(R$transcript_name))
  print(R[order(disorder, rank), .(disorder, rank, transcript_name, z = round(z_lead, 1), locus = sprintf("%s:%.1fMb", chr, start / 1e6), driver_rank)])
}
R[, bt := fifelse(transcript_biotype %in% names(BT), BT[transcript_biotype], "Other")]
setorder(R, disorder, rank)
stopifnot(R[, .N, by = disorder][, all(N == TOP)])

# ---- usage per broad cell type ----
pb <- fig5_iso_pb(function(f) sub("^[^-]+-", "", f) %in% R$gene)   # organoid x broad cell type DESeq2 input (fig5_style.R)
pb[, `:=`(gene = sub("^[^-]+-", "", feature), id = sub("\\..*", "", sub("-.*", "", feature)), organoid = sub("_.*", "", sample),
          group = gsub("-", "_", sub("^[^_]+_", "", sample)))]
stopifnot(setequal(unique(pb$group), CT), all(R$rid %in% pb$id))
pb[, tot := sum(count), by = .(gene, sample)]
R[, row := .I]
per <- rbindlist(lapply(R$row, function(k) {
  x <- pb[gene == R$gene[k] & tot >= MIN_GENE, .(risk = sum(count[id == R$rid[k]]), tot = tot[1]), by = .(sample, organoid, group)]
  x[, row := k]
}))
use <- per[, .(share = mean(100 * risk / tot), n = .N), by = .(row, group)]
tests <- rbindlist(lapply(R$row, function(k) rbindlist(lapply(CT, function(g) {
  x <- per[row == k]; x[, here := group == g]
  if (sum(x$here) < 2 || sum(!x$here) < 2) return(NULL)
  f <- suppressWarnings(glm(cbind(risk, tot - risk) ~ here, family = quasibinomial(), data = x))
  co <- summary(f)$coefficients
  if (!"hereTRUE" %in% rownames(co)) return(NULL)
  data.table(row = k, group = g, p = co["hereTRUE", 4], est = co["hereTRUE", 1],
             in_share = 100 * sum(x$risk[x$here]) / sum(x$tot[x$here]), out_share = 100 * sum(x$risk[!x$here]) / sum(x$tot[!x$here]))
}))))
tests[, fdr := p.adjust(p, "BH")]
tests[, call := fifelse(fdr < 0.05 & (abs(in_share - out_share) >= MIN_PTS | pmax(in_share, out_share) / pmax(pmin(in_share, out_share), 0.01) >= MIN_FOLD),
                        fifelse(est > 0, "up", "down"), NA_character_)]
use <- merge(use, tests[, .(row, group, test_call = call, fdr)], by = c("row", "group"), all.x = TRUE)
use[, m := mean(share), by = row]
use[, call := fcase(share - m >= UP_PTS | (share >= UP_FOLD * m & share - m >= 1), "up",
                    m - share >= UP_PTS | (m >= UP_FOLD * share & m - share >= 1), "down", default = NA_character_)]
# ---- DTUrtle marks (2026-11-06) ----
# DTUrtle was run on the 21 pairwise broad-cell-type contrasts (output/DTU/DTUrtle_lineage_no_mt; transcript-level stage-wise q cached
# for every risk gene by rw19). A contrast counts for this isoform when transcript q < DTU_Q AND the mean organoid-pseudobulk
# usage differs by >= DTU_PTS points (DTU_PTS = 10 = the rw63 / Table S9 switch rule). A tile gets an up-triangle when that cell type is the HIGHER side of >= 1
# switch and the lower side of none, a down-triangle for the reverse; a cell type on both sides (a middle value) is left unmarked.
# FIG5_DRV_MARK=desc restores the old descriptive marks (>= 10 points or >= 1.5-fold vs the isoform's mean over cell types).
MARK <- Sys.getenv("FIG5_DRV_MARK", "dtu"); stopifnot(MARK %in% c("dtu", "desc")); DTU_Q <- 0.05
# FIG5_DRV_DTU_PTS: minimum usage change for a mark. Default 0 = every DTUrtle hit; the
# 10-point switch rule of Table S9 / Fig 5 marks none of the 50 top-|Z| rows (the 3 hits, DDX17-201, ODC1-201, RPLP2-207, move < 7 points).
DTU_PTS <- as.numeric(Sys.getenv("FIG5_DRV_DTU_PTS", "0"))
dtu <- readRDS(FIG5_RW19_DTU)[, rid := sub("\\..*", "", sub("-.*", "", feature))][rid %in% R$rid & !is.na(tx_q)]
sw <- merge(dtu[, .(rid, contrast, A, B, tx_q)], R[, .(row, rid)], by = "rid", allow.cartesian = TRUE)
stopifnot(all(c(sw$A, sw$B) %in% CT))
sw <- merge(sw, use[, .(row, A = group, sA = share)], by = c("row", "A"))
sw <- merge(sw, use[, .(row, B = group, sB = share)], by = c("row", "B"))
sw[, `:=`(dIF = sA - sB, sig = tx_q < DTU_Q & abs(sA - sB) >= DTU_PTS)]
hi <- sw[sig == TRUE, .(row, group = fifelse(dIF > 0, A, B))]; lo <- sw[sig == TRUE, .(row, group = fifelse(dIF > 0, B, A))]
use[, `:=`(dtu_hi = paste(row, group) %in% hi[, paste(row, group)], dtu_lo = paste(row, group) %in% lo[, paste(row, group)])]
use[, dtu_call := fcase(dtu_hi & !dtu_lo, "up", dtu_lo & !dtu_hi, "down", default = NA_character_)]
R[, `:=`(n_dtu = sw[sig == TRUE, .N, by = row][match(R$row, row), N], n_tested = sw[, .N, by = row][match(R$row, row), N])]
R[is.na(n_dtu), n_dtu := 0L]
cat(sprintf("DTUrtle: %d / %d rows with >= 1 switch (q < %.2f, >= %d points); switches per row: %s; tiles up %d, down %d, both sides (unmarked) %d\n",
            R[, sum(n_dtu > 0)], nrow(R), DTU_Q, DTU_PTS, paste(R$n_dtu, collapse = " "), use[, sum(dtu_call == "up", na.rm = TRUE)],
            use[, sum(dtu_call == "down", na.rm = TRUE)], use[, sum(dtu_hi & dtu_lo)]))
fwrite(merge(sw, R[, .(row, disorder, transcript_name)], by = "row")[order(row, tx_q)],
       file.path(RW, sprintf("fig5_driver_landscape%s_dturtle.csv", if (SELECT == "z") "_topZ" else "")))
use[, mark := if (MARK == "dtu") dtu_call else call]
# Expression floor (2026-11-06): row scaling turned ~1 read
# into a dark tile (17/50 top-|Z| rows peak below 1 CPM; check_driver_landscape_topZ.R). A cell type's expression tile is now n.d. (grey,
# like usage) when the isoform has < FIG5_DRV_EXMIN reads summed over that cell type's pseudobulks, and rows are scaled to their highest
# MEASURABLE tile. The "Highest isoform CPM" column still gives the unfiltered highest value.
EX_MIN <- as.numeric(Sys.getenv("FIG5_DRV_EXMIN", "10"))
ex <- rbindlist(lapply(R$row, function(k) pb[gene == R$gene[k] & id == R$rid[k], .(cpm = 1e6 * sum(count) / lib[1], reads = sum(count)), by = .(sample, group)][
  , .(cpm = mean(cpm), reads = sum(reads)), by = group][, row := k]))
# ... and (same day) the usage gate as well: the isoform floor sums reads
# over a cell type's pseudobulks, the usage floor needs >= MIN_GENE gene reads in one pseudobulk, so small cell types (oligo: 2 small
# pseudobulks) passed one and failed the other (15 tiles). An expression tile is now shown only where usage is measured too.
ex[, nd := reads < EX_MIN | !(paste(row, group) %in% use[, paste(row, group)])]
ex[, rel := if (all(nd)) NA_real_ else cpm / max(cpm[!nd]), by = row]
cat(sprintf("expression floor %g reads: %d / %d tiles n.d.; rows with no measurable expression tile: %d\n", EX_MIN, ex[nd == TRUE, .N], nrow(ex),
            ex[, all(nd), by = row][, sum(V1)]))
R[, max_cpm := ex[, .(m = max(cpm)), by = row][match(R$row, row), m]]
iso_n <- vapply(R$row, function(k) pb[gene == R$gene[k], .(r = sum(count)), by = id][, sum(100 * r / sum(r) >= 5)], 1L)
R[, n_iso := iso_n]
fwrite(R[, .(disorder, rank, transcript_name, transcript_id = rid, gene, z_lead, transcript_biotype, ensembl_canonical, max_cpm, n_iso, n_dtu, n_tested,
             mean_usage = use[, .(m = mean(share)), by = row][match(R$row, row), m])],
       file.path(RW, sprintf("fig5_driver_landscape%s_rows.csv", if (SELECT == "z") "_topZ" else "")))
fwrite(merge(use, R[, .(row, disorder, rank, transcript_name, z_lead)], by = "row"), file.path(RW, sprintf("fig5_driver_landscape%s_values.csv", if (SELECT == "z") "_topZ" else "")))
cat(sprintf("%d tiles; descriptive %d up, %d down; organoid test %d up, %d down (FDR < 0.05)\n", nrow(use), sum(use$call == "up", na.rm = TRUE),
            sum(use$call == "down", na.rm = TRUE), sum(use$test_call == "up", na.rm = TRUE), sum(use$test_call == "down", na.rm = TRUE)))

# ---- layout (mm) ----
# 2026-11-06: the Disorder colour column is dropped - the project biotype colours reuse the same hues (SCZ / protein coding blue,
# BD / retained intron teal, ADHD / lncRNA orange) and the coloured disorder labels on the left already name each block.
cairo_pdf(tempfile(fileext = ".pdf"))
mm_w <- function(s, pt, face = 1) sapply(s, function(z) grid::convertWidth(grid::grobWidth(grid::textGrob(z,
                                  gp = grid::gpar(fontsize = pt, fontfamily = FONT, fontface = face))), "mm", valueOnly = TRUE))
LAB_PT <- 5; HDR_PT <- 5.2; LEG_PT <- 4.8; RH <- 2.3; CW <- 3.6; ACW <- 3.4; GAP <- 1.6
LABEL_W <- max(mm_w(R$transcript_name, LAB_PT)) + 0.8; invisible(dev.off())
GROUP_W <- 5
X_LAB <- GROUP_W + LABEL_W; X_EB <- X_LAB + 0.8; xe <- setNames(X_EB + (seq_along(CT) - 0.5) * CW, CT)
X_HM <- X_EB + length(CT) * CW + 2; xc <- setNames(X_HM + (seq_along(CT) - 0.5) * CW, CT)
ZCAP <- max(ZCAP, ceiling(max(abs(R$z_lead), na.rm = TRUE) / 4) * 4); ZT <- ZCAP * c(-1, -0.5, 0, 0.5, 1)   # axis fits the largest |Z|
ZH <- 12; X_Z0 <- X_HM + length(CT) * CW + 2 + ZH; ZK <- ZH / ZCAP
# 2026-11-06: the "Driver rank (top 50)" and "Isoforms >= 5% of gene" columns are gone (both still written to the rows CSV); the driver
# version keeps its "Share of the disorder's lean" column.
ANN <- c(can = "Ensembl canonical", bt = "Biotype", cpm = "Highest isoform CPM")
AW <- c(can = ACW, bt = ACW, cpm = 6)
if (SELECT == "driver") { ANN <- c(ANN, lean = "Share of the disorder's lean"); AW <- c(AW, lean = 7) }
xa <- setNames(X_Z0 + ZH + 2 + cumsum(AW) - AW / 2, names(AW)); X_END <- max(xa) + AW[[length(AW)]] / 2
R[, gi := as.integer(disorder)]
R[, y_off := (seq_len(.N) - 1) * RH + (gi - 1) * GAP]
TAB_H <- max(R$y_off) + RH
HDR_H <- 28
LEG_H <- 17
H <- HDR_H + TAB_H + LEG_H; Y_TOP <- H - HDR_H
R[, y := Y_TOP - y_off - RH / 2]
use[, `:=`(x = xc[group], y = R$y[row])]
ex[, `:=`(x = xe[group], y = R$y[row])]
epal <- scales::gradient_n_pal(c("#FFFFFF", "#DADAEB", "#9E9AC8", "#6A51A3", "#3F007D"), seq(0, 1, length.out = 5))
nd <- CJ(row = R$row, group = CT)[!use, on = c("row", "group")][, `:=`(x = xc[group], y = R$y[row])]
pal <- scales::gradient_n_pal(RAW_PAL, seq(0, 100, length.out = length(RAW_PAL)))
use[, `:=`(fill = pal(pmin(share, 100)), tri_col = fifelse(share < 22 | share > 78, "white", INK))]
pt <- TXT

# ---- draw ----
TITLE_H <- if (Sys.getenv("FIG5_DRV_TITLE", "") == "0") 0 else 7   # mm added on top for the panel title (below)
p <- ggplot() +
  geom_rect(data = R[row %% 2 == 0], aes(xmin = X_LAB - LABEL_W, xmax = X_END, ymin = y - RH / 2, ymax = y + RH / 2), fill = "#F3F3F3") +
  geom_tile(data = ex[nd == FALSE], aes(x, y), fill = epal(ex[nd == FALSE, rel]), width = CW - 0.3, height = RH - 0.3) +
  geom_tile(data = ex[nd == TRUE], aes(x, y), fill = "#E6E6E6", width = CW - 0.3, height = RH - 0.3) +
  geom_tile(data = use, aes(x, y), fill = use$fill, width = CW - 0.3, height = RH - 0.3) +
  geom_tile(data = nd, aes(x, y), fill = "#E6E6E6", width = CW - 0.3, height = RH - 0.3) +
  geom_point(data = use[!is.na(mark)], aes(x, y, shape = mark), colour = use[!is.na(mark), tri_col], fill = use[!is.na(mark), tri_col],
             size = 0.8 * S, show.legend = FALSE) +
  scale_shape_manual(values = c(up = 24, down = 25)) +
  annotate("tile", x = c(xe, xc), y = Y_TOP + 1, width = CW - 0.3, height = 1, fill = CT_COLS[c(CT, CT)]) +
  annotate("text", x = c(xe, xc), y = Y_TOP + 2, label = CT_LAB[c(CT, CT)], angle = 90, hjust = 0, size = pt(HDR_PT), family = FONT) +
  annotate("text", x = c(mean(xe), mean(xc)), y = H - 1.2, label = c("Isoform expression", "Isoform usage"), size = pt(HDR_PT + 0.4), family = FONT,
           fontface = "bold") +
  annotate("text", x = X_LAB, y = R$y, label = R$transcript_name, hjust = 1, size = pt(LAB_PT), family = FONT)
# disorder group brackets on the left
gb <- R[, .(y0 = min(y) - RH / 2 + 0.3, y1 = max(y) + RH / 2 - 0.3), by = disorder]
p <- p + annotate("segment", x = GROUP_W - 0.9, xend = GROUP_W - 0.9, y = gb$y0, yend = gb$y1, linewidth = 0.3 * S, colour = INK) +
  annotate("text", x = GROUP_W - 2.1, y = (gb$y0 + gb$y1) / 2, label = sprintf(if (SELECT == "driver") "%s (top %d)" else "%s (top %d |Z|)", gb$disorder, TOP), angle = 90,
           size = pt(HDR_PT), family = FONT, fontface = "bold", colour = DISORDER_COLS[as.character(gb$disorder)])
# FIG5_DRV_RISKSTYLE (2026-12-18; Z is not a comparable effect size between studies): "direction" (default) = a triangle + "lower /
# higher expression" from the SIGN of the lead Z
# (as Fig 5F); "z" = the earlier Z bars
if (Sys.getenv("FIG5_DRV_RISKSTYLE", "direction") == "direction") {
  dn <- R[!is.na(z_lead), z_lead < 0]; yd <- R[!is.na(z_lead), y]; tx0 <- X_Z0 - ZH + 2.2
  tri <- rbindlist(lapply(seq_along(yd), function(j) { sg <- if (dn[j]) -1 else 1
    data.table(g = j, x = tx0 + c(-0.8, 0.8, 0), y = yd[j] + sg * c(-0.55, -0.55, 0.55)) }))
  p <- p + annotate("polygon", x = tri$x, y = tri$y, group = tri$g, fill = rep(fifelse(dn, "#2166AC", "#B2182B"), each = 3)) +
    annotate("text", x = tx0 + 1.6, y = yd, label = fifelse(dn, "lower expression", "higher expression"), hjust = 0, size = pt(LEG_PT),
             family = FONT, colour = fifelse(dn, "#2166AC", "#B2182B")) +
    annotate("text", x = tx0 + 1.6, y = R[is.na(z_lead), y], label = "no direction", hjust = 0, size = pt(LEG_PT), family = FONT, colour = MUTED) +
    annotate("text", x = X_Z0, y = Y_TOP + 3.2, label = "Predicted change\nwith risk", size = pt(HDR_PT), family = FONT, lineheight = 0.95)
} else {
# Z bars
  zb <- R[!is.na(z_lead)][, zc := pmax(pmin(z_lead, ZCAP), -ZCAP)]
  p <- p + annotate("segment", x = X_Z0, xend = X_Z0, y = min(R$y) - RH / 2, yend = Y_TOP, linewidth = 0.25 * S, colour = INK) +
    annotate("segment", x = X_Z0 + c(-1, 1) * ZCAP / 2 * ZK, xend = X_Z0 + c(-1, 1) * ZCAP / 2 * ZK, y = min(R$y) - RH / 2, yend = Y_TOP,
             linewidth = 0.2 * S, colour = "grey60", linetype = "22") +
    geom_rect(data = zb, aes(xmin = X_Z0 + pmin(zc, 0) * ZK, xmax = X_Z0 + pmax(zc, 0) * ZK, ymin = y - RH * 0.32, ymax = y + RH * 0.32),
              fill = fifelse(zb$zc > 0, "#B2182B", "#2166AC"), colour = NA) +
    annotate("text", x = X_Z0 + 0.6, y = R[is.na(z_lead), y], label = "unsigned", hjust = 0, size = pt(LEG_PT - 0.4), family = FONT, colour = MUTED) +
    annotate("segment", x = X_Z0 + ZT * ZK, xend = X_Z0 + ZT * ZK, y = Y_TOP + 0.2, yend = Y_TOP + 0.8,
             linewidth = 0.2 * S) +
    annotate("segment", x = X_Z0 - ZH, xend = X_Z0 + ZH, y = Y_TOP + 0.2, yend = Y_TOP + 0.2, linewidth = 0.2 * S) +
    annotate("text", x = X_Z0 + ZT * ZK, y = Y_TOP + 1.9, label = sub("-", "−", as.character(ZT)), size = pt(LEG_PT), family = FONT) +
    annotate("text", x = X_Z0, y = Y_TOP + 4.2, label = "Risk effect (isoTWAS Z)", size = pt(HDR_PT), family = FONT) +
    annotate("text", x = X_Z0 + c(-1, 1) * ZH * 0.55, y = Y_TOP + 6.3, label = c("lower", "higher"), size = pt(LEG_PT), family = FONT,
             colour = c("#2166AC", "#B2182B"))
}
# annotation columns
p <- p + annotate("text", x = xa, y = Y_TOP + 2, label = ANN, angle = 90, hjust = 0, size = pt(HDR_PT), family = FONT) +
  annotate("point", x = xa[["can"]], y = R[ensembl_canonical == "yes", y], size = 0.5 * S, colour = INK) +
  annotate("tile", x = xa[["bt"]], y = R$y, width = ACW - 0.9, height = RH - 0.5, fill = BT_COL[R$bt], colour = OUTLINE, linewidth = 0.12 * S) +
  annotate("text", x = xa[["cpm"]], y = R$y, label = fifelse(R$max_cpm >= 10, sprintf("%.0f", R$max_cpm), sprintf("%.1f", R$max_cpm)),
           size = pt(LAB_PT - 0.2), family = FONT)
if (SELECT == "driver") p <- p + annotate("text", x = xa[["lean"]], y = R$y, label = sprintf("%.1f%%", R$share_of_lean_pct),
                                          size = pt(LAB_PT - 0.2), family = FONT)
# legends
LY <- LEG_H - 3; lx0 <- X_HM; lw <- length(CT) * CW
ev <- seq(0, 1, length.out = 41)
p <- p + annotate("text", x = X_EB, y = LY + 1.6, label = "Isoform expression (CPM)", hjust = 0, size = pt(LEG_PT), family = FONT,
                  fontface = "bold") +
  annotate("tile", x = X_EB + ev * (lw - 5), y = LY - 0.4, width = (lw - 5) / 40 * 1.02, height = 1.4, fill = epal(ev)) +
  annotate("text", x = X_EB + c(0, 1) * (lw - 5), y = LY - 2.2, label = c("0", "row's highest"), hjust = c(0.5, 1), size = pt(LEG_PT), family = FONT) +
  annotate("tile", x = X_EB + 1, y = LY - 4.4, width = 1.6, height = 1.2, fill = "#E6E6E6") +
  annotate("text", x = X_EB + 2.4, y = LY - 3.75, label = sprintf("n.d. (isoform < %g reads,\nor usage n.d.)", EX_MIN), hjust = 0, vjust = 1,
           lineheight = 0.9, size = pt(LEG_PT), family = FONT)
lv <- seq(0, 100, length.out = 41)
p <- p + annotate("text", x = lx0, y = LY + 1.6, label = "Isoform usage (% of gene reads)", hjust = 0, size = pt(LEG_PT), family = FONT, fontface = "bold") +
  annotate("tile", x = lx0 + lv / 100 * lw, y = LY - 0.4, width = lw / 40 * 1.02, height = 1.4, fill = pal(lv)) +
  annotate("text", x = lx0 + c(0, 50, 100) / 100 * lw, y = LY - 2.2, label = c("0%", "50%", "100%"), size = pt(LEG_PT), family = FONT) +
  annotate("tile", x = lx0 + 1, y = LY - 4.4, width = 1.6, height = 1.2, fill = "#E6E6E6") +
  annotate("text", x = lx0 + 2.4, y = LY - 4.4, label = sprintf("n.d. (gene < %d reads per pseudobulk)", MIN_GENE), hjust = 0, size = pt(LEG_PT), family = FONT) +
  annotate("point", x = lx0 + 1, y = c(LY - 6.6, LY - 8.6), shape = c(24, 25), fill = INK, colour = INK, size = 0.8 * S) +
  annotate("text", x = lx0 + 2.4, y = c(LY - 6.6, LY - 8.6), hjust = 0, size = pt(LEG_PT), family = FONT,
           label = if (MARK == "dtu") c("Higher usage (DTU)", "Lower usage (DTU)") else c("Above its mean", "Below its mean")) +
  annotate("text", x = lx0 + 2.4, y = LY - 9.6, hjust = 0, size = pt(LEG_PT - 0.4), family = FONT, colour = MUTED,
           label = if (MARK == "dtu") sprintf("than in ≥ 1 other cell type; DTUrtle\ntranscript q < %.2f%s (%d pairwise tests)", DTU_Q, if (DTU_PTS > 0) sprintf(" and ≥ %g points", DTU_PTS) else "", choose(length(CT), 2)) else
             sprintf("vs the isoform's mean over cell types:\n≥ %d points or ≥ %.1f-fold (descriptive)", UP_PTS, UP_FOLD), lineheight = 0.9, vjust = 1)
bx <- X_Z0 - ZH + 6
p <- p + annotate("text", x = bx, y = LY + 1.6, label = "Biotype", hjust = 0, size = pt(LEG_PT), family = FONT, fontface = "bold") +
  annotate("tile", x = bx + 0.8, y = LY - 0.4 - (seq_along(BT_COL) - 1) * 2, width = 1.6, height = 1.2, fill = BT_COL, colour = OUTLINE,
           linewidth = 0.12 * S) +
  annotate("text", x = bx + 2.2, y = LY - 0.4 - (seq_along(BT_COL) - 1) * 2, label = names(BT_COL), hjust = 0, size = pt(LEG_PT), family = FONT) +
  annotate("text", x = xa[["can"]] - ACW / 2, y = LY + 1.6, hjust = 0, vjust = 1, size = pt(LEG_PT), family = FONT, lineheight = 0.95,
           label = if (SELECT == "driver") "Rows: the isoforms contributing most to each\ndisorder's scDRS lean (Table S8).\nPredicted change: sign of the lead isoTWAS / TWAS Z;\nno direction = evidence without a sign (e.g. coloc.)." else
             "Rows: the risk isoforms with the largest |Z| for each\ndisorder (one per locus; detected in >= 10 cells).\nZ: lead isoTWAS / TWAS Z for that disorder.") +
  scale_x_continuous(limits = c(0, 180), expand = c(0, 0)) + scale_y_continuous(limits = c(0, H + TITLE_H), expand = c(0, 0)) +
  coord_fixed(clip = "off") + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
# FIG5_DRV_TITLE (2026-12-18): one bold line above the
# page (x from 6 mm, leaving room for the panel letter); "0" = no title (the page is then as before)
TITLE <- Sys.getenv("FIG5_DRV_TITLE", if (SELECT == "driver")
  "Isoforms that carry each disorder's cell-type profile (top 10 contributors to its scDRS score)" else
  "Isoforms with the strongest genetic evidence (top 10 by |Z|)")
if (TITLE != "0") p <- p + annotate("text", x = 6, y = H + TITLE_H / 2, label = TITLE, hjust = 0, size = pt(HDR_PT + 1.6), family = FONT, fontface = "bold")
stopifnot(X_END <= 180)
out <- file.path(FIG, if (SELECT == "driver") "fig5_driver_landscape.pdf" else "fig5_driver_landscape_topZ.pdf")
save_pdf_scaled(p, out, W = 180, H = H + TITLE_H, S = S)
cat(sprintf("Wrote %s (180 x %.0f mm; table ends at x = %.0f mm)\n", out, H, X_END))
