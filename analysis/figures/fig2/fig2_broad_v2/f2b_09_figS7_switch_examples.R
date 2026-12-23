#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Fig S7 with the REVISED broad groups (reviewer response; code/broad_celltype_groups.R): isoform switches without a
# gene-level change, beyond ERGIC3. Same layout and drawing code as ../fig2_v2/f2v2_15_supp_switch_examples.R; one row per example,
# each in the broad-group comparison where it switches:
#   A-E astroglia vs neurons (DUT, PITPNC1, FUBP3, GTF3A, CCSER2): the old rows, re-checked in the new comparisons by
#       f2b_08_switch_search.R (all still pass the organoid-separation rule with a flat gene)
#   F-G oRG vs interneurons (PAAF1, ZNF626): replace the old neural progenitors vs interneurons rows (FRMD4B, ENOSF1), which no longer
#       qualify in oRG or IP vs IN (gene |log2FC| >= 0.5, DTU weak or untested). PAAF1 and ZNF626 pass BOTH rules of f2b_08: the
#       organoid-separation rule used for A-E, and the DTUrtle rule used for the old F-G (incl. the paired 6-month organoid).
#   left    the two isoforms (GENCODE v47; thick = CDS, thin = UTR, introns compressed; black outline = sequence (>= 10 nt) found in
#           only one of the two isoforms)
#   middle  gene expression (CPM) per organoid pseudobulk, DESeq2 gene-level test
#   right   each isoform's share of the gene's isoform reads, DTUrtle transcript q
# Pseudobulks = the DESeq2 input (organoid x group, >= 50 cells; output/DE_broad_v2_no_mt/pseudobulk_cache.rds); DTUrtle transcript q
# from the per-comparison caches written by f2b_08 (output/DTU/DTUrtle_broad_v2_no_mt/<ct>/tx_fdr_prop_<ct>.csv.gz).
# Output (PDF only): FigS7_isoform_switch_examples_broad_v2.pdf + FigS7_broad_v2_numbers.csv + f2b_switch_examples_{pb,stats,structure}.csv
# Run from the project root after f2b_08 (~1 min):  Rscript analysis/figures/fig2/fig2_broad_v2/f2b_09_figS7_switch_examples.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scales) })
ROOT <- getwd(); OUT_DIR_F2B <- file.path(ROOT, "analysis/figures/fig2/fig2_broad_v2")
DE_DIR_F2B <- file.path(ROOT, "output/DE_broad_v2_no_mt"); DTU_DIR_F2B <- file.path(ROOT, "output/DTU/DTUrtle_broad_v2_no_mt")
GENCODE <- "data/ref_files/gencode.v47.annotation.gtf"
source(file.path(ROOT, "code/broad_celltype_groups.R"))
gene_of <- function(feature) sub("^[^-]+-", "", feature)
PB_MIN_ISO <- 20    # pseudobulks need >= 20 isoform reads of the gene for the usage panel

# iso1 = MANE (grey), iso2 = switching partner (red); contrast = DESeq2/DTUrtle folder; show = x-axis order (as the old figure)
ex <- fread(text = "gene,contrast,show_A,show_B,iso1,iso2
DUT,IN_vs_Astroglia,Astroglia,IN,ENST00000331200.8,ENST00000455976.6
PITPNC1,DL_PN_vs_Astroglia,Astroglia,DL_PN,ENST00000581322.6,ENST00000580974.6
FUBP3,UL_PN_vs_Astroglia,Astroglia,UL_PN,ENST00000319725.10,ENST00000650723.1
GTF3A,DL_PN_vs_Astroglia,Astroglia,DL_PN,ENST00000381140.10,ENST00000419181.5
CCSER2,DL_PN_vs_Astroglia,Astroglia,DL_PN,ENST00000372088.8,ENST00000543283.2
PAAF1,oRG_vs_IN,oRG,IN,ENST00000310571.8,ENST00000536003.5
ZNF626,oRG_vs_IN,oRG,IN,ENST00000601440.6,ENST00000291750.6")
row_title <- c(
  DUT     = "DUT: mitochondrial vs nuclear dUTPase",
  PITPNC1 = "PITPNC1: a 119-nt exon changes the protein",
  FUBP3   = "FUBP3: coding vs NMD isoform",
  GTF3A   = "GTF3A: coding vs NMD isoform",
  CCSER2  = "CCSER2: long vs short protein isoform",
  PAAF1   = "PAAF1: an extra 5′ exon gives an alternative protein start",
  ZNF626  = "ZNF626: alternative last exon, short vs full-length protein"
)
iso_note <- list(DUT = c("mitochondrial", "nuclear"))   # extra words after the protein length

# ============================ inputs ============================
PB <- readRDS(file.path(DE_DIR_F2B, "pseudobulk_cache.rds"))
iso_gene <- gene_of(rownames(PB$iso))
pb_rows <- list(); stat_rows <- list()
for (i in seq_len(nrow(ex))) {
  e <- ex[i]; ct <- e$contrast; tx <- paste0(c(e$iso1, e$iso2), "-", e$gene)
  sm <- fread(file.path(DE_DIR_F2B, ct, "iso_sample_metadata.csv"))
  stopifnot(identical(sm$sample_id, fread(file.path(DE_DIR_F2B, ct, "RNA_sample_metadata.csv"))$sample_id),
            setequal(unique(sm$lineage), c(e$show_A, e$show_B)), all(tx %in% rownames(PB$iso)))
  cols <- sm$sample_id
  g <- fread(file.path(DE_DIR_F2B, ct, "RNA_full_results.csv"))[feature == e$gene]; stopifnot(nrow(g) == 1)
  dq <- fread(file.path(DTU_DIR_F2B, ct, paste0("tx_fdr_prop_", ct, ".csv.gz"))); hit <- match(tx, dq$tx); q <- dq[hit]   # index outside [ ]: dq has a tx column
  stopifnot(identical(q$tx, tx))
  stat_rows[[i]] <- data.table(gene = e$gene, contrast = ct, A = e$show_A, B = e$show_B, gene_l2fc = g$log2FoldChange, gene_padj = g$padj,
                               gene_base = g$baseMean, dtu_gene_q = q$gene_q[1], iso1_q = q$tx_q[1], iso2_q = q$tx_q[2])
  gi <- which(iso_gene == e$gene)
  pb_rows[[i]] <- data.table(gene = e$gene, sample = cols, group = sub(".*\\|", "", cols), rna_lib = colSums(PB$rna[, cols]),
                             gene_counts = PB$rna[e$gene, cols], iso_total = colSums(PB$iso[gi, cols, drop = FALSE]),
                             iso1 = PB$iso[tx[1], cols], iso2 = PB$iso[tx[2], cols])
}
pb <- rbindlist(pb_rows); stats <- rbindlist(stat_rows)
fwrite(pb, file.path(OUT_DIR_F2B, "f2b_switch_examples_pb.csv")); fwrite(stats, file.path(OUT_DIR_F2B, "f2b_switch_examples_stats.csv"))

ids <- sub("\\..*", "", c(ex$iso1, ex$iso2))
str <- fread(cmd = sprintf("grep -F %s %s | awk -F'\\t' '$3==\"exon\" || $3==\"CDS\"'",
                           paste(sprintf("-e '%s.'", ids), collapse = " "), GENCODE),
             header = FALSE, sep = "\t", select = c(1, 3, 4, 5, 7, 9), col.names = c("chr", "type", "start", "end", "strand", "attr"))
str[, `:=`(tx = sub('.*transcript_id "([^".]+).*', "\\1", attr), tx_name = sub('.*transcript_name "([^"]+)".*', "\\1", attr),
           tx_type = sub('.*transcript_type "([^"]+)".*', "\\1", attr), mane = grepl('tag "MANE_Select"', attr))][, attr := NULL]
str <- str[tx %in% ids]
stopifnot(setequal(unique(str$tx), ids), all(str[tx %in% sub("\\..*", "", ex$iso1), mane]))   # iso1 is MANE in every row
fwrite(str, file.path(OUT_DIR_F2B, "f2b_switch_examples_structure.csv"))
ex[, `:=`(iso1 = sub("\\..*", "", iso1), iso2 = sub("\\..*", "", iso2))]

# ============================ style (as Fig 2 / old S7) ============================
BASE_FAMILY <- "Arial"; BASE_SIZE <- 7; TXT <- 6 / .pt; OUTLINE <- "#4a4a4a"; LW <- 0.25
iso_cols <- c(iso1 = "#4D4D4D", iso2 = "#D62728")
group_labels <- c(aRG = "aRG", oRG = "oRG", IP = "IP", Preplate = "Preplate/\nsubplate", DL_PN = "Deep-layer\nPNs", UL_PN = "Upper-layer\nPNs",
                  IN = "Inter-\nneurons", Astroglia = "Astro-\nglia", OPC = "OPC")
theme_s <- theme_classic(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        axis.text = element_text(size = BASE_SIZE - 1, colour = "black"), axis.title = element_text(size = BASE_SIZE - 0.5, colour = "black"),
        plot.title = element_text(size = BASE_SIZE - 1, colour = "grey30", face = "plain"), legend.position = "none", plot.margin = margin(3, 4, 3, 3))
p_stars <- function(p) fcase(p < 0.001, "***", p < 0.01, "**", p < 0.05, "*", default = "NS")
mean_ci <- function(v) { n <- length(v); h <- if (n > 1) qt(0.975, n - 1) * sd(v) / sqrt(n) else NA_real_
  list(mean = mean(v), lo = max(mean(v) - h, 0), hi = mean(v) + h, n = n) }
bracket <- function(b, tick) list(
  geom_segment(data = b, aes(x = x0, xend = x1, y = y, yend = y, colour = I(col)), inherit.aes = FALSE, linewidth = 0.3),
  geom_segment(data = b, aes(x = x0, xend = x0, y = y, yend = y - tick, colour = I(col)), inherit.aes = FALSE, linewidth = 0.3),
  geom_segment(data = b, aes(x = x1, xend = x1, y = y, yend = y - tick, colour = I(col)), inherit.aes = FALSE, linewidth = 0.3),
  geom_text(data = b, aes(x = (x0 + x1) / 2, y = y, label = label, colour = I(col)), inherit.aes = FALSE,
            vjust = -0.15, size = TXT, family = BASE_FAMILY, fontface = "bold"))

# ---- transcript structure (verbatim from f2v2_15) ----
structure_panel <- function(g, tag) {
  e <- ex[gene == g]; s <- str[tx %in% c(e$iso1, e$iso2)]; s[, iso := fifelse(tx == e$iso1, "iso1", "iso2")]
  if (s$strand[1] == "-") s[, c("start", "end") := .(-end, -start)]   # draw 5' to 3', left to right
  exn <- s[type == "exon"]
  blocks <- unique(exn[, .(start, end)])[order(start)]
  merged <- blocks[, .(start = start[1], end = max(end)), by = .(grp = cumsum(c(1, head(cummax(end), -1) < tail(start, -1))))]
  GAP <- max(30, 0.04 * sum(merged$end - merged$start + 1))
  merged[, new_start := cumsum(c(0, head(end - start + 1, -1))) + (seq_len(.N) - 1) * GAP]
  to_x <- function(pos) { i <- findInterval(pos, merged$start); merged$new_start[i] + (pos - merged$start[i]) }
  s[, `:=`(x0 = to_x(start), x1 = to_x(end) + 1, y = fifelse(iso == "iso1", 2, 1))]
  exn <- s[type == "exon"]; cds <- s[type == "CDS"]
  only_in <- function(a, b) {
    out <- list()
    for (k in seq_len(nrow(a))) {
      segs <- data.table(s = a$start[k], e = a$end[k])
      for (j in seq_len(nrow(b))) {
        segs <- rbindlist(lapply(seq_len(nrow(segs)), function(m) {
          s0 <- segs$s[m]; e0 <- segs$e[m]
          if (b$end[j] < s0 || b$start[j] > e0) return(segs[m])
          rbind(if (b$start[j] > s0) data.table(s = s0, e = b$start[j] - 1), if (b$end[j] < e0) data.table(s = b$end[j] + 1, e = e0))
        }))
        if (!nrow(segs)) break
      }
      out[[k]] <- segs
    }
    r <- rbindlist(out); if (nrow(r)) r[e - s + 1 >= 10] else data.table(s = integer(), e = integer())
  }
  uniq <- rbind(only_in(exn[iso == "iso1"], exn[iso == "iso2"])[, `:=`(iso = "iso1", y = 2)],
                only_in(exn[iso == "iso2"], exn[iso == "iso1"])[, `:=`(iso = "iso2", y = 1)])
  if (nrow(uniq)) uniq[, `:=`(x0 = to_x(s), x1 = to_x(e) + 1)]
  introns <- exn[order(iso, start), .(xs = head(x1, -1), xe = tail(x0, -1)), by = .(iso, y)]
  lab <- unique(s[, .(iso, y, tx_name, tx_type)])
  aa <- cds[, .(aa = sum(end - start + 1) / 3), by = iso]   # GENCODE CDS excludes the stop codon
  lab <- merge(lab, aa, by = "iso", all.x = TRUE)
  lab[, note := fcase(tx_type == "nonsense_mediated_decay", "NMD", tx_type == "retained_intron", "retained intron",
                      is.na(aa), gsub("_", " ", tx_type), default = sprintf("%s aa", comma(round(aa))))]
  if (g %in% names(iso_note)) lab[, note := paste0(note, ", ", iso_note[[g]][match(iso, c("iso1", "iso2"))])]
  lab[iso == "iso1", note := paste0(note, "; MANE")]
  lab[, text := sprintf('bolditalic("%s")~bold("(%s)")', tx_name, note)]   # isoform name in italics (plotmath; 2026-12-16)
  xmax <- max(s$x1)
  ggplot() +
    geom_segment(data = introns, aes(x = xs, xend = xe, y = y, yend = y, colour = iso), linewidth = 0.35) +
    geom_rect(data = exn, aes(xmin = x0, xmax = x1, ymin = y - 0.13, ymax = y + 0.13, fill = iso), colour = NA) +
    geom_rect(data = cds, aes(xmin = x0, xmax = x1, ymin = y - 0.27, ymax = y + 0.27, fill = iso), colour = NA) +
    geom_rect(data = uniq, aes(xmin = x0, xmax = x1, ymin = y - 0.34, ymax = y + 0.34), fill = NA, colour = "black", linewidth = 0.45) +
    geom_text(data = lab, aes(x = -0.03 * xmax, y = y, label = text, colour = iso), hjust = 1, size = TXT, parse = TRUE, family = BASE_FAMILY, fontface = "bold") +
    scale_fill_manual(values = iso_cols) + scale_colour_manual(values = iso_cols) +
    coord_cartesian(xlim = c(-0.62 * xmax, xmax * 1.01), ylim = c(0.6, 2.4), clip = "off") +
    labs(title = str2expression(sprintf('bolditalic("%s:")~bold("%s")', g, substring(row_title[[g]], nchar(g) + 3))), tag = tag) + theme_void(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
    theme(legend.position = "none", plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold"),
          plot.tag = element_text(size = 10, face = "bold"), plot.margin = margin(3, 6, 3, 3))
}

# ---- gene expression ----
gene_panel <- function(g) {
  st <- stats[gene == g]
  d <- pb[gene == g, .(sample, group = factor(group, c(st$A, st$B)), cpm = 1e6 * gene_counts / rna_lib)]
  ds <- d[, mean_ci(cpm), by = group]
  br <- data.table(x0 = 1, x1 = 2, y = max(ds$hi, d$cpm) * 1.1, label = p_stars(st$gene_padj), col = "black")
  ggplot(d, aes(group, cpm)) +
    geom_col(data = ds, aes(group, mean, fill = group), inherit.aes = FALSE, width = 0.6, alpha = 0.35, colour = OUTLINE, linewidth = LW) +
    geom_errorbar(data = ds, aes(group, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.22, linewidth = 0.3) +
    geom_point(aes(colour = group), position = position_jitter(width = 0.1, seed = 1), size = 0.7, stroke = 0) +
    bracket(br, tick = br$y * 0.03) +
    scale_fill_manual(values = BROAD_COLS) + scale_colour_manual(values = BROAD_COLS) + scale_x_discrete(labels = group_labels) +
    scale_y_continuous(limits = c(0, br$y * 1.25), expand = c(0, 0)) + labs(x = NULL, y = "Gene (CPM)", title = "Gene level") + theme_s
}

# ---- isoform usage ----
usage_panel <- function(g) {
  st <- stats[gene == g]; e <- ex[gene == g]
  nm <- unique(str[tx %in% c(e$iso1, e$iso2), .(tx, tx_name)])
  iso_lab <- c(iso1 = nm[tx == e$iso1, tx_name], iso2 = nm[tx == e$iso2, tx_name])
  d <- pb[gene == g & iso_total >= PB_MIN_ISO, .(sample, group = factor(group, c(st$A, st$B)), iso1 = 100 * iso1 / iso_total, iso2 = 100 * iso2 / iso_total)]
  d <- melt(d, id.vars = c("sample", "group"), variable.name = "iso", value.name = "pct")
  ds <- d[, mean_ci(pct), by = .(group, iso)]
  top <- max(ds$hi, d$pct, na.rm = TRUE)
  br <- data.table(iso = c("iso1", "iso2"), off = c(-0.175, 0.175), q = c(st$iso1_q, st$iso2_q))
  br[, `:=`(x0 = 1 + off, x1 = 2 + off, col = iso_cols[iso], label = p_stars(q))][, y := top + c(5, 25)]
  ggplot(d, aes(group, pct)) +
    geom_col(data = ds, aes(group, mean, fill = iso), inherit.aes = FALSE, position = position_dodge(width = 0.7), width = 0.65, alpha = 0.35,
             colour = OUTLINE, linewidth = LW) +
    geom_errorbar(data = ds, aes(group, ymin = lo, ymax = hi, group = iso), inherit.aes = FALSE, position = position_dodge(width = 0.7),
                  width = 0.2, linewidth = 0.3) +
    geom_point(aes(colour = iso, fill = iso), position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.7, seed = 1), size = 0.7, stroke = 0) +
    bracket(br, tick = 3) +
    scale_fill_manual(values = iso_cols, labels = iso_lab) + scale_colour_manual(values = iso_cols, labels = iso_lab) +
    scale_x_discrete(labels = group_labels) +
    scale_y_continuous(limits = c(0, max(br$y) + 22), expand = c(0, 0), breaks = seq(0, 100, 50), labels = function(x) paste0(x, "%")) +
    labs(x = NULL, y = "% of isoform reads", title = "Isoform usage") + theme_s
}

rows <- lapply(seq_len(nrow(ex)), function(i) {
  g <- ex$gene[i]; structure_panel(g, LETTERS[i]) + gene_panel(g) + usage_panel(g) + plot_layout(widths = c(2.4, 0.6, 0.85))
})
out_pdf <- file.path(OUT_DIR_F2B, "FigS7_isoform_switch_examples_broad_v2.pdf")
ggsave(out_pdf, wrap_plots(rows, ncol = 1), width = 180, height = 222, units = "mm", device = cairo_pdf)

num <- merge(stats, pb[iso_total >= PB_MIN_ISO, .(iso1_pct = mean(100 * iso1 / iso_total), iso2_pct = mean(100 * iso2 / iso_total), organoids = .N),
                       by = .(gene, group)], by = "gene")
fwrite(num, file.path(OUT_DIR_F2B, "FigS7_broad_v2_numbers.csv"))
options(width = 200)
print(num[, .(gene, group, organoids, iso1_pct = round(iso1_pct), iso2_pct = round(iso2_pct), gene_l2fc = round(gene_l2fc, 2),
              gene_padj = signif(gene_padj, 2), dtu_gene_q = signif(dtu_gene_q, 2), iso1_q = signif(iso1_q, 2), iso2_q = signif(iso2_q, 2))])
message("written: ", out_pdf)
