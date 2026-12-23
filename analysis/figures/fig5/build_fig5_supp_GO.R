#!/usr/bin/env Rscript
# =============================================================================
# Fig 5 supplement (v17, 2026-10-29; was Fig 5C in v15-v16): GO of
# the parent genes of each disorder's risk isoforms, as bars. Draws rw51 (clusterProfiler enrichGO, BP / MF / CC, background = every gene
# in the atlas, BH; Fig 3 / 4 settings).
# Bars: per disorder, its top PER_DIS terms with FDR < 0.05, skipping a near-duplicate of an already chosen term of that disorder (risk
# genes overlapping by Jaccard >= JAC); length = -log10 FDR, number = risk genes in the term. A disorder without any term says so.
# Output: analysis/figures/fig5/fig5_supp_GO_parent_genes.pdf (PANEL_W_MM x PANEL_H_MM),
#         output/risk_where_expressed/fig5_C_GO_terms_shown.csv.
# Run from the project root after rw51 (~10 s).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); RW <- file.path(ROOT, "output/risk_where_expressed"); FIG <- file.path(ROOT, "analysis/figures/fig5")
source(file.path(ROOT, "analysis/figures/fig5/fig5_style.R"))   # defines S (draw scale), DIS, DISORDER_COLS
W <- as.numeric(Sys.getenv("PANEL_W_MM", "90")); H <- as.numeric(Sys.getenv("PANEL_H_MM", "62"))
FDR <- 0.05; PER_DIS <- 3; JAC <- 0.5; WRAP <- 48
go <- fread(file.path(RW, "rw51_go_all_terms.csv"))
stopifnot(setequal(unique(go$disorder), DIS))

sig <- go[p.adjust < FDR][order(disorder, p.adjust)]
pick <- sig[, {
  gl <- strsplit(genes, "/"); keep <- integer(0)
  for (i in seq_len(.N)) {
    if (length(keep) >= PER_DIS) break
    jac <- vapply(keep, function(k) length(intersect(gl[[i]], gl[[k]])) / length(union(gl[[i]], gl[[k]])), 0)
    if (all(jac < JAC)) keep <- c(keep, i)
  }
  .SD[keep]
}, by = disorder]
n_sig <- sig[, .N, by = disorder][data.table(disorder = DIS), on = "disorder"][is.na(N), N := 0L]
fwrite(pick[, .(disorder, ontology, ID, Description, Count, n_list, FoldEnrichment, fdr = p.adjust, genes)],
       file.path(RW, "fig5_C_GO_terms_shown.csv"))
cat("terms shown:\n"); print(pick[, .(disorder, ontology, Description, Count, FE = round(FoldEnrichment, 2), fdr = signif(p.adjust, 2))])

cap1 <- function(x) sub("^(.)", "\\U\\1", sub("^negative regulation", "neg. regulation", sub("^positive regulation", "pos. regulation", x)), perl = TRUE)
b <- pick[, .(disorder, l10 = -log10(p.adjust), Count, lab = sprintf("%s (%s)", cap1(Description), ontology))]
none <- setdiff(DIS, b$disorder)
b <- rbind(b, data.table(disorder = none, l10 = NA_real_, Count = NA_integer_, lab = "No term with FDR < 0.05"))
b[, `:=`(dis = factor(disorder, levels = DIS), lab = vapply(lab, function(v) paste(strwrap(v, WRAP), collapse = "\n"), ""))]
b <- b[order(dis, -l10)]
b[, id := factor(sprintf("%s_%02d", disorder, seq_len(.N)))]
b[, id := factor(as.character(id), levels = rev(as.character(id)))]
ylab <- setNames(b$lab, as.character(b$id))
xmax <- max(b$l10, na.rm = TRUE) * 1.18

p <- ggplot(b, aes(l10, id)) +
  geom_col(aes(fill = disorder), width = 0.72, na.rm = TRUE) +
  geom_text(aes(label = Count), hjust = -0.25, size = TXT(4.6), family = FONT, colour = INK, na.rm = TRUE) +
  geom_vline(xintercept = -log10(FDR), linetype = "22", colour = "grey45", linewidth = 0.25 * S) +
  scale_fill_manual(values = DISORDER_COLS, guide = "none") +
  scale_x_continuous(limits = c(0, xmax), expand = expansion(mult = c(0, 0))) +
  scale_y_discrete(labels = function(v) ylab[v]) +
  facet_grid(dis ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "−log10 FDR", y = NULL, title = "GO of the risk isoforms' parent genes",
       caption = paste(strwrap(sprintf(paste(
         "enrichGO on each disorder's risk-isoform parent genes; background, every atlas gene; BH. Top %d terms per disorder with FDR < 0.05",
         "(near-duplicates skipped); number, risk genes in the term; dashed, FDR 0.05. BP, biological process; CC, cellular component.",
         "Terms with FDR < 0.05: %s."), PER_DIS, paste(sprintf("%s %d", n_sig$disorder, n_sig$N), collapse = ", ")), 105), collapse = "\n")) +
  theme_f5() + theme(plot.title = element_text(hjust = 0.5), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
                     axis.text.y = element_text(size = BASE - 1.5 * S, colour = INK, lineheight = 0.85, hjust = 1),
                     axis.text.x = element_text(size = BASE - 1 * S), axis.title.x = element_text(size = BASE - 1 * S),
                     strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = BASE - 0.5 * S, hjust = 1),
                     panel.spacing.y = unit(0.8 * S, "mm"), plot.caption.position = "plot",
                     plot.caption = element_text(size = BASE - 1.6 * S, colour = MUTED, hjust = 0, family = FONT, lineheight = 0.9),
                     plot.margin = margin(t = 1 * S, r = 2 * S, b = 1 * S, l = 1 * S))
save_pdf_scaled(p, file.path(FIG, "fig5_supp_GO_parent_genes.pdf"), W = W, H = H, S = S)
cat(sprintf("wrote fig5_supp_GO_parent_genes.pdf (%.0f x %.0f mm)\n", W, H))
