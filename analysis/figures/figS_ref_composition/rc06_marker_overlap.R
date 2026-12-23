#!/usr/bin/env Rscript
# =============================================================================
# rc06 - marker-gene overlap between our long-read cell types and published PGP1 short-read cell types, per time point (2026-12-11).
# Complements rc04 (whose correlation uses the REFERENCE's markers only): here markers are found independently in EACH dataset
# (Seurat FindAllMarkers, Wilcoxon, one cell type vs the rest at that age, positive markers, min.pct 0.25, log2FC > 0.25, adj. p < 0.05,
# max 1,000 cells per type), over the genes shared by both datasets (MT-/ribosomal excluded). Top N_TOP markers per type by log2FC.
# Overlap = number of our top-N markers that are also in the reference type's top-N; hypergeometric p (universe = shared genes), BH over
# all pairs at that age. Same references, exclusions and expected-match boxes as rc04.
# Outputs (this folder): rc06_markers_<dataset>_<age>.csv (cached), rc06_marker_overlap.csv (plotted by rc04).
# Run from the project root (~10-20 min cold, one core; seconds once markers are cached).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(qs) })
ROOT <- getwd(); OUT_DIR_RC <- file.path(ROOT, "analysis/figures/figS_ref_composition")
MIN_REF_CELLS <- 50; N_TOP <- 50; DROP <- "Unknown"; AGES <- c("1 month", "3 months", "6 months")
OUR_ORDER <- c("aRG", "aRG (cycling)", "oRG", "oRG/Astroglia", "Astroglia", "Oligo progenitors", "IPs", "Subcortical progenitors", "CH",
  "Cajal-Retzius", "pre-delaminating Neural Crest", "Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs", "Progenitors neurons",
  "Newborn CFuPNs", "CFuPNs", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN")
REF_ORDER <- c("aRG", "Cycling Progenitors", "oRG", "oRG II", "oRG/Astroglia", "Astroglia", "Glial precursors", "IP", "IPCs", "Subcortical",
  "Cortical Hem", "Cajal Retzius", "Newborn PNs", "Newborn DL PNs", "Unspecified PN", "Newborn CFuPN", "CFuPN", "Newborn CPN", "CPN",
  "IN progenitors", "Immature IN", "GABAergic Neurons 1")
ct_lab <- c("CH" = "Cortical hem", "pre-delaminating Neural Crest" = "Neural crest", "Preplate/Subplate Neurons" = "Preplate/subplate neurons",
            "Progenitors neurons" = "Projection neurons")
lab_of <- function(x) unname(ifelse(x %in% names(ct_lab), ct_lab[x], x))

O <- qread(file.path(OUT_DIR_RC, "rc04_ours_rna_counts.qs"))
REF <- list(); REF_NAME <- c()
R1 <- qread(file.path(ROOT, "data/external/Paulson/pgp1_ref_1m_counts_paulsen_labels.qs")); REF[["1 month"]] <- R1; REF_NAME["1 month"] <- "Paulsen et al., 2022"
R36 <- qread(file.path(ROOT, "data/external/velasco_GSE129519/pgp1_ref_3m_6m_counts_uzquiano_labels.qs"))
for (a in c("3 months", "6 months")) { k <- R36$meta$age == a; REF[[a]] <- list(counts = R36$counts[, k], meta = R36$meta[k]); REF_NAME[a] <- "Uzquiano et al., 2022" }
rm(R1, R36); invisible(gc())
HARM <- fread(file.path(OUT_DIR_RC, "rc02_label_harmonisation.csv"))

markers <- function(cnt, md, tag, a) {                                          # cached per dataset x age
  f <- file.path(OUT_DIR_RC, sprintf("rc06_markers_%s_%s.csv", tag, sub(" ", "_", a)))
  if (!file.exists(f)) {
    suppressPackageStartupMessages(library(Seurat)); t0 <- Sys.time()
    s <- NormalizeData(CreateSeuratObject(cnt[, md$cell]), verbose = FALSE); Idents(s) <- factor(md$celltype)
    m <- as.data.table(FindAllMarkers(s, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, max.cells.per.ident = 1000,
                                      random.seed = 1, verbose = FALSE))
    fwrite(m, f); cat(sprintf("   markers %s %s: %d rows, %.1f min\n", tag, a, nrow(m), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  m <- fread(f); m[p_val_adj < 0.05][order(-avg_log2FC), head(.SD, N_TOP), by = cluster]
}

res <- list()
for (a in AGES) {
  R <- REF[[a]]; om <- O$meta[age == a & !celltype %in% DROP]
  rtab <- R$meta[!celltype %in% DROP, .N, by = celltype][N >= MIN_REF_CELLS]; rm_ <- R$meta[celltype %in% rtab$celltype]
  sg <- intersect(rownames(O$counts), rownames(R$counts)); sg <- sg[!grepl("^MT-|^RP[SL]\\d", sg)]; N_U <- length(sg)   # gene universe
  cat(sprintf("\n== %s: %d shared genes\n", a, N_U))
  mo <- markers(O$counts[sg, ], om, "ours", a); mr <- markers(R$counts[sg, ], rm_, "ref", a)
  so <- split(mo$gene, mo$cluster); sr <- split(mr$gene, mr$cluster)
  cat("   top markers per type (ours):", paste(sprintf("%s %d", names(so), lengths(so)), collapse = "; "), "\n")
  cat("   top markers per type (ref): ", paste(sprintf("%s %d", names(sr), lengths(sr)), collapse = "; "), "\n")
  g <- CJ(ours = names(so), ref = names(sr))
  g[, `:=`(n_ours = lengths(so[ours]), n_ref = lengths(sr[ref]),
           shared = mapply(function(x, y) length(intersect(so[[x]], sr[[y]])), ours, ref))]
  g[, p := phyper(shared - 1, n_ref, N_U - n_ref, n_ours, lower.tail = FALSE)]          # N_U, not the 'shared' column
  g[, `:=`(age = a, fdr = p.adjust(p, "BH"))]
  res[[a]] <- g
}
OV <- rbindlist(res)
OV[, src := ifelse(age == "1 month", "Paulsen 2022", "Uzquiano 2022")]
OV <- merge(merge(OV, HARM[source == "This study", .(ours = label, h_o = harm)], by = "ours", all.x = TRUE),
            HARM[source != "This study", .(src = source, ref = label, h_r = harm)], by = c("src", "ref"), all.x = TRUE)
OV[, expected := !is.na(h_o) & !is.na(h_r) & h_o == h_r]
fwrite(OV[order(match(age, AGES), match(ours, OUR_ORDER), match(ref, REF_ORDER)), .(age, ours, ref, n_ours, n_ref, shared, p, fdr, expected)],
       file.path(OUT_DIR_RC, "rc06_marker_overlap.csv"))
best <- OV[, .SD[order(-shared)][1, .(best_ref = ref, best_shared = shared)], by = .(age, ours)]
best <- merge(best, OV[expected == TRUE, .(expected_ref = paste(ref, collapse = " / "), shared_expected = max(shared)), by = .(age, ours)],
              by = c("age", "ours"), all.x = TRUE)[order(match(age, AGES), match(ours, OUR_ORDER))]
cat("\n"); print(best)
w <- best[!is.na(expected_ref)]
cat(sprintf("\nExpected type has the most shared markers: %d of %d (ties count if the expected type is among the maxima)\n",
            sum(w$shared_expected == w$best_shared), nrow(w)))

# The overlap is drawn as the 'shared markers' panel of FigS_reference_expression.pdf (rc04); run rc06 before rc04.
