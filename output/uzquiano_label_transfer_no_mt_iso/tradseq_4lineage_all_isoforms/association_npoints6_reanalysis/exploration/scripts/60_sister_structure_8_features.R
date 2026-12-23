# 60 - Fig 3G, eight-feature version of script 53, with every
#   coding call re-derived WITHOUT SQANTI (script 49's diff_protein and utr3_differs were built on the SQANTI ORF, so 53a's last
#   two rows are replaced here).
#   Pairs: 49a (every within-gene pair of module members in a lineage; same-module | different-module | divergent, exclusive).
#   Per isoform:
#     annotated (ENST, all 15,295 sister ENSTs match GENCODE v47 exactly): coding class from the GENCODE v47 transcript_type
#       (protein_coding -> productive; nonsense_mediated_decay / non_stop_decay -> NMD; anything else -> non-coding) and the
#       annotated CDS + stop codon mapped onto the transcript, translated from the transcript sequence (self-check: no internal
#       stop, >= 97% of complete proteins start with M)
#     novel (BambuTx): first AUG with >= 50 codons; NMD when its stop ends > 50 nt upstream of the last exon-exon junction
#       (the explicit rule of scripts 38/39); non-coding when no such ORF
#   Features (TRUE / FALSE / NA = not defined for the pair):
#     alt_tss       5' starts (strand-aware, Bambu GTF) more than 50 nt apart
#     alt_3end      3' ends more than 50 nt apart
#     utr5_differs  |5'UTR length difference| >= 50 nt, pairs where both have a CDS
#     utr3_differs  |3'UTR length difference| >= 50 nt, pairs where both have a CDS
#     exon_differs  different exon number
#     diff_protein  different protein sequence, pairs where both are productive
#     diff_protein_or_coding  different protein, or one productive and the other not (NMD or non-coding); all pairs
#     productive_vs_nmd       one productive, the other NMD; pairs where both have a CDS
#   Chance and statistics exactly as script 53: expected = rate if each pair were a random sister pair of the same gene in the same
#   lineage; 2,000 gene bootstraps; P two-sided (normal approx.), Holm over 24 tests.
#   Writes sister_isoforms/60a_pair_features.csv, 60b_structure_vs_chance_8.csv, 60c_isoform_coding_calls.csv. ~3 min.
suppressPackageStartupMessages({ library(data.table); library(Biostrings) })
ROOT <- "."
RE <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis")
SIS <- file.path(RE, "exploration/sister_isoforms")
BAMBU_GTF <- file.path(ROOT, "data/ref_files/isoform_annotated.gtf")
GENCODE <- "data/ref_files/gencode.v47.annotation.gtf"
FASTA <- file.path(ROOT, "analysis/figures/fig3/rbp_motif_screen/fasta/all_tested_transcripts.fa")
set.seed(2026)
N_BOOT <- 2000; END_NT <- 50; UTR_NT <- 50; MIN_CODONS <- 50; NMD_NT <- 50
GROUPS <- c("same-module", "different-module", "divergent")
FEATS <- c(alt_3end = "Alternative 3′ end (>50 nt)", alt_tss = "Alternative TSS (>50 nt)",
           utr5_differs = "5′UTR length differs (≥50 nt)", utr3_differs = "3′UTR length differs (≥50 nt)",
           exon_differs = "Exon number differs", diff_protein = "Different protein",
           diff_protein_or_coding = "Different protein or coding potential", productive_vs_nmd = "Productive versus NMD")

pairs <- fread(file.path(SIS, "49a_pair_structure_all_pairs.csv"), select = c("lineage", "gene_symbol", "t1", "t2", "pair_type", "divergent"))
pairs[, group := fifelse(divergent, "divergent", pair_type)]
gid <- function(t) sub("-.*$", "", t)                                  # "ENST...9-GENE" -> GTF id "ENST...9"
tx <- data.table(transcript_id = unique(c(pairs$t1, pairs$t2)))[, gtf_id := gid(transcript_id)]
tx[, annotated := grepl("^ENST", gtf_id)]
cat(sprintf("Sister isoforms: %d (%d annotated, %d novel)\n", nrow(tx), sum(tx$annotated), sum(!tx$annotated)))

# ── exons (Bambu GTF): strand, ends, exon number, transcript-order exon table ───────────────────
ex <- fread(cmd = sprintf("awk -F'\\t' '$3==\"exon\"' %s", BAMBU_GTF), sep = "\t", header = FALSE, select = c(1, 4, 5, 7, 9),
            col.names = c("chr", "start", "end", "strand", "attr"))
ex[, gtf_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)][, attr := NULL]
ex <- ex[gtf_id %in% tx$gtf_id]
stopifnot(setequal(unique(ex$gtf_id), tx$gtf_id))
ex[, o := fifelse(strand == "+", start, -end)]; setorder(ex, gtf_id, o)
ex[, `:=`(w = end - start + 1L)][, tx_end := cumsum(w), by = gtf_id][, tx_start := tx_end - w + 1L]
geo <- ex[, .(strand = strand[1], tss = fifelse(strand[1] == "+", min(start), max(end)), tes = fifelse(strand[1] == "+", max(end), min(start)),
              n_exon = .N, tx_len = sum(w), last_junction = if (.N > 1) as.numeric(sum(w[-.N])) else NA_real_), by = gtf_id]
tx <- merge(tx, geo, by = "gtf_id")
seqs <- readDNAStringSet(FASTA)
tx[, in_fasta := gtf_id %in% names(seqs)]                             # a few tested transcripts have no sequence: coding NA
cat(sprintf("No sequence: %d sister isoforms\n", sum(!tx$in_fasta)))
stopifnot(all(width(seqs[tx[in_fasta == TRUE, gtf_id]]) == tx[in_fasta == TRUE, tx_len]))

# ── annotated: GENCODE v47 type + CDS / stop codon mapped to transcript coordinates ─────────────────
ids_file <- tempfile(); writeLines(sprintf('transcript_id "%s";', tx[annotated == TRUE, gtf_id]), ids_file)
gc <- fread(cmd = sprintf("grep -F -f %s %s | awk -F'\\t' '$3==\"transcript\" || $3==\"CDS\" || $3==\"stop_codon\"'", ids_file, GENCODE),
            sep = "\t", header = FALSE, select = c(3, 4, 5, 7, 8, 9), col.names = c("type", "start", "end", "strand", "phase", "attr"))
gc[, gtf_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]
gc <- gc[gtf_id %in% tx$gtf_id]
ttype <- gc[type == "transcript", .(gtf_id, tx_type = sub('.*transcript_type "([^"]+)".*', "\\1", attr))]
tx <- merge(tx, ttype, by = "gtf_id", all.x = TRUE)
stopifnot(all(!is.na(tx[annotated == TRUE, tx_type])))
to_tx <- function(id, pos) {                                           # genomic position -> 1-based transcript position
  e <- ex[gtf_id == id]; k <- which(pos >= e$start & pos <= e$end); if (length(k) != 1) return(NA_integer_)
  if (e$strand[1] == "+") e$tx_start[k] + (pos - e$start[k]) else e$tx_start[k] + (e$end[k] - pos)
}
cds <- gc[type %in% c("CDS", "stop_codon")]
cds_tx <- cds[, {
  g <- start[type == "CDS"]; h <- end[type == "CDS"]; s <- strand[1]
  first_base <- if (s == "+") min(g) else max(h); last_base <- if (s == "+") max(h) else min(g)
  ph <- if (s == "+") phase[type == "CDS"][which.min(g)] else phase[type == "CDS"][which.max(h)]
  .(cds_from = to_tx(gtf_id[1], first_base), cds_to = to_tx(gtf_id[1], last_base), phase = as.integer(ph),
    has_stop = any(type == "stop_codon"))
}, by = gtf_id]
tx <- merge(tx, cds_tx, by = "gtf_id", all.x = TRUE)
ann <- tx$annotated & !is.na(tx$cds_from) & tx$in_fasta
tx[, `:=`(cds_start = NA_integer_, cds_end = NA_integer_, protein = NA_character_)]
tx[ann, `:=`(cds_start = cds_from + phase, cds_end = cds_to + fifelse(has_stop, 3L, 0L))]
a <- which(ann)
cds_seq <- subseq(seqs[tx$gtf_id[a]], start = tx$cds_start[a], end = tx$cds_to[a])
cds_seq <- subseq(cds_seq, 1, 3 * (width(cds_seq) %/% 3))
tx$protein[a] <- as.character(suppressWarnings(translate(cds_seq, if.fuzzy.codon = "solve")))
bad <- grepl("\\*", tx$protein[a])
cat(sprintf("Annotated CDS translated: %d; internal stop (dropped): %d\n", length(a), sum(bad)))
tx$protein[a[bad]] <- NA
pm <- tx[ann & has_stop & !is.na(protein) & tx_type == "protein_coding", mean(startsWith(protein, "M"))]
cat(sprintf("Annotated complete proteins starting with M: %.1f%%\n", 100 * pm)); stopifnot(pm > 0.97)
tx[annotated == TRUE, cls := fcase(tx_type == "protein_coding" & !is.na(protein), "productive",
                                   tx_type %in% c("nonsense_mediated_decay", "non_stop_decay") & !is.na(cds_start), "NMD",
                                   default = "non-coding")]
tx[annotated == TRUE & tx_type == "protein_coding" & is.na(protein), cls := NA_character_]   # failed translation: undefined
tx[in_fasta == FALSE, cls := NA_character_]
tx[, source := fifelse(annotated, "GENCODE v47 annotation", "first AUG rule")]

# ── novel: first AUG with >= 50 codons, 50-nt NMD rule (scripts 38/39) ───────────────────────────
first_aug <- function(x) {
  L <- length(x)
  fr <- lapply(0:2, function(f) { n <- 3 * floor((L - f) / 3); if (n < 3) return(NULL)
    p <- as.character(translate(subseq(x, f + 1, f + n), if.fuzzy.codon = "solve")); list(p = p, stops = gregexpr("\\*", p)[[1]]) })
  for (a in start(matchPattern("ATG", x))) {
    f <- (a - 1) %% 3; F <- fr[[f + 1]]; if (is.null(F)) next
    i <- (a - 1 - f) / 3 + 1; st <- F$stops[F$stops > i][1]
    if (is.na(st) || st < 0) next
    if (st - i >= MIN_CODONS) return(list(start = a, stop_end = f + 3 * st, protein = substr(F$p, i, st - 1)))
  }
  list(start = NA_integer_, stop_end = NA_integer_, protein = NA_character_)
}
nv <- which(!tx$annotated & tx$in_fasta)
fa <- lapply(nv, function(k) first_aug(seqs[[tx$gtf_id[k]]]))
tx$cds_start[nv] <- vapply(fa, function(z) as.integer(z$start), 0L)
tx$cds_end[nv] <- vapply(fa, function(z) as.integer(z$stop_end), 0L)
tx$protein[nv] <- vapply(fa, function(z) as.character(z$protein), "")
tx[annotated == FALSE & in_fasta == TRUE, cls := fcase(is.na(cds_start), "non-coding",
                                    !is.na(last_junction) & (last_junction - cds_end) > NMD_NT, "NMD", default = "productive")]
tx[cls != "productive", protein := NA]
d39 <- fread(file.path(SIS, "39d_sister_isoform_proteins.csv"), select = c("gtf_transcript_id", "fa_protein"))
chk <- merge(tx[annotated == FALSE, .(gtf_id, protein, cls)], d39, by.x = "gtf_id", by.y = "gtf_transcript_id")
cat(sprintf("Novel first-AUG proteins identical to script 39d where both exist: %.1f%% of %d\n",
            100 * chk[!is.na(fa_protein) & cls == "productive", mean(protein == fa_protein)], chk[!is.na(fa_protein) & cls == "productive", .N]))
tx[, `:=`(utr5 = fifelse(is.na(cds_start), NA_real_, cds_start - 1), utr3 = fifelse(is.na(cds_end), NA_real_, tx_len - cds_end))]
print(tx[, .N, by = .(source, cls)][order(source, cls)])

# ── pair features ─────────────────────────────────────────────────────────────────────────────
A <- tx[match(pairs$t1, transcript_id)]; B <- tx[match(pairs$t2, transcript_id)]
both_cds <- !is.na(A$cds_start) & !is.na(B$cds_start); both_prod <- A$cls %in% "productive" & B$cls %in% "productive"
defined <- !is.na(A$cls) & !is.na(B$cls)
pairs[, `:=`(
  alt_3end = abs(A$tes - B$tes) > END_NT,
  alt_tss = abs(A$tss - B$tss) > END_NT,
  utr5_differs = fifelse(both_cds, abs(A$utr5 - B$utr5) >= UTR_NT, NA),
  utr3_differs = fifelse(both_cds, abs(A$utr3 - B$utr3) >= UTR_NT, NA),
  exon_differs = A$n_exon != B$n_exon,
  diff_protein = fifelse(both_prod, A$protein != B$protein, NA),
  diff_protein_or_coding = fifelse(!defined, NA, fifelse(both_prod, A$protein != B$protein,
                                                         (A$cls == "productive") != (B$cls == "productive"))),
  productive_vs_nmd = fifelse(both_cds & defined, (A$cls == "productive" & B$cls == "NMD") | (A$cls == "NMD" & B$cls == "productive"), NA))]
cat("\nFeature rates by group (observed, % of defined pairs):\n")
print(pairs[, lapply(.SD, function(v) round(100 * mean(v, na.rm = TRUE), 1)), by = group, .SDcols = names(FEATS)])
old <- fread(file.path(SIS, "49a_pair_structure_all_pairs.csv"), select = c("t1", "t2", "lineage", "alt_3end"))
cat(sprintf("alt_3end agrees with 49a: %.2f%%\n", 100 * mean(merge(pairs[, .(t1, t2, lineage, a = alt_3end)], old,
                                                                    by = c("t1", "t2", "lineage"))[, a == alt_3end], na.rm = TRUE)))

# ── observed vs within-gene chance (script 53 method) ─────────────────────────────────────────
pairs[, stratum := paste(lineage, gene_symbol)]
cols <- list()
for (g in GROUPS) {
  inG <- pairs$group == g; q <- ave(as.numeric(inG), pairs$stratum)
  for (f in names(FEATS)) {
    x <- as.numeric(pairs[[f]]); def <- !is.na(x); x[!def] <- 0
    cols[[paste(g, f, "A", sep = "|")]] <- inG * x; cols[[paste(g, f, "B", sep = "|")]] <- inG * def
    cols[[paste(g, f, "C", sep = "|")]] <- q * x;   cols[[paste(g, f, "D", sep = "|")]] <- q * def
  }
}
M <- rowsum(do.call(cbind, cols), pairs$gene_symbol)
effect <- function(S, g, f) { k <- function(s) S[, paste(g, f, s, sep = "|")]; 100 * (k("A") / k("B") - k("C") / k("D")) }
n <- nrow(M)
Wb <- t(vapply(seq_len(N_BOOT), function(b) tabulate(sample.int(n, n, replace = TRUE), n), numeric(n)))
SB <- Wb %*% M; S0 <- matrix(colSums(M), nrow = 1, dimnames = list(NULL, colnames(M)))
res <- rbindlist(lapply(GROUPS, function(g) rbindlist(lapply(names(FEATS), function(f) {
  k <- function(s) S0[, paste(g, f, s, sep = "|")]
  bt <- effect(SB, g, f); est <- effect(S0, g, f)
  data.table(group = g, feature = f, label = FEATS[[f]], n_pairs = k("B"), observed_pct = 100 * k("A") / k("B"),
             expected_pct = 100 * k("C") / k("D"), effect_pp = est, ci_lo = quantile(bt, 0.025), ci_hi = quantile(bt, 0.975),
             boot_se = sd(bt), p = 2 * pnorm(-abs(est / sd(bt))))
}))))
res[, p_holm := p.adjust(p, "holm")]
fwrite(res[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 4) else v)], file.path(SIS, "60b_structure_vs_chance_8.csv"))
fwrite(pairs[, c("lineage", "gene_symbol", "t1", "t2", "group", names(FEATS)), with = FALSE], file.path(SIS, "60a_pair_features.csv"))
fwrite(tx[, .(transcript_id, gtf_id, source, tx_type, cls, cds_start, cds_end, utr5, utr3, tx_len, n_exon, protein_aa = nchar(protein))],
       file.path(SIS, "60c_isoform_coding_calls.csv"))
options(width = 200)
print(res[, .(group, feature, n_pairs, obs = round(observed_pct, 1), exp = round(expected_pct, 1), effect = round(effect_pp, 2),
              ci = sprintf("[%.2f, %.2f]", ci_lo, ci_hi), p_holm = signif(p_holm, 2))])
cat("Wrote 60a_pair_features.csv, 60b_structure_vs_chance_8.csv, 60c_isoform_coding_calls.csv\n")
