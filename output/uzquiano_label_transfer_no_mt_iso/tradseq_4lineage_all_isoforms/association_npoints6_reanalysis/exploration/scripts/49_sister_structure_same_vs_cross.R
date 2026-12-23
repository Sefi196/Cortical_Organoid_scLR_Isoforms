# 49 - Fact-check of the Fig 3H paragraph: are different-module sisters more different in structure and protein than
#   same-module sisters, and are divergent sisters more different still?
#   Pairs: EVERY within-gene pair of module members in a lineage (02_lineage_module_membership.csv), labelled
#     same-module       both isoforms in one temporal module
#     different-module  isoforms in two modules (= the 16,252 pairs of 39c)
#     divergent         the 42a subset of different-module pairs (r < 0.5, fc_divergence_max >= 2, lower sister >= 0.1)
#   Metrics per pair (one definition for all three groups):
#     alt_3end      3' ends (TES, strand-aware, from data/ref_files/isoform_annotated.gtf) more than END_NT apart
#     utr3_differs  |3'UTR length difference| >= UTR_NT, among pairs where both sisters have a SQANTI ORF (UTRs defined)
#     len_diff_nt   |transcript length difference|
#     diff_protein  different SQANTI protein, among pairs where both sisters are productive (coding, not NMD, CDS translates)
#     possible_fragment  one sister's intron chain is a contiguous run of the other's, inside its span (script 42 rule)
#   Robustness: (1) within gene - genes with both pair types, each gene's pairs of a type averaged to one value, paired
#   Wilcoxon; (2) possible-fragment pairs removed; (3) per lineage; (4) 3'UTR cutoff 1/50/100 nt.
#   SQANTI ORF rule only: the first-AUG proteins (39d) exist for sister isoforms only, not for unsplit genes.
#   Writes sister_isoforms/49a_pair_structure_all_pairs.csv (per pair), 49b_headline.csv, 49c_by_lineage.csv,
#   49d_within_gene.csv, 49e_utr_cutoff.csv. Figure: 50_sister_structure_figure.R.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(Biostrings); library(data.table) })
ROOT <- "."
RE <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis")
SIS <- file.path(RE, "exploration/sister_isoforms")
GTF <- file.path(ROOT, "data/ref_files/isoform_annotated.gtf")
LINEAGES <- c("CFuPN", "CPN", "Astroglia", "GlialPrec")
END_NT <- 50; UTR_NT <- 50; FRAG_TOL <- 100
GROUPS <- c("same-module", "different-module", "divergent")

m <- read_csv(file.path(RE, "herring_style_lineage_specific_isoform_trends/tables/02_lineage_module_membership.csv"), show_col_types = FALSE) |>
  filter(!is.na(module), lineage %in% LINEAGES)
feat <- read_csv(file.path(ROOT, "analysis/figures/fig3/marker_isoform_features/tables/marker_isoform_predicted_features.csv"),
                 show_col_types = FALSE) |> distinct(transcript_id, .keep_all = TRUE)
stopifnot(all(unique(m$transcript_id) %in% feat$transcript_id))

# ── all within-gene pairs ────────────────────────────────────────────────────────────────
mm <- m |> dplyr::select(lineage, gene_symbol, transcript_id, module) |> add_count(lineage, gene_symbol, name = "n_members") |> filter(n_members >= 2)
pairs <- mm |> group_by(lineage, gene_symbol) |>
  group_modify(function(x, k) { cb <- combn(nrow(x), 2)
    tibble(t1 = x$transcript_id[cb[1, ]], t2 = x$transcript_id[cb[2, ]], module_1 = x$module[cb[1, ]], module_2 = x$module[cb[2, ]]) }) |>
  ungroup() |> mutate(pair_type = ifelse(module_1 == module_2, "same-module", "different-module"))
cat("Pairs per lineage and type:\n"); print(as.data.frame(pairs |> count(lineage, pair_type) |> pivot_wider(names_from = pair_type, values_from = n)))

# divergent flag: 42a pairs, matched in either orientation
div <- read_csv(file.path(SIS, "divergent_set/42a_divergent_sister_pairs.csv"), show_col_types = FALSE)
c39 <- read_csv(file.path(SIS, "39c_sister_pairs_master.csv"), show_col_types = FALSE, col_select = c("lineage", "transcript_id_A", "transcript_id_B"))
key <- function(l, a, b) paste(l, pmin(a, b), pmax(a, b))
pairs$key <- key(pairs$lineage, pairs$t1, pairs$t2)
stopifnot(setequal(pairs$key[pairs$pair_type == "different-module"], key(c39$lineage, c39$transcript_id_A, c39$transcript_id_B)))
stopifnot(all(key(div$lineage, div$transcript_id_A, div$transcript_id_B) %in% pairs$key))
pairs$divergent <- pairs$key %in% key(div$lineage, div$transcript_id_A, div$transcript_id_B)
cat(sprintf("Different-module pairs match 39c exactly (%d); divergent pairs found: %d of %d\n",
            sum(pairs$pair_type == "different-module"), sum(pairs$divergent), nrow(div)))

# ── SQANTI proteins for every module member (recipe of scripts 18/39) ───────────────────
tx <- feat |> filter(transcript_id %in% mm$transcript_id) |>
  transmute(transcript_id, gtf_id = gtf_transcript_id, coding = coding_class %in% c("Predicted coding", "Predicted NMD"),
            nmd = coding_class %in% "Predicted NMD" | predicted_NMD_sqanti %in% TRUE, utr_orf_eligible, utr3_length, utr5_length, transcript_length)
seqs <- readDNAStringSet(file.path(ROOT, "analysis/figures/fig3/rbp_motif_screen/fasta/all_tested_transcripts.fa"))
cand <- tx |> filter(coding, utr_orf_eligible %in% TRUE, gtf_id %in% names(seqs))
s <- seqs[cand$gtf_id]; stopifnot(all(width(s) == cand$transcript_length))
cds <- subseq(s, start = cand$utr5_length + 1, end = width(s) - cand$utr3_length); ok <- width(cds) %% 3 == 0 & width(cds) >= 30
aa <- rep(NA_character_, nrow(cand)); aa[ok] <- sub("\\*$", "", as.character(suppressWarnings(translate(cds[ok], if.fuzzy.codon = "solve"))))
aa[grepl("\\*", aa)] <- NA
pm <- mean(startsWith(na.omit(aa), "M")); cat(sprintf("SQANTI proteins: %d, starting with M %.1f%%\n", sum(!is.na(aa)), 100 * pm)); stopifnot(pm > 0.97)
tx <- tx |> left_join(tibble(transcript_id = cand$transcript_id, protein = aa), by = "transcript_id") |>
  mutate(in_fasta = gtf_id %in% names(seqs),
         productive = case_when(!in_fasta ~ NA, coding & !nmd & is.na(protein) ~ NA, TRUE ~ coding & !nmd),
         has_utr = coding & !is.na(utr3_length))

# ── 3' ends and fragment flag from the GTF ──────────────────────────────────────────────
ex <- fread(cmd = sprintf("awk -F'\\t' '$3==\"exon\"' %s", GTF), sep = "\t", header = FALSE,
            select = c(1, 4, 5, 7, 9), col.names = c("chr", "start", "end", "strand", "attr"))
ex[, tid := sub('.*transcript_id "([^"]+)".*', "\\1", attr)][, attr := NULL]
need_ids <- tx$gtf_id
ex <- ex[tid %in% need_ids]; setorder(ex, tid, start)
cat(sprintf("Transcripts with exons in the GTF: %d of %d\n", uniqueN(ex$tid), nrow(tx)))
ends <- ex[, .(chr = chr[1], strand = strand[1], tes = if (strand[1] == "+") max(end) else min(start),
               intr = list(if (.N > 1) paste(end[-.N] + 1, start[-1] - 1) else character(0)),
               lo = min(start), hi = max(end)), by = tid]
E <- split(ends, ends$tid)
subchain <- function(x, y) {               # x could be a truncated copy of y (script 42 rule)
  if (x$lo < y$lo - FRAG_TOL || x$hi > y$hi + FRAG_TOL) return(FALSE)
  ix <- x$intr[[1]]; iy <- y$intr[[1]]
  if (!length(ix)) return(TRUE)
  k <- match(ix, iy); !anyNA(k) && all(diff(k) == 1) && length(ix) < length(iy)
}
g1 <- tx$gtf_id[match(pairs$t1, tx$transcript_id)]; g2 <- tx$gtf_id[match(pairs$t2, tx$transcript_id)]
geo <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  a <- E[[g1[i]]]; b <- E[[g2[i]]]
  if (is.null(a) || is.null(b)) return(list(same_locus = NA, tes_distance_nt = NA_real_, possible_fragment = NA))
  if (a$chr != b$chr || a$strand != b$strand) return(list(same_locus = FALSE, tes_distance_nt = NA_real_, possible_fragment = NA))
  list(same_locus = TRUE, tes_distance_nt = abs(a$tes - b$tes), possible_fragment = subchain(a, b) || subchain(b, a))
}))
pairs <- bind_cols(pairs, geo)

# ── per-pair metrics ────────────────────────────────────────────────────────────────────
X1 <- tx[match(pairs$t1, tx$transcript_id), ]; X2 <- tx[match(pairs$t2, tx$transcript_id), ]
pairs <- pairs |> mutate(
  alt_3end = ifelse(same_locus %in% TRUE, tes_distance_nt > END_NT, NA),
  both_utr = X1$has_utr & X2$has_utr,
  utr3_diff_nt = ifelse(both_utr, abs(X1$utr3_length - X2$utr3_length), NA),
  utr3_differs = ifelse(both_utr, utr3_diff_nt >= UTR_NT, NA),
  len_diff_nt = abs(X1$transcript_length - X2$transcript_length),
  both_productive = X1$productive %in% TRUE & X2$productive %in% TRUE,
  diff_protein = ifelse(both_productive, X1$protein != X2$protein, NA))
write_csv(pairs |> dplyr::select(-key), file.path(SIS, "49a_pair_structure_all_pairs.csv"))

# long format: divergent pairs appear in BOTH different-module and divergent
long <- bind_rows(pairs |> mutate(group = pair_type), pairs |> filter(divergent) |> mutate(group = "divergent")) |>
  mutate(group = factor(group, GROUPS))
pct <- function(x) round(100 * mean(x, na.rm = TRUE), 1)
summ <- function(d) d |> summarise(pairs = n(), genes = n_distinct(paste(lineage, gene_symbol)),
  n_3end = sum(!is.na(alt_3end)), pct_alt_3end = pct(alt_3end),
  n_utr = sum(!is.na(utr3_differs)), pct_utr3_differs = pct(utr3_differs),
  median_len_diff_nt = median(len_diff_nt, na.rm = TRUE),
  n_protein = sum(!is.na(diff_protein)), pct_diff_protein = pct(diff_protein),
  pct_possible_fragment = pct(possible_fragment), .groups = "drop")
options(width = 220)
head1 <- long |> group_by(group) |> summ() |> mutate(subset = "all pairs")
head2 <- long |> filter(possible_fragment %in% FALSE) |> group_by(group) |> summ() |> mutate(subset = "possible fragments removed")
headline <- bind_rows(head1, head2)
cat("\n== Headline (paragraph: 3' end 41.4 / 56.3 / 60.0; 3'UTR 47.9 / 62.2 / 65.7; median length 429 / 823 / -; protein 80.2 / 85.5 / 86.1) ==\n")
print(as.data.frame(headline))
bylin <- long |> group_by(lineage, group) |> summ() |> arrange(match(lineage, LINEAGES), group)
cat("\n== By lineage ==\n"); print(as.data.frame(bylin))

# ── within gene: genes that have both same-module and different-module pairs ─────────────
wg <- pairs |> group_by(lineage, gene_symbol, pair_type) |>
  summarise(alt_3end = mean(alt_3end, na.rm = TRUE), utr3_differs = mean(utr3_differs, na.rm = TRUE),
            len_diff_nt = median(len_diff_nt), diff_protein = mean(diff_protein, na.rm = TRUE), .groups = "drop") |>
  pivot_longer(c(alt_3end, utr3_differs, len_diff_nt, diff_protein), names_to = "metric") |>
  pivot_wider(names_from = pair_type, values_from = value) |>
  filter(is.finite(`same-module`), is.finite(`different-module`))
within <- wg |> group_by(metric) |>
  summarise(genes = n(), same_module = round(mean(`same-module`), 3), different_module = round(mean(`different-module`), 3),
            median_same = round(median(`same-module`), 1), median_different = round(median(`different-module`), 1),
            genes_different_higher = sum(`different-module` > `same-module`), genes_same_higher = sum(`same-module` > `different-module`),
            wilcoxon_p = signif(wilcox.test(`different-module`, `same-module`, paired = TRUE)$p.value, 2), .groups = "drop")
cat("\n== Within gene (gene-level means for fractions, medians for length; paired Wilcoxon) ==\n"); print(as.data.frame(within))

# ── 3'UTR cutoff sensitivity ────────────────────────────────────────────────────────────
utr <- bind_rows(lapply(c(1, 20, 50, 100), function(cut) long |> filter(!is.na(utr3_diff_nt)) |> group_by(group) |>
  summarise(cutoff_nt = cut, pairs = n(), pct_differs = pct(utr3_diff_nt >= cut), .groups = "drop")))
cat("\n== 3'UTR length difference cutoff ==\n"); print(as.data.frame(utr |> pivot_wider(id_cols = group, names_from = cutoff_nt, values_from = pct_differs, names_prefix = ">=")))

write_csv(headline, file.path(SIS, "49b_headline.csv")); write_csv(bylin, file.path(SIS, "49c_by_lineage.csv"))
write_csv(within, file.path(SIS, "49d_within_gene.csv")); write_csv(utr, file.path(SIS, "49e_utr_cutoff.csv"))
cat("\nWrote 49a-49e to", SIS, "\n")
