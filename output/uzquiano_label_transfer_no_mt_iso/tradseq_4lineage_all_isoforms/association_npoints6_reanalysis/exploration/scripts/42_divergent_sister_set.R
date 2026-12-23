# 42 - The divergent sister-isoform set: sisters whose own curves differ, not sisters split across adjacent clusters.
#   Selection, applied to every cross-module sister pair in 39c:
#     curve_r < 0.5                   the two fitted log1p curves do not share a shape
#     fc_divergence_max >= 2          somewhere along the lineage one sister changes >= 4x more than the other
#     lower_sister_max_count >= 0.1   the less expressed sister peaks at >= 0.1 fitted counts/cell
#   divergent_core = the same with curve_r < 0 (the sisters move in opposite directions): cleanest examples.
#   Writes divergent_set/ :
#     42a_divergent_sister_pairs.csv     one row per pair x lineage: selection stats, module relationship, protein change under both
#                                        ORF rules, exon-level structural differences, and each sister's isoform info side by side (_A/_B)
#     42b_divergent_sister_isoforms.csv  one row per isoform x lineage in >= 1 selected pair: its full 39a row + its divergent partners
#     42c_divergent_sister_genes.csv     one row per gene x lineage: counts and a representative pair (largest fc_divergence_max)
#     42d_summary_counts.csv             per lineage
#   A = the more expressed sister (mean fitted log1p), as in 02/39c. Isoform columns are defined in ../39_column_dictionary.csv.
#   Exon-level events reuse the definitions of script 10 (END_TOL 100 nt), here symmetric (A vs B) instead of early vs late.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(data.table) })
ROOT <- "."
RE <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms/association_npoints6_reanalysis")
SIS <- file.path(RE, "exploration/sister_isoforms"); OUT <- file.path(SIS, "divergent_set"); dir.create(OUT, showWarnings = FALSE)
GTF <- file.path(ROOT, "data/ref_files/isoform_annotated.gtf")
LINEAGES <- c("CFuPN", "CPN", "Astroglia", "GlialPrec")
R_MAX <- 0.5; DIV_MIN <- 2; FLOOR <- 0.1; END_TOL <- 100

iso <- read_csv(file.path(SIS, "39a_sister_isoforms_master.csv"), show_col_types = FALSE)
pairs_all <- read_csv(file.path(SIS, "39c_sister_pairs_master.csv"), show_col_types = FALSE)
prot <- read_csv(file.path(SIS, "39d_sister_isoform_proteins.csv"), show_col_types = FALSE)
mods <- read_csv(file.path(SIS, "39b_module_annotation.csv"), show_col_types = FALSE)

# ── selection ────────────────────────────────────────────────────────────────────────────
sel <- pairs_all |> filter(curve_r < R_MAX, fc_divergence_max >= DIV_MIN, lower_sister_max_count >= FLOOR) |>
  mutate(divergent_core = curve_r < 0)
cat("Selected pairs per lineage (core in brackets):\n")
print(as.data.frame(sel |> group_by(lineage) |> summarise(pairs = n(), core = sum(divergent_core), genes = n_distinct(gene_symbol), .groups = "drop") |>
                      arrange(match(lineage, LINEAGES))))

# ── module relationship: trend labels + module-centre r (scaled curves, as in scripts 40/41) ──
m <- read_csv(file.path(RE, "herring_style_lineage_specific_isoform_trends/tables/02_lineage_module_membership.csv"), show_col_types = FALSE) |>
  filter(!is.na(module))
SC <- readRDS(file.path(RE, "checkpoints/joint_scaled_curves_100points.rds"))$scaled_curves[m$pair_id, ]
cs <- rowsum(SC, m$module); centres <- cs / as.vector(table(m$module)[rownames(cs)]); centre_r <- cor(t(centres))
lab <- setNames(mods$trend_class, mods$module)
broad <- function(t) case_when(grepl("up$", t) & t != "transient up" ~ "increasing", grepl("down$", t) & t != "transient down" ~ "decreasing", TRUE ~ t)
label_rel <- function(a, b) { ta <- lab[a]; tb <- lab[b]; ba <- broad(ta); bb <- broad(tb)
  case_when(ta == tb ~ "identical label",
            ba == bb ~ "same direction, different timing",
            (ba == "increasing" & bb == "decreasing") | (ba == "decreasing" & bb == "increasing") ~ "opposite: up vs down",
            (ba == "transient up" & bb == "transient down") | (ba == "transient down" & bb == "transient up") ~ "opposite: peak vs dip",
            TRUE ~ "steady vs transient") }
sel <- sel |> mutate(label_relationship = label_rel(module_A, module_B),
                     module_centre_r = round(centre_r[cbind(module_A, module_B)], 3),
                     adjacent_modules = broad(lab[module_A]) == broad(lab[module_B]) | module_centre_r >= 0.9)

# ── protein change under both ORF rules (39d proteins) ───────────────────────────────────
iso_key <- iso |> distinct(transcript_id, sq_productive, fa_productive)
P <- prot |> dplyr::select(transcript_id, sq_protein, fa_protein) |> left_join(iso_key, by = "transcript_id")
last10 <- function(s) substr(s, pmax(nchar(s) - 9, 1), nchar(s))
prot_change <- function(pa, pb, qa, qb) case_when(
  is.na(qa) | is.na(qb) ~ NA_character_, !qa & !qb ~ "Neither codes", xor(qa, qb) ~ "ORF lost in one",
  pa == pb ~ "Same protein",
  substr(pa, 1, 10) == substr(pb, 1, 10) & last10(pa) == last10(pb) ~ "Different protein: middle",
  substr(pa, 1, 10) != substr(pb, 1, 10) & last10(pa) == last10(pb) ~ "Different protein: N-terminus",
  substr(pa, 1, 10) == substr(pb, 1, 10) & last10(pa) != last10(pb) ~ "Different protein: C-terminus",
  TRUE ~ "Different protein: both ends")
PA <- P[match(sel$transcript_id_A, P$transcript_id), ]; PB <- P[match(sel$transcript_id_B, P$transcript_id), ]
sel <- sel |> mutate(
  protein_change_sqanti = prot_change(PA$sq_protein, PB$sq_protein, PA$sq_productive, PB$sq_productive),
  protein_change_first_aug = prot_change(PA$fa_protein, PB$fa_protein, PA$fa_productive, PB$fa_productive),
  aa_length_diff_sqanti = ifelse(PA$sq_productive %in% TRUE & PB$sq_productive %in% TRUE, abs(nchar(PA$sq_protein) - nchar(PB$sq_protein)), NA),
  aa_length_diff_first_aug = ifelse(PA$fa_productive %in% TRUE & PB$fa_productive %in% TRUE, abs(nchar(PA$fa_protein) - nchar(PB$fa_protein)), NA))
stopifnot(all((sel$protein_change_sqanti == "Same protein") == (sel$orf_outcome_sqanti == "Same protein"), na.rm = TRUE))

# ── exon-level structure (script 10 definitions, symmetric) ──────────────────────────────
gtf_id <- function(x) sub("-.*$", "", x)
need <- unique(gtf_id(c(sel$transcript_id_A, sel$transcript_id_B)))
ex <- fread(cmd = sprintf("awk -F'\\t' '$3==\"exon\"' %s", GTF), sep = "\t", header = FALSE,
            select = c(1, 4, 5, 7, 9), col.names = c("chr", "start", "end", "strand", "attr"))
ex[, tx := sub('.*transcript_id "([^"]+)".*', "\\1", attr)][, attr := NULL]
ex <- ex[tx %in% need]; setorder(ex, tx, start)
cat(sprintf("Transcripts needed %d, found in GTF %d\n", length(need), uniqueN(ex$tx)))
ex_list <- split(as.data.frame(ex[, .(start, end)]), ex$tx)
tx_info <- ex[, .(strand = strand[1], chr = chr[1]), by = tx]
strand_of <- setNames(tx_info$strand, tx_info$tx); chr_of <- setNames(tx_info$chr, tx_info$tx)
introns <- function(x) if (nrow(x) < 2) matrix(numeric(0), ncol = 2) else cbind(x$end[-nrow(x)] + 1, x$start[-1] - 1)
overlaps <- function(s1, e1, s2, e2) s1 <= e2 & s2 <= e1
retains <- function(iX, eY) {
  if (!nrow(iX)) return(FALSE)
  k <- which(iX[, 1] >= min(eY$start) & iX[, 2] <= max(eY$end))
  any(vapply(k, function(j) any(eY$start <= iX[j, 1] & eY$end >= iX[j, 2]), logical(1)))
}
includes <- function(eX, eY) {
  iY <- introns(eY)
  if (nrow(eX) < 3 || !nrow(iY)) return(FALSE)
  int <- eX[2:(nrow(eX) - 1), , drop = FALSE]
  k <- which(int$start >= min(eY$start) & int$end <= max(eY$end))
  any(vapply(k, function(j) !any(overlaps(eY$start, eY$end, int$start[j], int$end[j])) &&
               any(iY[, 1] <= int$start[j] & iY[, 2] >= int$end[j]), logical(1)))
}
alt_splice_site <- function(a, b) {
  ia <- introns(a); ib <- introns(b)
  if (!nrow(ia) || !nrow(ib)) return(FALSE)
  for (j in seq_len(nrow(ia))) for (k in which(overlaps(ib[, 1], ib[, 2], ia[j, 1], ia[j, 2]))) {
    if (ia[j, 2] == ib[k, 2] && ia[j, 1] != ib[k, 1] && overlaps(a$start[j], a$end[j], b$start[k], b$end[k])) return(TRUE)
    if (ia[j, 1] == ib[k, 1] && ia[j, 2] != ib[k, 2] && overlaps(a$start[j + 1], a$end[j + 1], b$start[k + 1], b$end[k + 1])) return(TRUE)
  }
  FALSE
}
# x could be a truncated copy of y (SQANTI-ISM-like, judged against the sister): x lies inside y's span (+/- END_TOL) and its introns
# are a contiguous run of y's introns, with fewer introns than y. A mono-exonic x inside y's span also counts.
subchain <- function(x, y) {
  ix <- introns(x); iy <- introns(y)
  if (min(x$start) < min(y$start) - END_TOL || max(x$end) > max(y$end) + END_TOL) return(FALSE)
  if (!nrow(ix)) return(TRUE)
  k <- match(paste(ix[, 1], ix[, 2]), paste(iy[, 1], iy[, 2]))
  !anyNA(k) && all(diff(k) == 1) && nrow(ix) < nrow(iy)
}
classify <- function(A, B) {
  a <- ex_list[[A]]; b <- ex_list[[B]]
  if (is.null(a) || is.null(b)) return(tibble(same_locus = NA))
  same <- identical(strand_of[[A]], strand_of[[B]]) && identical(chr_of[[A]], chr_of[[B]])
  if (!same) return(tibble(same_locus = FALSE))
  plus <- strand_of[[A]] == "+"
  fa <- if (plus) a[1, ] else a[nrow(a), ]; fb <- if (plus) b[1, ] else b[nrow(b), ]
  la <- if (plus) a[nrow(a), ] else a[1, ]; lb <- if (plus) b[nrow(b), ] else b[1, ]
  tss_a <- if (plus) fa$start else fa$end; tss_b <- if (plus) fb$start else fb$end
  tes_a <- if (plus) la$end else la$start; tes_b <- if (plus) lb$end else lb$start
  ia <- introns(a); ib <- introns(b)
  tibble(same_locus = TRUE,
         diff_5prime = !overlaps(fa$start, fa$end, fb$start, fb$end) || abs(tss_a - tss_b) > END_TOL,
         alt_first_exon = !overlaps(fa$start, fa$end, fb$start, fb$end), tss_distance_nt = abs(tss_a - tss_b),
         diff_3prime = !overlaps(la$start, la$end, lb$start, lb$end) || abs(tes_a - tes_b) > END_TOL,
         alt_last_exon = !overlaps(la$start, la$end, lb$start, lb$end), tes_distance_nt = abs(tes_a - tes_b),
         A_includes_exon = includes(a, b), B_includes_exon = includes(b, a),
         A_retains_intron = retains(ib, a), B_retains_intron = retains(ia, b),
         alt_splice_site = alt_splice_site(a, b),
         same_intron_chain = nrow(ia) == nrow(ib) && (nrow(ia) == 0 || all(ia == ib)),
         A_could_be_fragment_of_B = subchain(a, b), B_could_be_fragment_of_A = subchain(b, a))
}
st <- bind_rows(lapply(seq_len(nrow(sel)), function(i) classify(gtf_id(sel$transcript_id_A[i]), gtf_id(sel$transcript_id_B[i])))) |>
  mutate(skipped_exon = A_includes_exon | B_includes_exon, retained_intron = A_retains_intron | B_retains_intron,
         only_ends_differ = same_intron_chain & (diff_5prime | diff_3prime))
EV <- c(diff_5prime = "5' start", diff_3prime = "3' end", skipped_exon = "skipped exon", retained_intron = "retained intron",
        alt_splice_site = "alt splice site")
st$structure_summary <- apply(as.matrix(st[names(EV)]), 1, function(v) { k <- which(v %in% TRUE); if (length(k)) paste(EV[k], collapse = "; ") else NA_character_ })
st$structure_summary[st$same_locus %in% FALSE] <- "different locus/strand"
sel <- bind_cols(sel, st)
lenA <- iso$transcript_length[match(sel$transcript_id_A, iso$transcript_id)]; lenB <- iso$transcript_length[match(sel$transcript_id_B, iso$transcript_id)]
sel <- sel |> mutate(length_ratio_short_long = round(pmin(lenA, lenB) / pmax(lenA, lenB), 3),
                     possible_fragment = A_could_be_fragment_of_B %in% TRUE | B_could_be_fragment_of_A %in% TRUE,
                     fragment_sister = case_when(A_could_be_fragment_of_B %in% TRUE ~ "A", B_could_be_fragment_of_A %in% TRUE ~ "B", TRUE ~ NA_character_))
cat(sprintf("Pairs on different strands/chromosomes: %d (kept, flagged same_locus = FALSE)\n", sum(sel$same_locus %in% FALSE)))

# ── Pfam differences (tappAS; ~40%% of Pfam differences are annotation gaps - check the sequence, script 35) ──
pf_set <- function(s) if (is.na(s) || s == "") character(0) else strsplit(s, ";")[[1]]
pfA <- iso$pfam_names[match(sel$transcript_id_A, iso$transcript_id)]; pfB <- iso$pfam_names[match(sel$transcript_id_B, iso$transcript_id)]
annA <- iso$tappas_annotated[match(sel$transcript_id_A, iso$transcript_id)]; annB <- iso$tappas_annotated[match(sel$transcript_id_B, iso$transcript_id)]
sel <- sel |> mutate(
  pfam_only_in_A = ifelse(annA & annB, mapply(function(x, y) paste(unique(setdiff(pf_set(x), pf_set(y))), collapse = ";"), pfA, pfB), NA),
  pfam_only_in_B = ifelse(annA & annB, mapply(function(x, y) paste(unique(setdiff(pf_set(y), pf_set(x))), collapse = ";"), pfA, pfB), NA),
  pfam_differs = ifelse(annA & annB, pfam_only_in_A != "" | pfam_only_in_B != "", NA))

# ── each sister's isoform info, side by side ─────────────────────────────────────────────
SIDE <- c("is_novel", "is_appris_principal", "structural_category", "transcript_length", "n_exons", "utr5_length", "utr3_length",
          "sq_productive", "sq_orf_aa", "fa_productive", "fa_orf_aa", "fa_nmd", "tappas_status", "pfam_names", "n_tm", "n_signal", "n_disorder",
          "has_pas", "utr3_motifs", "mean_fitted_count", "max_fitted_count", "fitted_log2fc_max_min", "pct_detecting", "dominant_cell_type",
          "expr_rank_in_gene", "usage_start", "usage_end", "usage_change", "lineage_tau", "module_label")
side <- function(tx, lin, s) { x <- iso[match(paste(lin, tx), paste(iso$lineage, iso$transcript_id)), SIDE]; names(x) <- paste0(SIDE, "_", s); x }
SA <- side(sel$transcript_id_A, sel$lineage, "A"); SB <- side(sel$transcript_id_B, sel$lineage, "B")
stopifnot(!anyNA(SA$module_label_A), !anyNA(SB$module_label_B))

pairs_out <- bind_cols(sel, SA, SB) |> mutate(old_tier = substr(tier, 1, 1)) |>
  dplyr::select(
    lineage, gene_symbol, parent_gene_biotype, transcript_id_A, transcript_id_B,
    # selection
    divergent_core, old_tier, curve_r, fc_divergence_max, fc_divergence_mean, divergence_window_start, divergence_window_end,
    pair_mean_count, lower_sister_max_count, log2fc_start_end_A, log2fc_start_end_B,
    # modules
    module_A, module_B, trend_class_A, trend_class_B, label_relationship, module_centre_r, adjacent_modules, module_label_A, module_label_B,
    # protein
    orf_outcome_sqanti, orf_outcome_first_aug, protein_change_sqanti, protein_change_first_aug, aa_length_diff_sqanti, aa_length_diff_first_aug,
    pfam_differs, pfam_only_in_A, pfam_only_in_B,
    # structure
    structure_summary, possible_fragment, fragment_sister, length_ratio_short_long, same_locus, diff_5prime, alt_first_exon, tss_distance_nt, diff_3prime, alt_last_exon, tes_distance_nt,
    skipped_exon, A_includes_exon, B_includes_exon, retained_intron, A_retains_intron, B_retains_intron, alt_splice_site, same_intron_chain, only_ends_differ,
    # sister A
    iso_class_A, is_ensembl_canonical_A, transcript_biotype_A, coding_class_A, predicted_NMD_sqanti_A, peak_position_A, trough_position_A,
    amplitude_log2fc_A, association_FDR_A, all_of(paste0(setdiff(SIDE, "module_label"), "_A")),
    # sister B
    iso_class_B, is_ensembl_canonical_B, transcript_biotype_B, coding_class_B, predicted_NMD_sqanti_B, peak_position_B, trough_position_B,
    amplitude_log2fc_B, association_FDR_B, all_of(paste0(setdiff(SIDE, "module_label"), "_B"))) |>
  arrange(match(lineage, LINEAGES), desc(fc_divergence_max))

# ── isoform list ─────────────────────────────────────────────────────────────────────────
long <- bind_rows(
  pairs_out |> transmute(lineage, transcript_id = transcript_id_A, partner = transcript_id_B, partner_module = module_B, fc_divergence_max, divergent_core, label_relationship),
  pairs_out |> transmute(lineage, transcript_id = transcript_id_B, partner = transcript_id_A, partner_module = module_A, fc_divergence_max, divergent_core, label_relationship))
iso_set <- long |> group_by(lineage, transcript_id) |> arrange(desc(fc_divergence_max), .by_group = TRUE) |>
  summarise(n_divergent_partners = n(), in_core_pair = any(divergent_core),
            divergent_partners = paste(partner, collapse = ";"), divergent_partner_modules = paste(sort(unique(partner_module)), collapse = ";"),
            most_divergent_partner = first(partner), most_divergent_fc_divergence_max = first(fc_divergence_max),
            label_relationships = paste(sort(unique(label_relationship)), collapse = ";"), .groups = "drop")
iso_out <- iso |> inner_join(iso_set, by = c("lineage", "transcript_id")) |>
  relocate(n_divergent_partners, in_core_pair, most_divergent_partner, most_divergent_fc_divergence_max, divergent_partners,
           divergent_partner_modules, label_relationships, .after = transcript_id) |>
  arrange(match(lineage, LINEAGES), gene_symbol, module)

# ── gene list ────────────────────────────────────────────────────────────────────────────
lin_div <- pairs_out |> distinct(gene_symbol, lineage) |> group_by(gene_symbol) |>
  summarise(n_lineages_divergent = n(), lineages_divergent = paste(LINEAGES[LINEAGES %in% lineage], collapse = ";"), .groups = "drop")
genes_out <- pairs_out |> group_by(lineage, gene_symbol) |> arrange(desc(fc_divergence_max), .by_group = TRUE) |>
  summarise(parent_gene_biotype = first(parent_gene_biotype), n_divergent_pairs = n(), any_core = any(divergent_core),
            n_isoforms_in_set = n_distinct(c(transcript_id_A, transcript_id_B)),
            modules_in_set = paste(sort(unique(c(module_A, module_B))), collapse = ";"),
            label_relationships = paste(sort(unique(label_relationship)), collapse = ";"),
            any_opposite_up_down = any(label_relationship == "opposite: up vs down"),
            pct_pairs_orf_changes_sqanti = round(100 * mean(orf_outcome_sqanti %in% c("Different protein", "ORF lost in one")), 1),
            rep_A = first(transcript_id_A), rep_B = first(transcript_id_B), rep_modules = paste(first(module_A), first(module_B), sep = " | "),
            rep_trends = paste(first(trend_class_A), first(trend_class_B), sep = " | "), rep_curve_r = first(curve_r),
            rep_fc_divergence_max = first(fc_divergence_max), rep_iso_classes = paste(first(iso_class_A), first(iso_class_B), sep = " | "),
            rep_protein_change_sqanti = first(protein_change_sqanti), rep_protein_change_first_aug = first(protein_change_first_aug),
            rep_structure = first(structure_summary), rep_possible_fragment = first(possible_fragment), .groups = "drop") |>
  left_join(iso |> distinct(lineage, gene_symbol, n_member_isoforms_in_lineage, n_gene_modules), by = c("lineage", "gene_symbol")) |>
  left_join(lin_div, by = "gene_symbol") |>
  arrange(match(lineage, LINEAGES), desc(rep_fc_divergence_max))

summ <- pairs_out |> group_by(lineage) |>
  summarise(pairs = n(), core_pairs = sum(divergent_core), genes = n_distinct(gene_symbol), core_genes = n_distinct(gene_symbol[divergent_core]),
            isoforms = n_distinct(c(transcript_id_A, transcript_id_B)),
            pct_adjacent_modules = round(100 * mean(adjacent_modules), 1), pct_opposite_up_down = round(100 * mean(label_relationship == "opposite: up vs down"), 1),
            pct_possible_fragment = round(100 * mean(possible_fragment), 1),
            pct_orf_changes_sqanti = round(100 * mean(orf_outcome_sqanti %in% c("Different protein", "ORF lost in one")), 1),
            pct_orf_changes_first_aug = round(100 * mean(orf_outcome_first_aug %in% c("Different protein", "ORF lost in one")), 1),
            pct_both_sisters_protein_coding_gene = round(100 * mean(parent_gene_biotype %in% "Protein coding"), 1), .groups = "drop") |>
  arrange(match(lineage, LINEAGES))
all_row <- tibble(lineage = "All (unique)", pairs = n_distinct(paste(pmin(pairs_out$transcript_id_A, pairs_out$transcript_id_B), pmax(pairs_out$transcript_id_A, pairs_out$transcript_id_B))),
                  core_pairs = n_distinct(with(pairs_out[pairs_out$divergent_core, ], paste(pmin(transcript_id_A, transcript_id_B), pmax(transcript_id_A, transcript_id_B)))),
                  genes = n_distinct(pairs_out$gene_symbol), core_genes = n_distinct(pairs_out$gene_symbol[pairs_out$divergent_core]),
                  isoforms = n_distinct(c(pairs_out$transcript_id_A, pairs_out$transcript_id_B)))
summ <- bind_rows(summ, all_row)

write_csv(pairs_out, file.path(OUT, "42a_divergent_sister_pairs.csv"))
write_csv(iso_out, file.path(OUT, "42b_divergent_sister_isoforms.csv"))
write_csv(genes_out, file.path(OUT, "42c_divergent_sister_genes.csv"))
write_csv(summ, file.path(OUT, "42d_summary_counts.csv"))

options(width = 220)
cat("\n== Summary ==\n"); print(as.data.frame(summ))
cat("\n== Label relationship of selected pairs (% per lineage) ==\n")
print(as.data.frame(pairs_out |> count(lineage, label_relationship) |> group_by(lineage) |> mutate(pct = round(100 * n / sum(n), 1)) |> ungroup() |>
                      dplyr::select(-n) |> pivot_wider(names_from = lineage, values_from = pct)))
cat("\n== Protein change (SQANTI rule / first AUG), % of pairs ==\n")
print(as.data.frame(pairs_out |> count(protein_change_sqanti) |> mutate(pct = round(100 * n / sum(n), 1))))
print(as.data.frame(pairs_out |> count(protein_change_first_aug) |> mutate(pct = round(100 * n / sum(n), 1))))
cat("\n== Structural differences, % of same-locus pairs ==\n")
print(round(100 * colMeans(as.matrix(pairs_out |> filter(same_locus %in% TRUE) |>
  dplyr::select(diff_5prime, alt_first_exon, diff_3prime, alt_last_exon, skipped_exon, retained_intron, alt_splice_site, only_ends_differ))), 1))
cat("\n== Possible fragment pairs vs protein outcome (SQANTI), all lineages ==\n")
print(as.data.frame(pairs_out |> count(possible_fragment, orf_outcome_sqanti) |> group_by(possible_fragment) |> mutate(pct = round(100 * n / sum(n), 1)) |> ungroup()))
cat(sprintf("\nRows: pairs %d, isoforms %d, genes %d; pair table has %d columns\n", nrow(pairs_out), nrow(iso_out), nrow(genes_out), ncol(pairs_out)))
cat("\nTop 15 pairs by fc_divergence_max (all lineages):\n")
print(as.data.frame(pairs_out |> arrange(desc(fc_divergence_max)) |> head(15) |>
  transmute(lineage, gene_symbol, module_A, module_B, r = curve_r, div = fc_divergence_max, lower = lower_sister_max_count, protein_change_sqanti, structure_summary, frag = possible_fragment, len_ratio = length_ratio_short_long)))
cat("\nWrote divergent_set/42a-42d\n")
