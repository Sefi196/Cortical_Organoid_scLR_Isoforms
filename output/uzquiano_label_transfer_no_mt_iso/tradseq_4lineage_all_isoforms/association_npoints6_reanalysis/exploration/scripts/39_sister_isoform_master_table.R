# 39 - Master tables for sister-isoform follow-up work.
#   Sister isoforms = isoforms of one gene that sit in DIFFERENT temporal modules of the same lineage (definition and
#   the isoform / pair sets are exactly those of 08: 01_isoforms_with_sister_in_other_module.csv and
#   02_cross_module_sister_pairs.csv). This script only gathers annotation that was scattered over many tables, so later
#   analyses can start from one place. Nothing is refitted and no module is reassigned.
#   Writes (exploration/sister_isoforms/):
#     39a_sister_isoforms_master.csv   one row per isoform x lineage: isoform annotation, ORF under both rules, tappAS
#                                      features, expression/usage in the lineage, its module's type, its sister context
#     39b_module_annotation.csv        one row per module (26): trend, timing, peak cell type, GO themes, equal-depth shape,
#                                      how many of its isoforms have sisters and where those sisters sit
#     39c_sister_pairs_master.csv      one row per cross-module sister pair x lineage (02 + early/late orientation,
#                                      ORF outcome under both rules, both modules' types)
#     39d_sister_isoform_proteins.csv  per transcript: SQANTI-ORF and first-AUG protein sequences (reused by 39a/39c)
#     39_column_dictionary.csv         what every column of 39a-39c means
#   ORF rules (as in scripts 12/31/38): SQANTI longest ORF (CDS = transcript minus SQANTI UTRs, translated) and the first
#   AUG with >= 50 codons, NMD when its stop is > 50 nt upstream of the last exon-exon junction.
#   The first-AUG pass is the slow step (~10-20 min); 39d is its cache. REBUILD_ORF=1 forces it to rerun.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(Biostrings); library(data.table) })
ROOT <- "."
TS <- file.path(ROOT, "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms")
RE <- file.path(TS, "association_npoints6_reanalysis"); EX <- file.path(RE, "exploration")
OUT <- file.path(EX, "sister_isoforms"); HT <- file.path(RE, "herring_style_lineage_specific_isoform_trends/tables")
LINEAGES <- c("CFuPN", "CPN", "Astroglia", "GlialPrec")
MIN_CODONS <- 50
EPS <- 0.01           # pseudocount (fitted counts/cell, ~3rd percentile of all fitted values) for log2 ratios / fold changes
broad <-function(tc) case_when(grepl("up$", tc) & tc != "transient up" ~ "increasing",
                                 grepl("down$", tc) & tc != "transient down" ~ "decreasing", TRUE ~ tc)

iso01 <- read_csv(file.path(OUT, "01_isoforms_with_sister_in_other_module.csv"), show_col_types = FALSE)
pairs02 <- read_csv(file.path(OUT, "02_cross_module_sister_pairs.csv"), show_col_types = FALSE)
m <- read_csv(file.path(HT, "02_lineage_module_membership.csv"), show_col_types = FALSE)
feat <- read_csv(file.path(ROOT, "analysis/figures/fig3/marker_isoform_features/tables/marker_isoform_predicted_features.csv"), show_col_types = FALSE) |>
  distinct(transcript_id, .keep_all = TRUE)
canon <- read_csv(file.path(ROOT, "output/marker_analysis_ensembl_canonical/isoform_df_ensembl_canonical.csv"), show_col_types = FALSE) |>
  distinct(feature, .keep_all = TRUE) |> dplyr::select(transcript_id = feature, biotype_group, transcript_appris, is_appris_principal)
tx_ids <- unique(iso01$transcript_id)
stopifnot(all(pairs02$transcript_id_A %in% tx_ids), all(pairs02$transcript_id_B %in% tx_ids))
cat(sprintf("Sister set (from 01): %d isoform x lineage rows, %d unique transcripts, %d unique genes; %d pairs (02)\n",
            nrow(iso01), length(tx_ids), n_distinct(iso01$gene_symbol), nrow(pairs02)))

# ── 1. proteins under both ORF rules (cached in 39d) ─────────────────────────────────────
PROT <- file.path(OUT, "39d_sister_isoform_proteins.csv")
if (Sys.getenv("REBUILD_ORF") != "1" && file.exists(PROT) && all(tx_ids %in% read_csv(PROT, show_col_types = FALSE, col_select = "transcript_id")$transcript_id)) {
  cat("ORF calls: reusing 39d (REBUILD_ORF=1 to recompute)\n")
  orf <- read_csv(PROT, show_col_types = FALSE)
} else {
  t0 <- Sys.time()
  tx <- feat |> filter(transcript_id %in% tx_ids) |>
    transmute(transcript_id, gtf_id = gtf_transcript_id, coding = coding_class %in% c("Predicted coding", "Predicted NMD"),
              nmd = coding_class %in% "Predicted NMD" | predicted_NMD_sqanti %in% TRUE, utr_orf_eligible, utr5_length, utr3_length, transcript_length)
  seqs <- readDNAStringSet(file.path(ROOT, "analysis/figures/fig3/rbp_motif_screen/fasta/all_tested_transcripts.fa"))
  tx$in_fasta <- tx$gtf_id %in% names(seqs)
  cat(sprintf("ORF calls: %d transcripts with features, %d with a sequence\n", nrow(tx), sum(tx$in_fasta)))
  # SQANTI longest ORF
  cand <- tx |> filter(in_fasta, coding, utr_orf_eligible %in% TRUE); s <- seqs[cand$gtf_id]; stopifnot(all(width(s) == cand$transcript_length))
  cds <- subseq(s, start = cand$utr5_length + 1, end = width(s) - cand$utr3_length); ok <- width(cds) %% 3 == 0 & width(cds) >= 30
  aa <- rep(NA_character_, nrow(cand)); aa[ok] <- sub("\\*$", "", as.character(suppressWarnings(translate(cds[ok], if.fuzzy.codon = "solve"))))
  aa[grepl("\\*", aa)] <- NA
  tx <- tx |> left_join(tibble(transcript_id = cand$transcript_id, sq_protein = aa), by = "transcript_id")
  # translation self-check (memory: extractTranscriptSeqs exon order) - productive SQANTI proteins should start with M
  pm <- mean(startsWith(na.omit(tx$sq_protein), "M")); cat(sprintf("SQANTI proteins starting with M: %.1f%%\n", 100 * pm)); stopifnot(pm > 0.97)
  # first AUG >= 50 codons, per reading frame (script 38)
  gtf <- fread(cmd = sprintf("awk -F'\\t' '$3==\"exon\"' %s", file.path(ROOT, "data/ref_files/isoform_annotated.gtf")), sep = "\t", header = FALSE,
               select = c(4, 5, 7, 9), col.names = c("start", "end", "strand", "attr"))
  gtf[, gtf_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]
  lj <- gtf[gtf_id %in% tx$gtf_id, { o <- if (strand[1] == "+") order(start) else order(-start); w <- (end - start + 1)[o]
    .(last_junction = if (.N > 1) sum(w[-.N]) else NA_real_) }, by = gtf_id]
  first_aug <- function(x) {
    L <- length(x); best <- list(start = NA_integer_, stop_end = NA_integer_, protein = NA_character_)
    fr <- lapply(0:2, function(f) { n <- 3 * floor((L - f) / 3); if (n < 3) return(NULL)
      p <- as.character(translate(subseq(x, f + 1, f + n), if.fuzzy.codon = "solve")); list(p = p, stops = gregexpr("\\*", p)[[1]]) })
    atg <- start(matchPattern("ATG", x))
    for (a in atg) {
      f <- (a - 1) %% 3; F <- fr[[f + 1]]; if (is.null(F)) next
      i <- (a - 1 - f) / 3 + 1; st <- F$stops[F$stops > i][1]
      if (is.na(st) || st < 0) next                                    # no stop downstream: runs off the end
      if (st - i >= MIN_CODONS) return(list(start = a, stop_end = f + 3 * st, protein = substr(F$p, i, st - 1)))
    }
    best
  }
  fa <- lapply(seq_len(nrow(tx)), function(k) if (tx$in_fasta[k]) first_aug(seqs[[tx$gtf_id[k]]]) else list(start = NA, stop_end = NA, protein = NA_character_))
  orf <- tx |> left_join(as_tibble(lj), by = "gtf_id") |>
    mutate(fa_start = vapply(fa, function(z) as.numeric(z$start), 0), fa_stop_end = vapply(fa, function(z) as.numeric(z$stop_end), 0),
           fa_protein = vapply(fa, function(z) as.character(z$protein), ""),
           fa_nmd = !is.na(fa_stop_end) & !is.na(last_junction) & (last_junction - fa_stop_end) > 50) |>
    transmute(transcript_id, gtf_transcript_id = gtf_id, in_fasta, last_junction, sq_protein, fa_start, fa_stop_end, fa_nmd, fa_protein)
  write_csv(orf, PROT)
  cat(sprintf("ORF calls done in %.1f min -> 39d\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
orf <- orf |> left_join(feat |> dplyr::select(transcript_id, coding_class, predicted_NMD_sqanti), by = "transcript_id") |>
  mutate(sq_coding = coding_class %in% c("Predicted coding", "Predicted NMD"),
         sq_nmd = coding_class %in% "Predicted NMD" | predicted_NMD_sqanti %in% TRUE,
         sq_productive = case_when(!in_fasta ~ NA, sq_coding & !sq_nmd & is.na(sq_protein) ~ NA,   # coding but CDS not resolvable
                                   TRUE ~ sq_coding & !sq_nmd),
         fa_productive = ifelse(in_fasta, !is.na(fa_protein) & !fa_nmd, NA),
         sq_orf_aa = nchar(sq_protein), fa_orf_aa = nchar(fa_protein),
         orf_rules_agree = case_when(is.na(sq_productive) | is.na(fa_productive) ~ NA,
                                     !sq_productive & !fa_productive ~ TRUE,
                                     sq_productive & fa_productive ~ sq_protein == fa_protein, TRUE ~ FALSE))
cat(sprintf("Productive ORF: SQANTI %.1f%%, first AUG %.1f%%; rules give the same protein / same call in %.1f%%\n",
            100 * mean(orf$sq_productive, na.rm = TRUE), 100 * mean(orf$fa_productive, na.rm = TRUE), 100 * mean(orf$orf_rules_agree, na.rm = TRUE)))

# ── 2. tappAS / IsoAnnotLite features (script 29 parse) ──────────────────────────────────
IA <- file.path(EX, "g04_modules/isoannotlite")
tap <- read_csv(file.path(EX, "g04_modules/29a_transcript_features.csv"), show_col_types = FALSE, col_types = cols(pfam = "c", utr3_motifs = "c", repeats = "c"))
tx_map <- fread(file.path(IA, "transcripts.tsv"), header = FALSE, col.names = c("tx", "gene", "transcript_id"))
pf <- fread(cmd = sprintf("awk -F'\\t' '$2==\"PFAM\" && $3==\"DOMAIN\"{print $9}' %s | sort -u", file.path(IA, "isoannotlite_modules.gff3")), header = FALSE, sep = "\t", col.names = "attr")
pf <- unique(pf[, .(id = sub("^ID=([^;]*);.*", "\\1", attr), name = sub(".*Name=([^;]*);.*", "\\1", attr))])
pf <- pf[!duplicated(id)]
pf_name <- function(s) vapply(strsplit(ifelse(is.na(s), "", s), ";"), function(v) paste(ifelse(v %in% pf$id, pf$name[match(v, pf$id)], v), collapse = ";"), "")
# 29a lists every transcript present in the GFF; the ones IsoAnnotLite could not annotate carry zero counts there.
# Its not-annotated lists (keyed by GTF ID) give the real status; their feature columns are set to NA, not 0.
not_annot <- bind_rows(
  tibble(tx = readLines(file.path(IA, "file_reference_gene_not_annot.txt")), tappas_status = "gene not in tappAS reference"),
  tibble(tx = readLines(file.path(IA, "file_reference_transcript_not_annot.txt")), tappas_status = "reference transcript has no annotation"),
  tibble(tx = readLines(file.path(IA, "file_trans_not_annot_by_PF.txt")), tappas_status = "not transferred by position"),
  tibble(tx = readLines(file.path(IA, "file_novel_not_annot_by_by_PF.txt")), tappas_status = "not transferred by position")) |>
  filter(tx != "") |> distinct(tx, .keep_all = TRUE)
TAP_FEATS <- c("tappas_has_protein", "pfam_ids", "pfam_names", "n_disorder", "n_tm", "n_signal", "n_coiled", "n_binding", "n_active", "n_ptm",
               "n_uorf", "utr3_motifs", "has_pas", "repeats", "tappas_nmd")
tap <- tap |> inner_join(as_tibble(tx_map) |> dplyr::select(tx, transcript_id), by = "tx") |> left_join(not_annot, by = "tx") |>
  transmute(transcript_id, tappas_status = coalesce(tappas_status, "annotated"), tappas_annotated = tappas_status == "annotated",
            tappas_has_protein = has_protein > 0,
            pfam_ids = coalesce(pfam, ""), pfam_names = pf_name(pfam), n_disorder, n_tm, n_signal, n_coiled, n_binding, n_active, n_ptm,
            n_uorf, utr3_motifs = coalesce(utr3_motifs, ""), has_pas, repeats = coalesce(repeats, ""), tappas_nmd = n_nmd > 0) |>
  mutate(across(all_of(TAP_FEATS), ~ ifelse(tappas_annotated, .x, NA)))
cat(sprintf("tappAS features: %.1f%% of sister transcripts present in the GFF, %.1f%% annotated\n",
            100 * mean(tx_ids %in% tap$transcript_id), 100 * mean(tx_ids %in% tap$transcript_id[tap$tappas_annotated])))
print(table(tap$tappas_status[tap$transcript_id %in% tx_ids]))

# ── 3. per-isoform usage within its gene, from the fitted curves ─────────────────────────
curves <- readRDS(file.path(RE, "checkpoints/joint_scaled_curves_100points.rds"))$log1p_curves
mm <- m |> filter(!is.na(module)) |> dplyr::select(pair_id, lineage, transcript_id, gene_symbol)
cnt <- expm1(curves[mm$pair_id, , drop = FALSE])
gene_key <- paste(mm$lineage, mm$gene_symbol)
gene_tot <- rowsum(cnt, gene_key)[gene_key, , drop = FALSE]                  # sum over the gene's member isoforms in this lineage
share <- ifelse(gene_tot > 0, cnt / gene_tot, NA)
gc <- seq(0, 1, length.out = ncol(share)); gc <- gc - mean(gc)
usage <- tibble(lineage = mm$lineage, transcript_id = mm$transcript_id,
                usage_start = rowMeans(share[, 1:10], na.rm = TRUE), usage_end = rowMeans(share[, 91:100], na.rm = TRUE),
                usage_slope = as.vector((ifelse(is.na(share), 0, share) - rowMeans(share, na.rm = TRUE)) %*% gc) / sum(gc^2),
                # magnitude on the count scale. amplitude_log2fc (table 02) is log2((1 + max) / (1 + min)); with fitted values of
                # ~0.15 counts/cell the +1 compresses it (0.05 -> 0.36 counts/cell = 7x, but amplitude_log2fc 0.37)
                mean_fitted_count = rowMeans(cnt), max_fitted_count = apply(cnt, 1, max),
                fitted_log2fc_max_min = log2((apply(cnt, 1, max) + EPS) / (apply(cnt, 1, min) + EPS))) |>
  mutate(usage_change = usage_end - usage_start)

# ── 4. module (cluster) annotation ───────────────────────────────────────────────────────
msum <- read_csv(file.path(HT, "03_lineage_module_summary.csv"), show_col_types = FALSE)
ct <- read_csv(file.path(HT, "06_module_lineage_compatible_cell_type_expression.csv"), show_col_types = FALSE) |>
  group_by(module) |> arrange(desc(module_expression_fraction), .by_group = TRUE) |>
  summarise(peak_cell_type = first(cell_type), peak_cell_type_fraction = round(first(module_expression_fraction), 3),
            top3_cell_types = paste(sprintf("%s %.0f%%", head(cell_type, 3), 100 * head(module_expression_fraction, 3)), collapse = "; "), .groups = "drop")
go_sel <- read_csv(file.path(HT, "09_functional_enrichment_selected_terms.csv"), show_col_types = FALSE) |>
  arrange(p.adjust) |> group_by(module) |> summarise(go_selected_terms = paste(Description, collapse = "; "), .groups = "drop")
go_all <- read_csv(file.path(HT, "08_functional_enrichment_all_terms.csv"), show_col_types = FALSE) |> filter(source == "BP")
go_top <- go_all |> filter(p.adjust < 0.05) |> arrange(p.adjust) |> group_by(module) |>
  summarise(n_go_bp_fdr05 = n(), go_top3_bp = paste(sprintf("%s (FDR %.0e)", head(Description, 3), head(p.adjust, 3)), collapse = "; "), .groups = "drop")
depth <- read_csv(file.path(EX, "g04_modules/23b_module_shape_original_vs_equal_depth.csv"), show_col_types = FALSE) |>
  dplyr::select(module, version, shape) |> pivot_wider(names_from = version, values_from = shape) |>
  transmute(module, shape_original_depth = `original depth`, shape_equal_depth = `equal depth`,
            shape_changes_at_equal_depth = shape_original_depth != shape_equal_depth)
# where each module's sisters sit
long_pairs <- bind_rows(pairs02 |> transmute(lineage, gene_symbol, module = module_A, tx = transcript_id_A, other = module_B, tier),
                        pairs02 |> transmute(lineage, gene_symbol, module = module_B, tx = transcript_id_B, other = module_A, tier))
sis_mod <- long_pairs |> group_by(module) |>
  summarise(n_sister_isoforms = n_distinct(tx), n_split_genes = n_distinct(gene_symbol), n_cross_module_pairs = n(),
            n_tier_AB_pairs = sum(!startsWith(tier, "C")), .groups = "drop") |>
  left_join(long_pairs |> count(module, other) |> group_by(module) |> arrange(desc(n), .by_group = TRUE) |>
              summarise(top_partner_modules = paste(sprintf("%s (%d)", head(other, 3), head(n, 3)), collapse = "; "), .groups = "drop"), by = "module")
modules <- msum |> transmute(lineage, module, module_number, trend_class, broad_trend = broad(trend_class), n_isoforms, n_annotated_genes,
                             fraction_of_lineage_hits = round(fraction_of_lineage_hits, 3),
                             centre_peak_relative_pseudotime = round(centre_peak_relative_pseudotime, 3),
                             centre_expression_timing = round(centre_expression_timing, 3), centre_net_change = round(centre_net_change, 3),
                             median_lineage_tau, fraction_novel_isoforms = round(fraction_novel_isoforms, 3),
                             median_utr5_length, median_cds_length, median_utr3_length) |>
  left_join(ct, by = "module") |> left_join(go_sel, by = "module") |> left_join(go_top, by = "module") |>
  left_join(depth, by = "module") |> left_join(sis_mod, by = "module") |>
  mutate(n_go_bp_fdr05 = coalesce(n_go_bp_fdr05, 0L),
         equal_depth_checked = !is.na(shape_equal_depth),
         fraction_isoforms_with_sister = round(n_sister_isoforms / n_isoforms, 3),
         go_label = coalesce(sub(";.*", "", go_selected_terms), sub(" \\(FDR.*", "", go_top3_bp), "no GO term"),
         module_label = sprintf("%s: %s, peak in %s, %s", module, trend_class, peak_cell_type, go_label)) |>
  arrange(match(lineage, LINEAGES), module_number)
stopifnot(nrow(modules) == 26, !anyNA(modules$peak_cell_type))

# ── 5. isoform master table (39a) ────────────────────────────────────────────────────────
dom_ct <- read_csv(file.path(HT, "05_isoform_dominant_lineage_compatible_cell_type.csv"), show_col_types = FALSE) |>
  dplyr::select(lineage, transcript_id, dominant_cell_type = dominant_lineage_compatible_cell_type)
gene_mods <- m |> filter(!is.na(module)) |> group_by(lineage, gene_symbol) |>
  summarise(gene_modules = paste(sort(unique(module)), collapse = ";"), .groups = "drop")
mcols <- modules |> dplyr::select(module, module_peak_rel_pseudotime = centre_peak_relative_pseudotime, module_peak_cell_type = peak_cell_type,
                                  module_go_label = go_label, module_shape_equal_depth = shape_equal_depth, module_label)
master <- iso01 |>
  left_join(m |> dplyr::select(lineage, transcript_id, is_novel, pct_detecting, distance_to_module_mean), by = c("lineage", "transcript_id")) |>
  left_join(feat |> dplyr::select(transcript_id, gtf_transcript_id, structure_class, transcript_length, n_exons = exons, utr5_length, utr3_length),
            by = "transcript_id") |>
  left_join(canon, by = "transcript_id") |>
  left_join(orf |> dplyr::select(transcript_id, sq_productive, sq_orf_aa, fa_productive, fa_orf_aa, fa_nmd, orf_rules_agree), by = "transcript_id") |>
  left_join(tap, by = "transcript_id") |>
  left_join(dom_ct, by = c("lineage", "transcript_id")) |>
  left_join(usage, by = c("lineage", "transcript_id")) |>
  left_join(gene_mods, by = c("lineage", "gene_symbol")) |>
  left_join(mcols, by = "module") |>
  group_by(lineage, gene_symbol) |> mutate(expr_rank_in_gene = rank(-mean_fitted_log1p, ties.method = "first")) |> ungroup() |>
  mutate(tappas_status = coalesce(tappas_status, "not in tappAS GFF"), tappas_annotated = coalesce(tappas_annotated, FALSE),
         across(c(usage_start, usage_end, usage_change, usage_slope, pct_detecting, distance_to_module_mean,
                  mean_fitted_count, max_fitted_count, fitted_log2fc_max_min), ~ round(.x, 4))) |>
  transmute(
    # identity
    lineage, gene_symbol, transcript_id, gtf_transcript_id, parent_gene_biotype,
    # isoform annotation
    iso_class, is_novel, is_ensembl_canonical, is_appris_principal, transcript_appris, transcript_biotype, biotype_group,
    structural_category, structure_class, transcript_length, n_exons, utr5_length, utr3_length,
    # ORF, both rules
    coding_class, orf_length_aa, predicted_NMD_sqanti, sq_productive, sq_orf_aa, fa_productive, fa_orf_aa, fa_nmd, orf_rules_agree,
    # tappAS features
    tappas_status, tappas_annotated, tappas_has_protein, pfam_ids, pfam_names, n_disorder, n_tm, n_signal, n_coiled, n_binding, n_active, n_ptm,
    n_uorf, utr3_motifs, has_pas, repeats, tappas_nmd,
    # expression and usage in this lineage
    mean_fitted_log1p, mean_fitted_count, max_fitted_count, fitted_log2fc_max_min, pct_detecting, dominant_cell_type,
    expr_rank_in_gene, dominant_member_in_gene,
    usage_start, usage_end, usage_change, usage_slope,
    # this isoform's module (cluster) and its type
    module, trend_class, broad_trend, peak_position, trough_position, amplitude_log2fc, association_FDR, lineage_tau, distance_to_module_mean,
    module_peak_rel_pseudotime, module_peak_cell_type, module_go_label, module_shape_equal_depth, module_label,
    # sister context
    n_isoforms_in_gene, n_member_isoforms_in_lineage, n_gene_modules, gene_modules, n_sisters_in_other_modules, other_modules,
    best_partner, best_partner_module, best_partner_trend, best_partner_iso_class, min_curve_r, best_pair_relationship, best_pair_tier,
    in_any_tier_A, n_lineages_split, lineages_split) |>
  arrange(match(lineage, LINEAGES), gene_symbol, module, expr_rank_in_gene)
stopifnot(nrow(master) == nrow(iso01), !anyDuplicated(master[c("lineage", "transcript_id")]), !anyNA(master$module_label))

# ── 6. pair master table (39c) ───────────────────────────────────────────────────────────
pid <- function(l, t) paste0(t, "___LINEAGE___", l)
cA <- expm1(curves[pid(pairs02$lineage, pairs02$transcript_id_A), , drop = FALSE]); cB <- expm1(curves[pid(pairs02$lineage, pairs02$transcript_id_B), , drop = FALSE])
tot <- cA + cB; shA <- ifelse(tot > 0, cA / tot, 0.5)
slopeA <- as.vector((shA - rowMeans(shA)) %*% gc) / sum(gc^2)
outcome <- function(pa, pb, qa, qb) case_when(is.na(pa) | is.na(pb) ~ NA_character_,
                                              pa & pb & qa == qb ~ "Same protein", pa & pb ~ "Different protein",
                                              pa | pb ~ "ORF lost in one", TRUE ~ "Neither codes")
OA <- orf[match(pairs02$transcript_id_A, orf$transcript_id), ]; OB <- orf[match(pairs02$transcript_id_B, orf$transcript_id), ]
mA <- mcols[match(pairs02$module_A, mcols$module), ]; mB <- mcols[match(pairs02$module_B, mcols$module), ]
pairs_master <- pairs02 |>
  mutate(late_favoured = ifelse(slopeA >= 0, "A", "B"), late_isoform = ifelse(slopeA >= 0, transcript_id_A, transcript_id_B),
         late_share_slope = round(abs(slopeA), 4),
         late_share_start = round(ifelse(slopeA >= 0, rowMeans(shA[, 1:10]), 1 - rowMeans(shA[, 1:10])), 4),
         late_share_end = round(ifelse(slopeA >= 0, rowMeans(shA[, 91:100]), 1 - rowMeans(shA[, 91:100])), 4),
         orf_outcome_sqanti = outcome(OA$sq_productive, OB$sq_productive, OA$sq_protein, OB$sq_protein),
         orf_outcome_first_aug = outcome(OA$fa_productive, OB$fa_productive, OA$fa_protein, OB$fa_protein),
         orf_changes_sqanti = orf_outcome_sqanti %in% c("Different protein", "ORF lost in one") & !is.na(orf_outcome_sqanti),
         orf_changes_first_aug = orf_outcome_first_aug %in% c("Different protein", "ORF lost in one") & !is.na(orf_outcome_first_aug),
         module_peak_cell_type_A = mA$module_peak_cell_type, module_go_label_A = mA$module_go_label, module_shape_equal_depth_A = mA$module_shape_equal_depth,
         module_peak_cell_type_B = mB$module_peak_cell_type, module_go_label_B = mB$module_go_label, module_shape_equal_depth_B = mB$module_shape_equal_depth) |>
  mutate(orf_changes_sqanti = ifelse(is.na(orf_outcome_sqanti), NA, orf_changes_sqanti),
         orf_changes_first_aug = ifelse(is.na(orf_outcome_first_aug), NA, orf_changes_first_aug))
stopifnot(nrow(pairs_master) == nrow(pairs02))

# how different are the two trajectories? Each sister's log2 fold change along the lineage, relative to its own lineage
# average, and the gap between the two: D(t) = log2(A(t) / B(t)) - its mean (fitted counts/cell + EPS). Symmetric, no
# switch or orientation assumed; a pair with the same shape scores 0 whatever its expression levels.
#   fc_divergence_max   range of log2(A/B) = the largest difference in fold change between the two over any stretch
#                       t1 -> t2 of the lineage (2 = over some stretch one isoform changes 4x more than the other)
#   fc_divergence_mean  mean |D(t)| over the 100 points = the typical gap along the whole lineage
grid <- seq(0, 1, length.out = ncol(cA))
div_eff <- function(eps) {
  lr <- log2((cA + eps) / (cB + eps)); D <- lr - rowMeans(lr)
  tibble(max = apply(lr, 1, max) - apply(lr, 1, min), mean = rowMeans(abs(D)),
         pos_lo = grid[max.col(-lr, ties.method = "first")], pos_hi = grid[max.col(lr, ties.method = "first")])
}
dv <- div_eff(EPS)
lfc_se <- function(x) log2((rowMeans(x[, 91:100]) + EPS) / (rowMeans(x[, 1:10]) + EPS))   # own start -> end log2 FC
pairs_master <- pairs_master |>
  mutate(log2fc_start_end_A = round(lfc_se(cA), 3), log2fc_start_end_B = round(lfc_se(cB), 3),
         fc_divergence_max = round(dv$max, 3), fc_divergence_mean = round(dv$mean, 3),
         divergence_window_start = round(pmin(dv$pos_lo, dv$pos_hi), 3), divergence_window_end = round(pmax(dv$pos_lo, dv$pos_hi), 3),
         pair_mean_count = round(rowMeans(cA + cB), 4),
         lower_sister_max_count = round(pmin(apply(cA, 1, max), apply(cB, 1, max)), 4)) |>
  relocate(fc_divergence_max, fc_divergence_mean, divergence_window_start, divergence_window_end, log2fc_start_end_A, log2fc_start_end_B,
           pair_mean_count, lower_sister_max_count, .after = tier)
cat("\n== Divergence: pseudocount sensitivity (Spearman vs EPS = 0.01, and medians) ==\n")
sens <- bind_rows(lapply(c(0.001, 0.01, 0.1), function(e) { x <- div_eff(e); tibble(lineage = pairs02$lineage, eps = e, mx = x$max, mn = x$mean) }))
base <- sens |> filter(eps == EPS)
print(as.data.frame(sens |> group_by(eps, lineage) |>
  summarise(median_max = round(median(mx), 2), median_mean = round(median(mn), 2),
            rho_max_vs_0.01 = round(cor(mx, base$mx[base$lineage == first(lineage)], method = "spearman"), 3),
            rho_mean_vs_0.01 = round(cor(mn, base$mn[base$lineage == first(lineage)], method = "spearman"), 3), .groups = "drop")))
cat("\n== Divergence by tier ==\n")
print(as.data.frame(pairs_master |> group_by(lineage, tier = substr(tier, 1, 1)) |>
  summarise(n = n(), pct_max_ge_1 = round(100 * mean(fc_divergence_max >= 1), 1), pct_max_ge_2 = round(100 * mean(fc_divergence_max >= 2), 1),
            median_max = median(fc_divergence_max), median_mean = median(fc_divergence_mean), .groups = "drop")))
cat(sprintf("Spearman fc_divergence_max vs -curve_r: %.2f; fc_divergence_mean vs -curve_r: %.2f; max vs mean: %.2f\n",
            cor(pairs_master$fc_divergence_max, -pairs_master$curve_r, method = "spearman"),
            cor(pairs_master$fc_divergence_mean, -pairs_master$curve_r, method = "spearman"),
            cor(pairs_master$fc_divergence_max, pairs_master$fc_divergence_mean, method = "spearman")))

# per isoform: the sister in another module it differs from most
iso_eff <- bind_rows(
  pairs_master |> transmute(lineage, transcript_id = transcript_id_A, partner = transcript_id_B, partner_module = module_B, fc_divergence_max, fc_divergence_mean),
  pairs_master |> transmute(lineage, transcript_id = transcript_id_B, partner = transcript_id_A, partner_module = module_A, fc_divergence_max, fc_divergence_mean)) |>
  group_by(lineage, transcript_id) |> slice_max(fc_divergence_max, n = 1, with_ties = FALSE) |> ungroup() |>
  transmute(lineage, transcript_id, max_fc_divergence = fc_divergence_max, max_divergence_partner = partner,
            max_divergence_partner_module = partner_module, max_divergence_partner_mean = fc_divergence_mean)
master <- master |> left_join(iso_eff, by = c("lineage", "transcript_id")) |> relocate(all_of(names(iso_eff)[-(1:2)]), .after = in_any_tier_A)
stopifnot(!anyNA(master$max_fc_divergence))

# ── 7. column dictionary ─────────────────────────────────────────────────────────────────
dict <- tribble(~table, ~column, ~meaning,
  "39a", "lineage / gene_symbol / transcript_id", "one row per isoform x lineage; transcript_id is the project ID (<ENST or BambuTx>-<gene>)",
  "39a", "gtf_transcript_id", "ID in data/ref_files/isoform_annotated.gtf and the transcript FASTA",
  "39a", "iso_class", "canonical / protein-coding alternative / retained intron / NMD biotype / novel (Bambu) / other (script 01 rules)",
  "39a", "is_ensembl_canonical, is_appris_principal, transcript_appris, transcript_biotype, biotype_group", "Ensembl annotation (canonical table)",
  "39a", "structural_category, structure_class", "SQANTI structural category (FSM/ISM/NIC/NNC...) and simplified class",
  "39a", "transcript_length, n_exons, utr5_length, utr3_length", "from the SQANTI/Bambu feature table (UTRs from the SQANTI ORF)",
  "39a", "coding_class, orf_length_aa, predicted_NMD_sqanti", "SQANTI calls. NMD transcripts have coding_class 'Predicted NMD', not 'Predicted coding'",
  "39a", "sq_productive, sq_orf_aa", "SQANTI longest ORF: coding, not NMD, CDS translates cleanly; NA = no sequence or CDS not resolvable",
  "39a", "fa_productive, fa_orf_aa, fa_nmd", "first AUG with >= 50 codons; fa_nmd = stop > 50 nt before the last junction. Stricter than SQANTI (catches hidden NMD)",
  "39a", "orf_rules_agree", "TRUE when both rules give the same protein, or both give none",
  "39a", "tappas_status, tappas_annotated", "IsoAnnotLite outcome: annotated / gene not in tappAS reference / reference transcript has no annotation / not transferred by position. Feature columns are NA (not 0) when not annotated",
  "39a", "tappas_has_protein, pfam_*, n_disorder ... tappas_nmd", "IsoAnnotLite + GENCODE v39 tappAS features (script 28/29). ~40% of Pfam differences between sisters are annotation gaps: check the sequence before claiming a domain change",
  "39a", "mean_fitted_log1p", "mean of the fitted tradeSeq curve (log1p) over the lineage's 100 points",
  "39a", "mean_fitted_count, max_fitted_count", "fitted counts per cell (expm1 of the curve): mean and peak over the lineage. Median fitted value is ~0.15, so most isoforms are low",
  "39a", "fitted_log2fc_max_min", "log2((max + 0.01) / (min + 0.01)) of the fitted counts: the isoform's own fold change. Use this rather than amplitude_log2fc, whose +1 pseudocount compresses low-expressed isoforms",
  "39a", "max_fc_divergence, max_divergence_partner, max_divergence_partner_module, max_divergence_partner_mean", "the sister in another module this isoform differs from most (largest fc_divergence_max, see 39c), and that pair's mean divergence",
  "39a", "pct_detecting", "% of cells detecting the isoform (all cells, membership table)",
  "39a", "dominant_cell_type", "lineage-compatible cell type with the highest weighted pseudobulk CPM for this isoform",
  "39a", "expr_rank_in_gene, dominant_member_in_gene", "rank by mean fitted expression among the gene's module members in this lineage (1 = most expressed)",
  "39a", "usage_start, usage_end, usage_change, usage_slope", "share of the gene's module-member expression (fitted counts) held by this isoform: mean of the first / last 10 of 100 points, end - start, and LS slope over 0-1. Separates usage from gene-total change",
  "39a", "module, trend_class, broad_trend", "temporal module (nPoints = 6 rerun) and its trend; broad = increasing / decreasing / transient up / transient down",
  "39a", "peak_position, trough_position, amplitude_log2fc, association_FDR, lineage_tau, distance_to_module_mean", "this isoform's own curve: peak/trough on the lineage's 0-1 grid, fitted max/min log2 fold, tradeSeq association FDR, lineage tau, distance to its module centre",
  "39a", "module_peak_rel_pseudotime, module_peak_cell_type, module_go_label, module_shape_equal_depth, module_label", "the module's type, copied from 39b",
  "39a", "n_member_isoforms_in_lineage, n_gene_modules, gene_modules", "the gene's module members in this lineage and the modules they occupy",
  "39a", "best_partner ... best_pair_tier", "the gene's most anti-correlated sister of this isoform in another module (script 08); tier A = r < 0 and both >= 1.5x, B = r < 0.5 and both >= 1.19x, C = rest",
  "39b", "centre_peak_relative_pseudotime, centre_expression_timing, centre_net_change", "module centre curve: where it peaks, expression-weighted timing, net change start->end (table 03)",
  "39b", "peak_cell_type, peak_cell_type_fraction, top3_cell_types", "cell type holding the largest share of the module's normalised signal (table 06; fractions sum to 1 per module)",
  "39b", "go_selected_terms", "the curated GO terms shown on the Herring-style figure (table 09); NA = none shown",
  "39b", "go_top3_bp, n_go_bp_fdr05", "top 3 GO BP terms by FDR and the number with FDR < 0.05 (table 08; maxGSSize 500, so broad parents can be untested)",
  "39b", "shape_original_depth, shape_equal_depth, shape_changes_at_equal_depth", "module shape in cell scores before/after downsampling to 3,000 counts (script 23). Checked for CFuPN and CPN only; NA = not checked",
  "39b", "n_sister_isoforms, n_split_genes, n_cross_module_pairs, n_tier_AB_pairs, top_partner_modules", "how many of the module's isoforms have a sister elsewhere, and the 3 modules those sisters sit in most often (pair counts)",
  "39b", "go_label, module_label", "short label = first curated GO term, else top BP term, else 'no GO term'",
  "39c", "(columns of 02)", "A = the more expressed isoform of the pair; curve_r, relationship, tier as in 08",
  "39c", "late_favoured, late_isoform, late_share_slope, late_share_start, late_share_end", "orientation as in script 09: the isoform whose share of the pair's fitted counts rises along the lineage",
  "39c", "fc_divergence_max", "HOW DIFFERENT (headline): range of log2(A/B) over the lineage = the largest difference in fold change between the two sisters over any stretch of pseudotime (1 = one changes 2x more than the other, 2 = 4x). Symmetric; same shape at any expression level = 0. Fitted counts/cell + 0.01",
  "39c", "fc_divergence_mean", "mean |log2(A/B) - its lineage average| over the 100 points: the typical gap between the two fold-change trajectories along the whole lineage",
  "39c", "divergence_window_start, divergence_window_end", "the two pseudotime positions (0-1 lineage grid) between which the fold-change gap is largest",
  "39c", "log2fc_start_end_A, log2fc_start_end_B", "each sister's own log2 fold change, mean of the last 10 vs the first 10 of 100 points (+ 0.01)",
  "39c", "pair_mean_count, lower_sister_max_count", "MAGNITUDE: mean fitted counts/cell of the pair, and the peak reached by the less expressed sister (a big ratio between two near-zero curves is not meaningful)",
  "39c", "orf_outcome_sqanti, orf_outcome_first_aug", "Same protein / Different protein / ORF lost in one / Neither codes, under each ORF rule; NA = a sister's ORF not resolvable",
  "39c", "orf_changes_sqanti, orf_changes_first_aug", "Different protein or ORF lost in one. ~80% for ANY two isoforms of a gene (script 38): not specific to sisters",
  "39c", "module_*_A / module_*_B", "each side's module type, from 39b",
  "39d", "sq_protein, fa_protein, fa_start, fa_stop_end, last_junction", "protein sequences under each rule; first-AUG start/stop in transcript coordinates (1-based)")

# ── write ────────────────────────────────────────────────────────────────────────────────
write_csv(master, file.path(OUT, "39a_sister_isoforms_master.csv"))
write_csv(modules, file.path(OUT, "39b_module_annotation.csv"))
write_csv(pairs_master, file.path(OUT, "39c_sister_pairs_master.csv"))
write_csv(dict, file.path(OUT, "39_column_dictionary.csv"))

options(width = 220)
cat("\n== 39a coverage (% of rows non-missing) ==\n")
cov <- sapply(master, function(x) round(100 * mean(!is.na(x) & !(is.character(x) & x %in% "")), 1))
print(cov[cov < 100])
cat("\n== 39a rows per lineage ==\n"); print(table(master$lineage)[LINEAGES])
cat("\n== 39b module annotation ==\n")
print(as.data.frame(modules |> dplyr::select(module, trend_class, n_isoforms, peak_cell_type, go_label, shape_equal_depth, n_sister_isoforms,
                                             fraction_isoforms_with_sister, top_partner_modules)))
cat("\n== 39c ORF outcome (pairs, both rules) ==\n")
print(as.data.frame(pairs_master |> count(lineage, orf_outcome_sqanti) |> pivot_wider(names_from = lineage, values_from = n)))
print(as.data.frame(pairs_master |> count(lineage, orf_outcome_first_aug) |> pivot_wider(names_from = lineage, values_from = n)))
cat("\nWrote 39a-39d and 39_column_dictionary.csv\n")
