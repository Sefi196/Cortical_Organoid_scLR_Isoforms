# =============================================================================
# Production tradeSeq analysis: full eligible isoform universe across CFuPN,
# CPN, Astroglia, and GlialPrec
#
# One script, top to bottom. It creates a new output folder and never modifies
# the three-lineage pilot. Expensive fit and test stages are checkpointed.
#
# Analysis outline
#   1. Load the published 32,115-isoform specificity-advantage universe.
#   2. Select cells on four URD paths:
#        CFuPN     root (7) -> neuronal trunk (5) -> CFuPN tip (2)
#        CPN       root (7) -> neuronal trunk (5) -> CPN tip (3)
#        Astroglia root (7) -> glial trunk (6)     -> astroglial tip (1)
#        GlialPrec  root (7) -> glial trunk (6)     -> glial precursor tip (4)
#   3. Fit every eligible, non-zero isoform in a four-lineage tradeSeq GAM.
#   4. Run unthresholded and 1.5-fold-thresholded tradeSeq tests.
#   5. Define a high-confidence program-discovery universe from the union of
#      1.5-fold lineage association hits, with a transparent RSEC size cap.
#   6. Cluster joint fitted curves with tradeSeq/RSEC and annotate stronger
#      1.5-fold changes separately.
#   7. Produce scaled program curves and labelled four-lineage heatmaps.
#   8. Independently cluster each lineage-associated set using only that
#      lineage's fitted curve, and assemble a candidate Figure 3 panel.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(qs)
  library(tradeSeq)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(BiocParallel)
  library(clusterExperiment)
  library(ggplot2)
  library(patchwork)
})


# =============================================================================
# 1. PATHS AND PARAMETERS
# =============================================================================

ROOT <- "."

# New production folder: no pilot output is overwritten.
OUT <- file.path(
  ROOT,
  "output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms"
)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

PATH_ADVANTAGE <- file.path(
  ROOT,
  "output/uzquiano_label_transfer_no_mt_iso/advantage_df_no_mt_iso_renormalized.rds"
)
PATH_MERGED <- file.path(
  ROOT,
  "output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs"
)
PATH_QUERY <- file.path(
  ROOT,
  "output/uzquiano_label_transfer_new/query_seurat_FINAL.rds"
)

SEED <- 2026
FIT_SEED <- 2027
CLUSTER_SEED <- 176201
N_KNOTS <- 8
N_POINTS <- 50
MIN_CLUSTER_SIZE <- 10
SEG_CONF_THRESH <- 0.4
INCLUDE_ROOT <- TRUE
FDR_CUTOFF <- 0.05
L2FC_THRESHOLD <- log2(1.5)
EARLY_KNOTS <- c(1, 2)
TOP_N <- 6
LINEAGE_PROGRAM_MIN_SIZE <- 10L
LINEAGE_PROGRAM_N_REDUCED_DIMS <- 10L
N_PROGRAM_REPRESENTATIVES <- 3L
MAX_RSEC_ISOFORMS <- as.integer(
  Sys.getenv("MAX_RSEC_ISOFORMS", unset = "2000")
)
MAX_LINEAGE_RSEC_ISOFORMS <- as.integer(
  Sys.getenv("MAX_LINEAGE_RSEC_ISOFORMS", unset = "2000")
)
RESUME_FROM_CHECKPOINTS <- TRUE
FORCE_REFIT <- FALSE
FORCE_RETEST <- FALSE

LINEAGES <- list(
  CFuPN = c("7", "5", "2"),
  CPN = c("7", "5", "3"),
  Astroglia = c("7", "6", "1"),
  GlialPrec = c("7", "6", "4")
)

# Honour the SLURM allocation. Inside a job this is SLURM_CPUS_PER_TASK; on an
# interactive login/OnDemand session (a single core) it falls back to 1. Set
# N_CORES in the environment to override either way.
N_CORES <- suppressWarnings(as.integer(Sys.getenv("N_CORES", unset = NA)))
if (is.na(N_CORES)) {
  N_CORES <- suppressWarnings(
    as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA))
  )
}
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 1L

say <- function(...) {
  cat(sprintf(...), "\n", sep = "")
  flush.console()
}

say("=== tradeSeq four-lineage production analysis: all eligible isoforms ===")
say(
  "seed %d | knots %d | cores %d | include root: %s | RSEC cap: %d",
  SEED, N_KNOTS, N_CORES, INCLUDE_ROOT, MAX_RSEC_ISOFORMS
)
say("output: %s", OUT)

lineage_names <- names(LINEAGES)

# Segment palette used throughout Figure 3.
segment_palette <- c(
  "1" = "#E41A1C",
  "2" = "#377EB8",
  "3" = "#4DAF4A",
  "4" = "#984EA3",
  "5" = "#999999",
  "6" = "#666666",
  "7" = "#333333"
)

# A lineage is coloured by its terminal URD segment:
# CFuPN = segment 2, CPN = segment 3, Astroglia = segment 1,
# GlialPrec = segment 4.
lineage_colours <- c(
  CFuPN = unname(segment_palette[["2"]]),
  CPN = unname(segment_palette[["3"]]),
  Astroglia = unname(segment_palette[["1"]]),
  GlialPrec = unname(segment_palette[["4"]])
)


# =============================================================================
# 2. LOAD THE ELIGIBLE ISOFORM UNIVERSE
# =============================================================================

say("\n[2] Loading the specificity-advantage set...")
advantage_df <- readRDS(PATH_ADVANTAGE)
say("    rows: %d", nrow(advantage_df))

if (nrow(advantage_df) < 30000L) {
  stop("Expected the full approximately 32K-isoform universe; found only ",
       nrow(advantage_df), " rows.")
}
stopifnot(!anyDuplicated(advantage_df$transcript_id))
stopifnot(sum(grepl("^MT-", advantage_df$gene_symbol)) == 0)


# =============================================================================
# 3. SELECT CELLS AND VALIDATE GLOBAL TREE PSEUDOTIME
# =============================================================================

say("\n[3] Loading query Seurat and selecting cells...")
query_seurat <- readRDS(PATH_QUERY)

required_meta <- c(
  "matched_pseudotime",
  "matched_segment",
  "matched_segment_conf",
  "urd_in_scope"
)
missing_meta <- setdiff(required_meta, colnames(query_seurat@meta.data))
if (length(missing_meta) > 0) {
  stop("Missing query metadata: ", paste(missing_meta, collapse = ", "))
}

pst_all <- query_seurat$matched_pseudotime
seg_all <- as.character(query_seurat$matched_segment)
conf_all <- query_seurat$matched_segment_conf

keep_segments <- unique(unlist(LINEAGES, use.names = FALSE))
if (!INCLUDE_ROOT) keep_segments <- setdiff(keep_segments, "7")

in_scope <-
  query_seurat$urd_in_scope == TRUE &
  conf_all >= SEG_CONF_THRESH &
  !is.na(pst_all) &
  !is.na(seg_all) &
  seg_all %in% keep_segments

cell_ids <- colnames(query_seurat)[in_scope]
pst_vec <- pst_all[in_scope]
seg_vec <- seg_all[in_scope]
conf_vec <- conf_all[in_scope]

say("    cells in scope: %d", length(cell_ids))
say("    segment counts:")
print(table(seg_vec))

segment_summary <- data.frame(
  segment = names(table(seg_vec)),
  n_cells = as.integer(table(seg_vec)),
  median_pseudotime = as.numeric(
    tapply(pst_vec, seg_vec, median)[names(table(seg_vec))]
  )
)
write.csv(
  segment_summary,
  file.path(OUT, "cell_coverage_by_URD_segment.csv"),
  row.names = FALSE
)

median_pseudotime <- tapply(pst_vec, seg_vec, median)
say("    median pseudotime per segment:")
print(round(median_pseudotime, 4))

required_segments <- unique(unlist(LINEAGES, use.names = FALSE))
if (!all(required_segments %in% names(median_pseudotime))) {
  stop(
    "At least one required segment has no retained cells: ",
    paste(setdiff(required_segments, names(median_pseudotime)), collapse = ", ")
  )
}

if (INCLUDE_ROOT) {
  stopifnot(
    median_pseudotime["7"] < median_pseudotime["5"],
    median_pseudotime["5"] < median_pseudotime["2"],
    median_pseudotime["5"] < median_pseudotime["3"],
    median_pseudotime["7"] < median_pseudotime["6"],
    median_pseudotime["6"] < median_pseudotime["1"],
    median_pseudotime["6"] < median_pseudotime["4"]
  )
  say("    OK: root precedes both trunks and all four lineage tips")
}

rm(query_seurat)
invisible(gc())


# =============================================================================
# 4. EXTRACT THE FULL ELIGIBLE ISOFORM COUNT MATRIX
# =============================================================================

say("\n[4] Loading merged isoform-count object...")
merged_cortex <- qs::qread(PATH_MERGED)
iso_counts_all <- GetAssayData(
  merged_cortex,
  assay = "iso",
  layer = "counts"
)
say(
  "    iso assay: %d isoforms x %d cells",
  nrow(iso_counts_all), ncol(iso_counts_all)
)

cell_ids_use <- intersect(cell_ids, colnames(iso_counts_all))
if (length(cell_ids_use) < length(cell_ids)) {
  say(
    "    dropping %d cells absent from the merged object",
    length(cell_ids) - length(cell_ids_use)
  )
  cell_index <- match(cell_ids_use, cell_ids)
  cell_ids <- cell_ids_use
  pst_vec <- pst_vec[cell_index]
  seg_vec <- seg_vec[cell_index]
  conf_vec <- conf_vec[cell_index]
}
say("    cells carried forward: %d", length(cell_ids))

eligible <- intersect(
  advantage_df$transcript_id,
  rownames(iso_counts_all)
)
say("    eligible isoforms present in assay: %d", length(eligible))
fit_isoforms <- sort(eligible)
counts_full <- iso_counts_all[fit_isoforms, cell_ids, drop = FALSE]

all_zero <- Matrix::rowSums(counts_full) == 0
if (any(all_zero)) {
  say(
    "    dropping %d all-zero isoforms in the selected cells",
    sum(all_zero)
  )
  counts_full <- counts_full[!all_zero, , drop = FALSE]
  fit_isoforms <- rownames(counts_full)
}

say("    isoforms to fit: %d", nrow(counts_full))
say("    count matrix: %d x %d", nrow(counts_full), ncol(counts_full))

nonzero_values <- counts_full@x
say(
  "    non-zero entries: %d; fractional: %d (%.2f%%); passed unrounded",
  length(nonzero_values),
  sum(nonzero_values != round(nonzero_values)),
  100 * mean(nonzero_values != round(nonzero_values))
)

annotation_columns <- intersect(
  c(
    "transcript_id", "gene_symbol", "is_novel", "n_isoforms_in_gene",
    "n_cells_detecting", "pct_detecting", "mean_expression",
    "mean_expr_detecting", "lineage_tau", "gene_lineage_tau",
    "specificity_advantage"
  ),
  colnames(advantage_df)
)
fit_annotation <- advantage_df[
  match(fit_isoforms, advantage_df$transcript_id),
  annotation_columns,
  drop = FALSE
]
write.csv(
  fit_annotation,
  file.path(OUT, "full_isoform_input_manifest.csv"),
  row.names = FALSE
)

rm(merged_cortex, iso_counts_all)
invisible(gc())


# =============================================================================
# 5. BUILD FOUR-LINEAGE PSEUDOTIME AND WEIGHTS
# =============================================================================

say("\n[5] Building four-lineage pseudotime and cell weights...")

raw_weights <- vapply(
  LINEAGES,
  function(segments) as.numeric(seg_vec %in% segments),
  numeric(length(seg_vec))
)

# Root cells divide across all four paths. Neuronal-trunk cells divide between
# CFuPN and CPN; glial-trunk cells divide between Astroglia and GlialPrec.
cell_weights <- (
  raw_weights / pmax(rowSums(raw_weights), 1)
) * conf_vec

rownames(cell_weights) <- cell_ids
colnames(cell_weights) <- lineage_names

pst_matrix <- matrix(
  rep(pst_vec, length(LINEAGES)),
  ncol = length(LINEAGES),
  dimnames = list(cell_ids, lineage_names)
)

stopifnot(all(rowSums(cell_weights) > 0))
stopifnot(identical(dim(pst_matrix), dim(cell_weights)))
stopifnot(identical(colnames(pst_matrix), colnames(cell_weights)))
stopifnot(identical(colnames(counts_full), rownames(pst_matrix)))

lineage_coverage <- data.frame(
  lineage = lineage_names,
  n_cells_weight_gt_0 = colSums(cell_weights > 0),
  maximum_pseudotime = vapply(
    lineage_names,
    function(lineage) {
      max(pst_vec[cell_weights[, lineage] > 0])
    },
    numeric(1)
  )
)
print(lineage_coverage)
write.csv(
  lineage_coverage,
  file.path(OUT, "cell_coverage_by_lineage.csv"),
  row.names = FALSE
)

say("    root cells shared across all four paths: %d", sum(seg_vec == "7"))
say(
  "    neuronal-trunk cells shared by CFuPN and CPN: %d",
  sum(seg_vec == "5")
)
say(
  "    glial-trunk cells shared by Astroglia and GlialPrec: %d",
  sum(seg_vec == "6")
)

saveRDS(
  list(
    fit_isoforms = fit_isoforms,
    cell_ids = cell_ids,
    segment = seg_vec,
    pseudotime = pst_vec,
    pseudotime_matrix = pst_matrix,
    cell_weights = cell_weights,
    lineages = LINEAGES
  ),
  file.path(OUT, "full_4lineage_inputs.rds")
)


# =============================================================================
# 6. FIT OR RELOAD THE FOUR-LINEAGE GAM
# =============================================================================

SCE_FILE <- file.path(OUT, "full_sce_4lineage_all_isoforms.rds")

if (
  RESUME_FROM_CHECKPOINTS &&
  !FORCE_REFIT &&
  file.exists(SCE_FILE)
) {
  say("\n[6] Loading fitted GAM checkpoint...")
  sce <- readRDS(SCE_FILE)
  if (!identical(rownames(sce), rownames(counts_full))) {
    stop("The fitted-GAM checkpoint does not match the current isoform input.")
  }
} else {
  say(
    "\n[6] fitGAM (%d isoforms, %d lineages, nknots = %d)...",
    nrow(counts_full), length(LINEAGES), N_KNOTS
  )
  set.seed(FIT_SEED)
  fit_start <- Sys.time()
  
  if (N_CORES > 1) {
    sce <- fitGAM(
      counts = counts_full,
      pseudotime = pst_matrix,
      cellWeights = cell_weights,
      nknots = N_KNOTS,
      parallel = TRUE,
      BPPARAM = MulticoreParam(workers = N_CORES),
      verbose = TRUE
    )
  } else {
    sce <- fitGAM(
      counts = counts_full,
      pseudotime = pst_matrix,
      cellWeights = cell_weights,
      nknots = N_KNOTS,
      verbose = TRUE
    )
  }
  
  say(
    "    done in %.1f min",
    as.numeric(difftime(Sys.time(), fit_start, units = "mins"))
  )
  saveRDS(sce, SCE_FILE)
}

say(
  "    converged: %d / %d",
  sum(rowData(sce)$tradeSeq$converged),
  nrow(sce)
)

knot_positions <- as.numeric(S4Vectors::metadata(sce)$tradeSeq$knots)
write.csv(
  data.frame(
    knot = seq_along(knot_positions),
    pseudotime = knot_positions,
    in_early_test = seq_along(knot_positions) %in% EARLY_KNOTS
  ),
  file.path(OUT, "tradeSeq_knot_positions.csv"),
  row.names = FALSE
)


# =============================================================================
# 7. RUN UNTHRESHOLDED AND 1.5-FOLD TESTS
# =============================================================================

say("\n[7] Running tradeSeq tests...")

run_timed <- function(name, expression) {
  timing <- system.time(result <- force(expression))
  say("    %-34s %.2f min", name, timing[["elapsed"]] / 60)
  result
}

run_test_suite <- function(l2fc, label) {
  list(
    assoc = run_timed(
      paste0(label, ": associationTest"),
      associationTest(
        sce,
        global = TRUE,
        lineages = TRUE,
        l2fc = l2fc,
        contrastType = "start"
      )
    ),
    sve = run_timed(
      paste0(label, ": startVsEndTest"),
      startVsEndTest(
        sce,
        global = TRUE,
        lineages = TRUE,
        l2fc = l2fc
      )
    ),
    end = run_timed(
      paste0(label, ": diffEndTest"),
      diffEndTest(
        sce,
        global = TRUE,
        pairwise = TRUE,
        l2fc = l2fc
      )
    ),
    pattern = run_timed(
      paste0(label, ": patternTest"),
      patternTest(
        sce,
        global = TRUE,
        pairwise = TRUE,
        l2fc = l2fc
      )
    ),
    early = run_timed(
      paste0(label, ": earlyDETest"),
      earlyDETest(
        sce,
        knots = EARLY_KNOTS,
        global = TRUE,
        pairwise = TRUE,
        l2fc = l2fc
      )
    )
  )
}

adjusted_name <- function(pvalue_column) {
  paste0("padj.", sub("^pvalue", "", pvalue_column))
}

adjust_bh <- function(test_list) {
  lapply(test_list, function(result) {
    result <- as.data.frame(result)
    pvalue_columns <- grep("^pvalue", colnames(result), value = TRUE)
    for (pvalue_column in pvalue_columns) {
      result[[adjusted_name(pvalue_column)]] <- p.adjust(
        result[[pvalue_column]],
        method = "BH"
      )
    }
    result
  })
}

TEST_FILE <- file.path(OUT, "full_tests_4lineage_all_isoforms.rds")

if (
  RESUME_FROM_CHECKPOINTS &&
  !FORCE_RETEST &&
  file.exists(TEST_FILE)
) {
  say("    loading test checkpoint: %s", TEST_FILE)
  test_checkpoint <- readRDS(TEST_FILE)
  tests <- test_checkpoint$unthresholded
  tests_effect <- test_checkpoint$effect_1.5_fold
  if (!identical(test_checkpoint$settings$lineage_names, lineage_names)) {
    stop("The test checkpoint lineage order does not match this run.")
  }
} else {
  tests <- adjust_bh(
    run_test_suite(
      l2fc = 0,
      label = "unthresholded"
    )
  )
  
  tests_effect <- adjust_bh(
    run_test_suite(
      l2fc = L2FC_THRESHOLD,
      label = "1.5-fold"
    )
  )
  
  saveRDS(
    list(
      unthresholded = tests,
      effect_1.5_fold = tests_effect,
      settings = list(
        FDR_CUTOFF = FDR_CUTOFF,
        L2FC_THRESHOLD = L2FC_THRESHOLD,
        EARLY_KNOTS = EARLY_KNOTS,
        lineage_names = lineage_names
      )
    ),
    TEST_FILE
  )
}


# =============================================================================
# 8. SUMMARISE TESTS AND MAP LINEAGE-SPECIFIC ASSOCIATION COLUMNS
# =============================================================================

find_lineage_pvalue_column <- function(test_table, lineage_index) {
  candidates <- c(
    paste0("pvalue_", lineage_index),
    paste0("pvalue_lineage", lineage_index)
  )
  found <- intersect(candidates, colnames(test_table))
  if (length(found) != 1) {
    stop(
      "Could not identify the association p-value column for lineage ",
      lineage_index,
      ". Available columns: ",
      paste(colnames(test_table), collapse = ", ")
    )
  }
  found
}

assoc_pvalue_columns <- vapply(
  seq_along(lineage_names),
  function(i) find_lineage_pvalue_column(tests$assoc, i),
  character(1)
)
names(assoc_pvalue_columns) <- lineage_names

assoc_padj_columns <- vapply(
  assoc_pvalue_columns,
  adjusted_name,
  character(1)
)

write.csv(
  data.frame(
    lineage_number = seq_along(lineage_names),
    lineage = lineage_names,
    pvalue_column = unname(assoc_pvalue_columns),
    adjusted_pvalue_column = unname(assoc_padj_columns)
  ),
  file.path(OUT, "tradeSeq_lineage_column_mapping.csv"),
  row.names = FALSE
)

summarise_tests <- function(test_list, threshold_label) {
  do.call(
    rbind,
    lapply(names(test_list), function(test_name) {
      result <- test_list[[test_name]]
      pvalue_columns <- grep("^pvalue", colnames(result), value = TRUE)
      do.call(
        rbind,
        lapply(pvalue_columns, function(pvalue_column) {
          adjusted_column <- adjusted_name(pvalue_column)
          data.frame(
            threshold = threshold_label,
            test = test_name,
            contrast = pvalue_column,
            n_tested = sum(!is.na(result[[pvalue_column]])),
            n_FDR_05 = sum(
              result[[adjusted_column]] < FDR_CUTOFF,
              na.rm = TRUE
            )
          )
        })
      )
    })
  )
}

test_summary <- rbind(
  summarise_tests(tests, "unthresholded"),
  summarise_tests(tests_effect, "1.5-fold")
)
write.csv(
  test_summary,
  file.path(OUT, "tradeSeq_test_significance_summary.csv"),
  row.names = FALSE
)

plot_top_hits <- function(
    test_list,
    test_name,
    pvalue_column = "pvalue",
    n = TOP_N,
    threshold_label = "") {
  result <- test_list[[test_name]]
  adjusted_column <- adjusted_name(pvalue_column)
  
  if (!adjusted_column %in% colnames(result)) return(NULL)
  
  keep <- which(
    !is.na(result[[adjusted_column]]) &
      result[[adjusted_column]] < FDR_CUTOFF
  )
  if (length(keep) == 0) return(NULL)
  
  keep <- keep[order(result[[adjusted_column]][keep])]
  keep <- head(keep, n)
  
  plots <- lapply(keep, function(i) {
    transcript_id <- rownames(result)[i]
    fdr <- result[[adjusted_column]][i]
    
    plotSmoothers(
      models = sce,
      counts = counts_full,
      gene = transcript_id,
      nPoints = 100,
      sample = 0.25,
      alpha = 0.16,
      size = 0.3,
      curvesCols = unname(lineage_colours[lineage_names])
    ) +
      ggtitle(
        sprintf(
          "%s\n%s %s FDR = %s",
          transcript_id,
          threshold_label,
          test_name,
          format.pval(fdr, digits = 2, eps = 1e-300)
        )
      ) +
      theme_classic() +
      theme(plot.title = element_text(size = 8))
  })
  
  wrap_plots(plots, ncol = 2)
}

for (test_name in names(tests_effect)) {
  top_plot <- plot_top_hits(
    tests_effect,
    test_name,
    pvalue_column = "pvalue",
    n = TOP_N,
    threshold_label = "1.5-fold"
  )
  if (!is.null(top_plot)) {
    ggsave(
      file.path(
        OUT,
        paste0("top_", TOP_N, "_", test_name, "_1.5fold.pdf")
      ),
      top_plot,
      width = 10,
      height = 3.5 * ceiling(TOP_N / 2)
    )
  }
}


# =============================================================================
# 9. DEFINE THE TEMPORAL-PROGRAM UNIVERSE
# =============================================================================

say("\n[9] Selecting lineage-associated isoforms...")

get_lineage_hits <- function(association_table) {
  setNames(
    lapply(seq_along(lineage_names), function(i) {
      adjusted_column <- assoc_padj_columns[i]
      rownames(association_table)[
        !is.na(association_table[[adjusted_column]]) &
          association_table[[adjusted_column]] < FDR_CUTOFF
      ]
    }),
    lineage_names
  )
}

# Broad hits are retained for annotation and complete reporting.
hits_unthresholded <- get_lineage_hits(tests$assoc)

# The 1.5-fold association hits define the high-confidence RSEC candidates.
hits_effect <- get_lineage_hits(tests_effect$assoc)

converged <- rowData(sce)$tradeSeq$converged
names(converged) <- rownames(sce)

program_candidates <- unique(unlist(hits_effect, use.names = FALSE))
selection_basis <- "1.5-fold lineage association hits"
if (length(program_candidates) < 2L) {
  warning("Fewer than two 1.5-fold hits; falling back to broad association hits.")
  program_candidates <- unique(unlist(hits_unthresholded, use.names = FALSE))
  selection_basis <- "unthresholded lineage association hits"
}
program_candidates <- program_candidates[
  converged[program_candidates] %in% TRUE
]

candidate_effect_fdr <- as.matrix(
  tests_effect$assoc[program_candidates, assoc_padj_columns, drop = FALSE]
)
minimum_effect_fdr <- apply(candidate_effect_fdr, 1, min, na.rm = TRUE)
minimum_effect_fdr[!is.finite(minimum_effect_fdr)] <- 1
effect_lineage_count <- rowSums(candidate_effect_fdr < FDR_CUTOFF, na.rm = TRUE)
candidate_order <- order(minimum_effect_fdr, -effect_lineage_count)

program_isoforms <- program_candidates[candidate_order]
if (length(program_isoforms) > MAX_RSEC_ISOFORMS) {
  say(
    "    RSEC candidates (%d) exceed cap (%d); retaining the strongest hits",
    length(program_isoforms), MAX_RSEC_ISOFORMS
  )
  program_isoforms <- head(program_isoforms, MAX_RSEC_ISOFORMS)
}

program_selection_manifest <- data.frame(
  transcript_id = program_candidates,
  minimum_effect_association_fdr = minimum_effect_fdr,
  n_lineages_passing_effect_test = effect_lineage_count,
  included_in_joint_RSEC = program_candidates %in% program_isoforms,
  selection_basis = selection_basis,
  stringsAsFactors = FALSE
)
write.csv(
  program_selection_manifest,
  file.path(OUT, "joint_RSEC_program_selection_manifest.csv"),
  row.names = FALSE
)

if (length(program_isoforms) < 2) {
  stop("Fewer than two converged lineage-associated isoforms were found.")
}

selection_summary <- do.call(
  rbind,
  lapply(c("unthresholded", "1.5-fold"), function(threshold) {
    selected <- if (threshold == "unthresholded") {
      hits_unthresholded
    } else {
      hits_effect
    }
    data.frame(
      threshold = threshold,
      lineage = names(selected),
      n_isoforms = lengths(selected)
    )
  })
)
write.csv(
  selection_summary,
  file.path(OUT, "temporal_program_selection_summary.csv"),
  row.names = FALSE
)

say(
  "    high-confidence candidates: %d; joint RSEC discovery set: %d",
  length(program_candidates), length(program_isoforms)
)
for (lineage in lineage_names) {
  say(
    "    %-10s: %d broad hits; %d pass 1.5-fold",
    lineage,
    length(hits_unthresholded[[lineage]]),
    length(hits_effect[[lineage]])
  )
}


# =============================================================================
# 10. CLUSTER THE JOINT FOUR-LINEAGE FITTED CURVES
# =============================================================================

say("\n[10] Clustering joint fitted temporal profiles...")
set.seed(CLUSTER_SEED)

JOINT_RSEC_FILE <- file.path(OUT, "joint_4lineage_RSEC_checkpoint.rds")
if (RESUME_FROM_CHECKPOINTS && file.exists(JOINT_RSEC_FILE)) {
  say("    loading joint RSEC checkpoint")
  joint_checkpoint <- readRDS(JOINT_RSEC_FILE)
  if (!identical(joint_checkpoint$program_isoforms, program_isoforms)) {
    stop(
      "The joint RSEC checkpoint does not match the current discovery set. ",
      "Move the checkpoint or change RESUME_FROM_CHECKPOINTS to FALSE."
    )
  }
  program_clusters <- joint_checkpoint$program_clusters
} else {
  program_clusters <- clusterExpressionPatterns(
    models = sce,
    genes = program_isoforms,
    nPoints = N_POINTS,
    minSizes = MIN_CLUSTER_SIZE,
    ncores = N_CORES,
    random.seed = CLUSTER_SEED,
    verbose = TRUE
  )
  saveRDS(
    list(
      program_isoforms = program_isoforms,
      program_clusters = program_clusters,
      settings = list(
        N_POINTS = N_POINTS,
        MIN_CLUSTER_SIZE = MIN_CLUSTER_SIZE,
        CLUSTER_SEED = CLUSTER_SEED,
        lineage_names = lineage_names
      )
    ),
    JOINT_RSEC_FILE
  )
}

fit_matrix <- program_clusters$yhatScaled
cluster_labels <- clusterExperiment::primaryCluster(program_clusters$rsec)
names(cluster_labels) <- rownames(fit_matrix)
cluster_method <- "tradeSeq clusterExpressionPatterns / RSEC consensus"

# If RSEC returns only -1, retain a clearly labelled descriptive fallback.
if (all(cluster_labels == -1)) {
  warning(
    "RSEC assigned every isoform to -1. Using a descriptive hierarchical ",
    "fallback selected by silhouette; this is not an RSEC result."
  )
  
  curve_distance <- dist(fit_matrix, method = "euclidean")
  curve_tree <- hclust(curve_distance, method = "average")
  k_values <- 2:min(10, nrow(fit_matrix) - 1)
  
  fallback_diagnostic <- do.call(
    rbind,
    lapply(k_values, function(k) {
      labels <- cutree(curve_tree, k = k)
      silhouette_result <- cluster::silhouette(labels, curve_distance)
      sizes <- table(labels)
      data.frame(
        k = k,
        mean_silhouette = mean(silhouette_result[, "sil_width"]),
        smallest_cluster = min(sizes),
        largest_cluster = max(sizes)
      )
    })
  )
  
  write.csv(
    fallback_diagnostic,
    file.path(OUT, "hierarchical_fallback_k_diagnostic.csv"),
    row.names = FALSE
  )
  
  eligible_k <- fallback_diagnostic$smallest_cluster >= MIN_CLUSTER_SIZE
  score <- if (any(eligible_k)) {
    ifelse(eligible_k, fallback_diagnostic$mean_silhouette, -Inf)
  } else {
    fallback_diagnostic$mean_silhouette
  }
  
  best_k <- fallback_diagnostic$k[which.max(score)]
  cluster_labels <- cutree(curve_tree, k = best_k)
  names(cluster_labels) <- rownames(fit_matrix)
  cluster_method <- paste0(
    "descriptive average-linkage hierarchical fallback; k = ",
    best_k
  )
}

cluster_size_table <- as.data.frame(table(cluster_labels))
colnames(cluster_size_table) <- c("program_id", "n_isoforms")
write.csv(
  cluster_size_table,
  file.path(OUT, "temporal_program_cluster_sizes.csv"),
  row.names = FALSE
)
say("    cluster method: %s", cluster_method)
print(table(cluster_labels))


# =============================================================================
# 11. PROGRAM MEMBERSHIP AND LINEAGE ANNOTATION
# =============================================================================

say("\n[11] Building program annotations...")

isoforms <- rownames(fit_matrix)

association_matrix <- sapply(
  lineage_names,
  function(lineage) isoforms %in% hits_unthresholded[[lineage]]
)
effect_matrix <- sapply(
  lineage_names,
  function(lineage) isoforms %in% hits_effect[[lineage]]
)

colnames(association_matrix) <- lineage_names
colnames(effect_matrix) <- lineage_names
rownames(association_matrix) <- isoforms
rownames(effect_matrix) <- isoforms

combination_label <- function(logical_matrix) {
  apply(logical_matrix, 1, function(values) {
    selected <- colnames(logical_matrix)[values]
    if (length(selected) == 0) "None" else paste(selected, collapse = "+")
  })
}

association_group <- combination_label(association_matrix)
effect_group <- combination_label(effect_matrix)

program_name <- ifelse(
  cluster_labels[isoforms] == -1,
  "Unassigned",
  paste0("Program ", cluster_labels[isoforms])
)

membership <- data.frame(
  transcript_id = isoforms,
  program_id = as.integer(cluster_labels[isoforms]),
  program = program_name,
  associated_in = association_group,
  effect_1.5x_in = effect_group,
  clustering_method = cluster_method,
  stringsAsFactors = FALSE
)

for (lineage in lineage_names) {
  safe_lineage <- make.names(lineage)
  membership[[paste0("associated_", safe_lineage)]] <-
    association_matrix[, lineage]
  membership[[paste0("effect_1.5x_", safe_lineage)]] <-
    effect_matrix[, lineage]
}

# Add available transcript annotations without changing row order.
annotation_match <- match(
  membership$transcript_id,
  advantage_df$transcript_id
)
annotation_columns <- intersect(
  c(
    "gene_symbol", "is_novel", "n_isoforms_in_gene", "n_cells_detecting",
    "pct_detecting", "mean_expression", "mean_expr_detecting",
    "lineage_tau", "gene_lineage_tau", "specificity_advantage"
  ),
  colnames(advantage_df)
)
for (annotation_column in annotation_columns) {
  membership[[annotation_column]] <-
    advantage_df[[annotation_column]][annotation_match]
}

write.csv(
  membership,
  file.path(OUT, "joint_4lineage_temporal_program_membership.csv"),
  row.names = FALSE
)

program_association_summary <- as.data.frame(
  table(membership$program, membership$associated_in)
)
colnames(program_association_summary) <- c(
  "program", "associated_in", "n_isoforms"
)
write.csv(
  program_association_summary,
  file.path(OUT, "temporal_program_by_association_group.csv"),
  row.names = FALSE
)

program_effect_summary <- as.data.frame(
  table(membership$program, membership$effect_1.5x_in)
)
colnames(program_effect_summary) <- c(
  "program", "effect_1.5x_in", "n_isoforms"
)
write.csv(
  program_effect_summary,
  file.path(OUT, "temporal_program_by_effect_group.csv"),
  row.names = FALSE
)

# Quantify how strongly each descriptive joint program is supported by the
# lineage-wise association tests. This prevents a mean curve from being read
# as though every isoform in that program changes in every lineage.
joint_program_lineage_support <- do.call(
  rbind,
  lapply(sort(unique(membership$program_id)), function(program_id) {
    member_ids <- membership$transcript_id[
      membership$program_id == program_id
    ]
    do.call(
      rbind,
      lapply(seq_along(lineage_names), function(lineage_index) {
        lineage <- lineage_names[lineage_index]
        columns <- ((lineage_index - 1L) * N_POINTS + 1L):(
          lineage_index * N_POINTS
        )
        member_curves <- fit_matrix[member_ids, columns, drop = FALSE]
        start_to_end <- member_curves[, ncol(member_curves)] -
          member_curves[, 1]
        n_members <- length(member_ids)
        n_associated <- sum(member_ids %in% hits_unthresholded[[lineage]])
        n_effect <- sum(member_ids %in% hits_effect[[lineage]])
        
        data.frame(
          program_id = program_id,
          program = if (program_id == -1L) {
            "Unassigned"
          } else {
            paste0("Program ", program_id)
          },
          lineage = lineage,
          n_isoforms = n_members,
          n_association_FDR = n_associated,
          fraction_association_FDR = n_associated / n_members,
          n_association_FDR_1.5fold = n_effect,
          fraction_association_FDR_1.5fold = n_effect / n_members,
          median_scaled_start_to_end_change = stats::median(
            start_to_end,
            na.rm = TRUE
          ),
          fraction_end_higher = mean(start_to_end > 0, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      })
    )
  })
)
write.csv(
  joint_program_lineage_support,
  file.path(OUT, "joint_program_lineage_statistical_support.csv"),
  row.names = FALSE
)

summarise_program_test_support <- function(
    test_list,
    threshold_label,
    membership_table) {
  do.call(
    rbind,
    lapply(names(test_list), function(test_name) {
      result <- test_list[[test_name]]
      adjusted_columns <- grep("^padj", colnames(result), value = TRUE)
      do.call(
        rbind,
        lapply(adjusted_columns, function(adjusted_column) {
          do.call(
            rbind,
            lapply(sort(unique(membership_table$program_id)), function(id) {
              member_ids <- membership_table$transcript_id[
                membership_table$program_id == id
              ]
              result_rows <- match(member_ids, rownames(result))
              values <- result[[adjusted_column]][result_rows]
              data.frame(
                threshold = threshold_label,
                test = test_name,
                contrast = adjusted_column,
                program_id = id,
                program = if (id == -1L) {
                  "Unassigned"
                } else {
                  paste0("Program ", id)
                },
                n_isoforms = length(member_ids),
                n_tested = sum(!is.na(values)),
                n_FDR_05 = sum(values < FDR_CUTOFF, na.rm = TRUE),
                fraction_FDR_05 = mean(values < FDR_CUTOFF, na.rm = TRUE),
                stringsAsFactors = FALSE
              )
            })
          )
        })
      )
    })
  )
}

joint_program_test_support <- rbind(
  summarise_program_test_support(
    tests,
    "unthresholded",
    membership
  ),
  summarise_program_test_support(
    tests_effect,
    "1.5-fold",
    membership
  )
)
write.csv(
  joint_program_test_support,
  file.path(OUT, "joint_program_all_test_support.csv"),
  row.names = FALSE
)

support_plot_data <- joint_program_lineage_support[
  joint_program_lineage_support$program_id != -1L,
  ,
  drop = FALSE
]
support_plot_data$program <- factor(
  support_plot_data$program,
  levels = rev(paste0(
    "Program ",
    sort(unique(support_plot_data$program_id))
  ))
)
support_plot_data$lineage <- factor(
  support_plot_data$lineage,
  levels = lineage_names
)
support_plot_data$effect_label <- sprintf(
  "%d/%d",
  support_plot_data$n_association_FDR_1.5fold,
  support_plot_data$n_isoforms
)

support_plot <- ggplot(
  support_plot_data,
  aes(
    x = lineage,
    y = program,
    fill = median_scaled_start_to_end_change
  )
) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = effect_label), size = 2.8) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "Median scaled\nend - start"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Statistical support for each joint temporal program",
    subtitle = "Text: number passing lineage association FDR < 0.05 and 1.5-fold threshold / program size"
  ) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(
  file.path(OUT, "joint_program_lineage_statistical_support.pdf"),
  support_plot,
  width = 8.5,
  height = min(
    40,
    max(5, 0.35 * length(unique(support_plot_data$program_id)) + 2)
  )
)


# =============================================================================
# 12. SCALED FITTED-CURVE PROGRAM PLOT
# =============================================================================

say("\n[12] Plotting scaled program curves...")

n_lineages <- length(lineage_names)
stopifnot(ncol(fit_matrix) == N_POINTS * n_lineages)

curve_data <- do.call(
  rbind,
  lapply(seq_along(lineage_names), function(i) {
    columns <- ((i - 1) * N_POINTS + 1):(i * N_POINTS)
    data.frame(
      transcript_id = rep(rownames(fit_matrix), each = N_POINTS),
      lineage = lineage_names[i],
      relative_pseudotime = rep(
        seq(0, 1, length.out = N_POINTS),
        times = nrow(fit_matrix)
      ),
      scaled_expression = as.vector(
        t(fit_matrix[, columns, drop = FALSE])
      ),
      program_id = rep(
        cluster_labels[rownames(fit_matrix)],
        each = N_POINTS
      )
    )
  })
)

curve_data <- curve_data[curve_data$program_id != -1, , drop = FALSE]
curve_data$lineage <- factor(curve_data$lineage, levels = lineage_names)
curve_data$program <- factor(
  paste0("Program ", curve_data$program_id),
  levels = paste0(
    "Program ",
    sort(unique(curve_data$program_id))
  )
)

program_plot <- ggplot(
  curve_data,
  aes(
    x = relative_pseudotime,
    y = scaled_expression,
    colour = lineage
  )
) +
  geom_line(
    aes(group = interaction(transcript_id, lineage)),
    alpha = 0.045,
    linewidth = 0.25
  ) +
  stat_summary(
    aes(group = lineage),
    fun = mean,
    geom = "line",
    linewidth = 1.2
  ) +
  facet_wrap(~program, ncol = 4) +
  scale_colour_manual(values = lineage_colours) +
  labs(
    x = "Relative pseudotime",
    y = "Scaled fitted expression",
    colour = "Lineage",
    title = "Four-lineage temporal isoform-expression programs",
    subtitle = cluster_method
  ) +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "grey95", colour = "grey50"),
    legend.position = "right"
  )

ggsave(
  file.path(OUT, "joint_4lineage_temporal_program_scaled_curves.pdf"),
  program_plot,
  width = 12,
  height = min(
    48,
    max(
      7,
      2.4 * ceiling(length(unique(curve_data$program_id)) / 4)
    )
  )
)


# =============================================================================
# 13. FOUR-LINEAGE HEATMAPS GROUPED BY TEMPORAL PROGRAM
# =============================================================================

say("\n[13] Plotting grouped heatmaps...")

colnames(fit_matrix) <- unlist(
  lapply(lineage_names, function(lineage) {
    paste0(lineage, "_", seq_len(N_POINTS))
  }),
  use.names = FALSE
)

blend_lineage_colours <- function(members) {
  rgb_matrix <- grDevices::col2rgb(lineage_colours[members])
  grDevices::rgb(
    mean(rgb_matrix[1, ]),
    mean(rgb_matrix[2, ]),
    mean(rgb_matrix[3, ]),
    maxColorValue = 255
  )
}

lineage_combinations <- do.call(
  c,
  lapply(seq_along(lineage_names), function(k) {
    combn(lineage_names, k, simplify = FALSE)
  })
)
combination_labels <- vapply(
  lineage_combinations,
  paste,
  collapse = "+",
  FUN.VALUE = character(1)
)
combination_colours <- c(
  "None" = "#E5E5E5",
  setNames(
    vapply(
      lineage_combinations,
      blend_lineage_colours,
      FUN.VALUE = character(1)
    ),
    combination_labels
  )
)

draw_program_heatmap <- function(include_unassigned, output_file) {
  use_isoforms <- if (include_unassigned) {
    rownames(fit_matrix)
  } else {
    names(cluster_labels)[cluster_labels != -1]
  }
  
  if (length(use_isoforms) == 0) {
    warning("No isoforms available for heatmap: ", output_file)
    return(invisible(NULL))
  }
  
  heatmap_matrix <- fit_matrix[use_isoforms, , drop = FALSE]
  heatmap_membership <- membership[
    match(rownames(heatmap_matrix), membership$transcript_id),
    ,
    drop = FALSE
  ]
  
  program_sort <- heatmap_membership$program_id
  program_sort[program_sort == -1] <- Inf
  peak_position <- max.col(heatmap_matrix, ties.method = "first")
  row_order <- order(
    program_sort,
    heatmap_membership$associated_in,
    peak_position
  )
  
  heatmap_matrix <- heatmap_matrix[row_order, , drop = FALSE]
  heatmap_membership <- heatmap_membership[row_order, , drop = FALSE]
  
  finite_values <- abs(heatmap_matrix[is.finite(heatmap_matrix)])
  colour_limit <- as.numeric(quantile(finite_values, 0.98, na.rm = TRUE))
  if (!is.finite(colour_limit) || colour_limit == 0) colour_limit <- 1
  
  if (
    requireNamespace("ComplexHeatmap", quietly = TRUE) &&
    requireNamespace("circlize", quietly = TRUE)
  ) {
    present_association_groups <- unique(heatmap_membership$associated_in)
    present_effect_groups <- unique(heatmap_membership$effect_1.5x_in)
    
    missing_association_colours <- setdiff(
      present_association_groups,
      names(combination_colours)
    )
    missing_effect_colours <- setdiff(
      present_effect_groups,
      names(combination_colours)
    )
    if (
      length(missing_association_colours) > 0 ||
      length(missing_effect_colours) > 0
    ) {
      stop("Unexpected lineage-combination label in heatmap annotations.")
    }
    
    program_levels <- c(
      paste0(
        "Program ",
        sort(unique(heatmap_membership$program_id[
          heatmap_membership$program_id != -1
        ]))
      ),
      if (any(heatmap_membership$program_id == -1)) "Unassigned" else NULL
    )
    
    row_split <- factor(
      heatmap_membership$program,
      levels = program_levels
    )
    column_split <- factor(
      rep(lineage_names, each = N_POINTS),
      levels = lineage_names
    )
    
    row_annotation <- ComplexHeatmap::rowAnnotation(
      `Associated in` = heatmap_membership$associated_in,
      `>=1.5-fold in` = heatmap_membership$effect_1.5x_in,
      col = list(
        `Associated in` = combination_colours,
        `>=1.5-fold in` = combination_colours
      )
    )
    
    colour_function <- circlize::colorRamp2(
      c(-colour_limit, 0, colour_limit),
      c("#2166AC", "white", "#B2182B")
    )
    
    heatmap_object <- ComplexHeatmap::Heatmap(
      heatmap_matrix,
      name = "Scaled fitted\nexpression",
      col = colour_function,
      cluster_rows = FALSE,
      cluster_columns = FALSE,
      row_split = row_split,
      column_split = column_split,
      column_title = lineage_names,
      left_annotation = row_annotation,
      show_row_names = nrow(heatmap_matrix) <= 100,
      show_column_names = FALSE,
      row_title_rot = 0,
      row_gap = grid::unit(1, "mm"),
      column_gap = grid::unit(3, "mm"),
      use_raster = TRUE,
      raster_quality = 3
    )
    
    pdf(output_file, width = 14, height = 12)
    ComplexHeatmap::draw(
      heatmap_object,
      column_title = "Relative pseudotime"
    )
    dev.off()
  } else {
    warning(
      "ComplexHeatmap/circlize unavailable; producing ggplot2 fallback."
    )
    
    column_lineage <- rep(lineage_names, each = N_POINTS)
    column_time <- rep(
      seq(0, 1, length.out = N_POINTS),
      times = n_lineages
    )
    
    heatmap_long <- data.frame(
      transcript_id = rep(
        rownames(heatmap_matrix),
        times = ncol(heatmap_matrix)
      ),
      column_index = rep(
        seq_len(ncol(heatmap_matrix)),
        each = nrow(heatmap_matrix)
      ),
      value = as.vector(heatmap_matrix)
    )
    
    heatmap_long$lineage <- column_lineage[heatmap_long$column_index]
    heatmap_long$relative_pseudotime <-
      column_time[heatmap_long$column_index]
    heatmap_long$program <- heatmap_membership$program[
      match(heatmap_long$transcript_id, heatmap_membership$transcript_id)
    ]
    heatmap_long$program <- factor(
      heatmap_long$program,
      levels = unique(heatmap_membership$program)
    )
    heatmap_long$lineage <- factor(
      heatmap_long$lineage,
      levels = lineage_names
    )
    heatmap_long$transcript_id <- factor(
      heatmap_long$transcript_id,
      levels = rev(rownames(heatmap_matrix))
    )
    
    heatmap_plot <- ggplot(
      heatmap_long,
      aes(relative_pseudotime, transcript_id, fill = value)
    ) +
      geom_tile() +
      facet_grid(
        program ~ lineage,
        scales = "free_y",
        space = "free_y"
      ) +
      scale_fill_gradient2(
        low = "#2166AC",
        mid = "white",
        high = "#B2182B",
        midpoint = 0,
        limits = c(-colour_limit, colour_limit),
        oob = scales::squish,
        name = "Scaled fitted\nexpression"
      ) +
      labs(
        x = "Relative pseudotime",
        y = "Isoforms",
        title = "Four-lineage temporal isoform programs",
        subtitle = cluster_method
      ) +
      theme_minimal(base_size = 9) +
      theme(
        panel.spacing = grid::unit(1, "mm"),
        axis.text.y = if (nrow(heatmap_matrix) <= 100) {
          element_text(size = 3)
        } else {
          element_blank()
        },
        panel.grid = element_blank()
      )
    
    ggsave(
      output_file,
      heatmap_plot,
      width = 14,
      height = 14
    )
  }
  
  invisible(output_file)
}

assigned_heatmap_file <- file.path(
  OUT,
  "joint_4lineage_temporal_program_heatmap_assigned.pdf"
)
all_heatmap_file <- file.path(
  OUT,
  "joint_4lineage_temporal_program_heatmap_with_unassigned.pdf"
)

draw_program_heatmap(
  include_unassigned = FALSE,
  output_file = assigned_heatmap_file
)
draw_program_heatmap(
  include_unassigned = TRUE,
  output_file = all_heatmap_file
)


# =============================================================================
# 14. SAVE REUSABLE RESULTS
# =============================================================================

saveRDS(
  list(
    fit_matrix = fit_matrix,
    cluster_labels = cluster_labels,
    membership = membership,
    hits_unthresholded = hits_unthresholded,
    hits_effect = hits_effect,
    clustering_method = cluster_method,
    settings = list(
      FDR_CUTOFF = FDR_CUTOFF,
      L2FC_THRESHOLD = L2FC_THRESHOLD,
      N_POINTS = N_POINTS,
      MIN_CLUSTER_SIZE = MIN_CLUSTER_SIZE,
      CLUSTER_SEED = CLUSTER_SEED,
      lineage_names = lineage_names,
      selection_basis = selection_basis,
      n_candidates_before_cap = length(program_candidates),
      MAX_RSEC_ISOFORMS = MAX_RSEC_ISOFORMS
    )
  ),
  file.path(OUT, "joint_4lineage_temporal_programs.rds")
)

# =============================================================================
# 15. LINEAGE-SPECIFIC TEMPORAL PROGRAMS
# =============================================================================

# The tradeSeq GAM is not refitted here. Each isoform already has a fitted
# smooth for every lineage. This section independently selects the strongest
# lineage-associated isoforms, predicts only that lineage's fitted curves,
# and clusters them. Isoforms associated with multiple lineages can appear in
# more than one lineage-specific program analysis.

say("\n[15] Building independent lineage-specific temporal programs...")

scale_curve_rows <- function(curve_matrix) {
  row_centres <- rowMeans(curve_matrix, na.rm = TRUE)
  row_scales <- apply(curve_matrix, 1, stats::sd, na.rm = TRUE)
  row_scales[!is.finite(row_scales) | row_scales < 1e-8] <- 1
  scaled <- sweep(curve_matrix, 1, row_centres, FUN = "-")
  scaled <- sweep(scaled, 1, row_scales, FUN = "/")
  scaled[!is.finite(scaled)] <- 0
  scaled
}

describe_program_shape <- function(curve) {
  n <- length(curve)
  curve_range <- diff(range(curve, na.rm = TRUE))
  if (!is.finite(curve_range) || curve_range < 1e-8) return("Flat")
  
  time <- seq(0, 1, length.out = n)
  net_change <- curve[n] - curve[1]
  peak_index <- which.max(curve)
  trough_index <- which.min(curve)
  peak_prominence <- curve[peak_index] - max(curve[1], curve[n])
  trough_prominence <- min(curve[1], curve[n]) - curve[trough_index]
  rank_trend <- suppressWarnings(
    stats::cor(time, curve, method = "spearman", use = "complete.obs")
  )
  
  internal_peak <-
    time[peak_index] >= 0.15 && time[peak_index] <= 0.85 &&
    peak_prominence >= 0.25 * curve_range
  internal_trough <-
    time[trough_index] >= 0.15 && time[trough_index] <= 0.85 &&
    trough_prominence >= 0.25 * curve_range
  
  if (internal_peak && !internal_trough) return("Transient peak")
  if (internal_trough && !internal_peak) return("Transient dip")
  if (net_change >= 0.45 * curve_range || rank_trend >= 0.70) {
    return("Increasing")
  }
  if (net_change <= -0.45 * curve_range || rank_trend <= -0.70) {
    return("Decreasing")
  }
  "Complex"
}

cluster_lineage_programs <- function(
    curve_matrix,
    min_size,
    n_reduced_dims,
    ncores,
    seed,
    verbose = TRUE
) {
  # clusterExpressionPatterns() uses exactly this RSEC call after constructing
  # and row-scaling fitted curves across all lineages. Supplying one lineage's
  # curve matrix here preserves the native tradeSeq clustering engine while
  # changing only the biological scope of the clustering.
  reduced_dims <- min(
    n_reduced_dims,
    ncol(curve_matrix) - 1L,
    nrow(curve_matrix) - 1L
  )
  if (reduced_dims < 1L) {
    stop("Too few curves or pseudotime points for lineage-specific RSEC.")
  }
  
  rsec <- clusterExperiment::RSEC(
    t(curve_matrix),
    transFun = NULL,
    isCount = FALSE,
    reduceMethod = "PCA",
    nReducedDims = reduced_dims,
    minSizes = min_size,
    ncores = ncores,
    random.seed = seed,
    verbose = verbose
  )
  cluster <- as.integer(clusterExperiment::primaryCluster(rsec))
  names(cluster) <- rownames(curve_matrix)
  
  method <- "clusterExperiment::RSEC consensus"
  fallback_diagnostic <- NULL
  if (all(cluster == -1L)) {
    warning(
      "Lineage-specific RSEC assigned every isoform to -1; using a ",
      "clearly labelled average-linkage silhouette fallback."
    )
    curve_distance <- stats::dist(curve_matrix, method = "euclidean")
    curve_tree <- stats::hclust(curve_distance, method = "average")
    maximum_k <- min(10L, nrow(curve_matrix) - 1L)
    k_values <- 2:maximum_k
    fallback_diagnostic <- do.call(
      rbind,
      lapply(k_values, function(k) {
        labels <- stats::cutree(curve_tree, k = k)
        silhouette_result <- cluster::silhouette(labels, curve_distance)
        sizes <- table(labels)
        data.frame(
          k = k,
          mean_silhouette = mean(silhouette_result[, "sil_width"]),
          smallest_cluster = min(sizes),
          largest_cluster = max(sizes),
          stringsAsFactors = FALSE
        )
      })
    )
    eligible_k <- fallback_diagnostic$smallest_cluster >= min_size
    score <- if (any(eligible_k)) {
      ifelse(
        eligible_k,
        fallback_diagnostic$mean_silhouette,
        -Inf
      )
    } else {
      fallback_diagnostic$mean_silhouette
    }
    best_k <- fallback_diagnostic$k[which.max(score)]
    cluster <- as.integer(stats::cutree(curve_tree, k = best_k))
    names(cluster) <- rownames(curve_matrix)
    method <- paste0(
      "descriptive average-linkage hierarchical fallback; k = ",
      best_k
    )
  }
  
  cluster_sizes <- as.data.frame(table(cluster), stringsAsFactors = FALSE)
  colnames(cluster_sizes) <- c("program_id", "n_isoforms")
  cluster_sizes$program_id <- as.integer(
    as.character(cluster_sizes$program_id)
  )
  cluster_sizes$assigned <- cluster_sizes$program_id != -1L
  
  list(
    cluster = cluster,
    rsec = rsec,
    method = method,
    fallback_diagnostic = fallback_diagnostic,
    diagnostic = cluster_sizes,
    n_programs = length(unique(cluster[cluster != -1L])),
    n_unassigned = sum(cluster == -1L)
  )
}

lineage_program_results <- setNames(
  vector("list", length(lineage_names)),
  lineage_names
)
membership_tables <- list()
diagnostic_tables <- list()
representative_tables <- list()
curve_tables <- list()
summary_tables <- list()
boundary_tables <- list()
lineage_selection_tables <- list()
LINEAGE_RSEC_DIR <- file.path(OUT, "lineage_RSEC_checkpoints")
dir.create(LINEAGE_RSEC_DIR, recursive = TRUE, showWarnings = FALSE)

for (lineage_index in seq_along(lineage_names)) {
  lineage <- lineage_names[lineage_index]
  lineage_isoforms <- hits_effect[[lineage]]
  lineage_selection_basis <- "1.5-fold lineage association hits"
  lineage_test_table <- tests_effect$assoc
  if (length(lineage_isoforms) < 2L) {
    lineage_isoforms <- hits_unthresholded[[lineage]]
    lineage_selection_basis <- "unthresholded lineage association hits"
    lineage_test_table <- tests$assoc
  }
  lineage_isoforms <- lineage_isoforms[
    converged[lineage_isoforms] %in% TRUE
  ]
  lineage_fdr <- lineage_test_table[
    lineage_isoforms,
    assoc_padj_columns[[lineage]],
    drop = TRUE
  ]
  names(lineage_fdr) <- lineage_isoforms
  lineage_isoforms <- lineage_isoforms[order(lineage_fdr, na.last = TRUE)]
  all_lineage_isoforms <- lineage_isoforms
  if (length(lineage_isoforms) > MAX_LINEAGE_RSEC_ISOFORMS) {
    lineage_isoforms <- head(lineage_isoforms, MAX_LINEAGE_RSEC_ISOFORMS)
  }
  
  lineage_selection_tables[[lineage]] <- data.frame(
    lineage = lineage,
    transcript_id = all_lineage_isoforms,
    association_FDR = unname(lineage_fdr[all_lineage_isoforms]),
    included_in_lineage_RSEC = all_lineage_isoforms %in% lineage_isoforms,
    selection_basis = lineage_selection_basis,
    stringsAsFactors = FALSE
  )
  
  if (length(lineage_isoforms) < 2L) {
    warning("Skipping ", lineage, ": fewer than two associated isoforms.")
    next
  }
  
  prediction_matrix <- tradeSeq::predictSmooth(
    models = sce,
    gene = lineage_isoforms,
    nPoints = N_POINTS,
    tidy = FALSE
  )
  prediction_matrix <- as.matrix(prediction_matrix)
  if (ncol(prediction_matrix) != N_POINTS * length(lineage_names)) {
    stop(
      "Unexpected predictSmooth dimensions for ", lineage, ": ",
      nrow(prediction_matrix), " x ", ncol(prediction_matrix)
    )
  }
  lineage_columns <- ((lineage_index - 1L) * N_POINTS + 1L):(
    lineage_index * N_POINTS
  )
  lineage_curves <- prediction_matrix[
    lineage_isoforms,
    lineage_columns,
    drop = FALSE
  ]
  lineage_curves <- scale_curve_rows(lineage_curves)
  
  lineage_checkpoint_file <- file.path(
    LINEAGE_RSEC_DIR,
    paste0(lineage, "_RSEC_checkpoint.rds")
  )
  if (RESUME_FROM_CHECKPOINTS && file.exists(lineage_checkpoint_file)) {
    lineage_checkpoint <- readRDS(lineage_checkpoint_file)
    if (!identical(lineage_checkpoint$lineage_isoforms, lineage_isoforms)) {
      stop(
        "The ", lineage, " RSEC checkpoint does not match the current ",
        "selection. Move it or set RESUME_FROM_CHECKPOINTS to FALSE."
      )
    }
    clustering <- lineage_checkpoint$clustering
  } else {
    clustering <- cluster_lineage_programs(
      curve_matrix = lineage_curves,
      min_size = LINEAGE_PROGRAM_MIN_SIZE,
      n_reduced_dims = LINEAGE_PROGRAM_N_REDUCED_DIMS,
      ncores = N_CORES,
      seed = CLUSTER_SEED + 100L * lineage_index,
      verbose = TRUE
    )
    saveRDS(
      list(
        lineage = lineage,
        lineage_isoforms = lineage_isoforms,
        clustering = clustering
      ),
      lineage_checkpoint_file
    )
  }
  
  original_program <- clustering$cluster
  assigned_isoforms <- names(original_program)[original_program != -1L]
  if (length(assigned_isoforms) == 0L) {
    warning(
      "RSEC left every ", lineage, " isoform unassigned. ",
      "No lineage-specific program figure will be drawn for this lineage."
    )
    next
  }
  
  original_ids <- sort(unique(original_program[original_program != -1L]))
  original_centroids <- setNames(
    lapply(original_ids, function(id) {
      colMeans(lineage_curves[original_program == id, , drop = FALSE])
    }),
    original_ids
  )
  centroid_net_change <- vapply(
    original_centroids,
    function(curve) curve[length(curve)] - curve[1],
    numeric(1)
  )
  
  # P1 is the strongest increasing program; the final program is the
  # strongest decreasing program. This makes IDs reproducible and readable.
  original_order <- as.integer(names(sort(
    centroid_net_change,
    decreasing = TRUE
  )))
  program_map <- setNames(
    seq_along(original_order),
    as.character(original_order)
  )
  program_id <- rep(-1L, length(original_program))
  names(program_id) <- names(original_program)
  assigned <- original_program != -1L
  program_id[assigned] <- unname(
    program_map[as.character(original_program[assigned])]
  )
  program_ids <- sort(unique(program_id[program_id != -1L]))
  
  program_centroids <- setNames(
    lapply(program_ids, function(id) {
      colMeans(lineage_curves[program_id == id, , drop = FALSE])
    }),
    program_ids
  )
  program_shapes <- vapply(
    program_centroids,
    describe_program_shape,
    character(1)
  )
  
  annotation <- advantage_df[
    match(lineage_isoforms, advantage_df$transcript_id),
    ,
    drop = FALSE
  ]
  gene_symbol <- if ("gene_symbol" %in% colnames(annotation)) {
    annotation$gene_symbol
  } else {
    rep(NA_character_, length(lineage_isoforms))
  }
  is_novel <- if ("is_novel" %in% colnames(annotation)) {
    annotation$is_novel
  } else {
    rep(NA, length(lineage_isoforms))
  }
  
  lineage_membership <- data.frame(
    lineage = lineage,
    transcript_id = lineage_isoforms,
    program_id = as.integer(program_id[lineage_isoforms]),
    program = ifelse(
      program_id[lineage_isoforms] == -1L,
      "Unassigned",
      paste0(
        lineage,
        " P",
        as.integer(program_id[lineage_isoforms])
      )
    ),
    shape = ifelse(
      program_id[lineage_isoforms] == -1L,
      "Unassigned",
      unname(
        program_shapes[as.character(program_id[lineage_isoforms])]
      )
    ),
    association_fdr_pass = TRUE,
    effect_1.5x_pass = lineage_isoforms %in% hits_effect[[lineage]],
    clustering_method = clustering$method,
    gene_symbol = gene_symbol,
    is_novel = is_novel,
    stringsAsFactors = FALSE
  )
  
  representative_rows <- lapply(program_ids, function(id) {
    member_ids <- names(program_id)[program_id == id]
    member_curves <- lineage_curves[member_ids, , drop = FALSE]
    centroid <- program_centroids[[as.character(id)]]
    distance_to_centroid <- sqrt(
      rowSums(sweep(member_curves, 2, centroid, FUN = "-")^2)
    )
    representative_ids <- names(sort(distance_to_centroid))[
      seq_len(min(N_PROGRAM_REPRESENTATIVES, length(distance_to_centroid)))
    ]
    data.frame(
      lineage = lineage,
      program_id = id,
      shape = program_shapes[[as.character(id)]],
      representative_rank = seq_along(representative_ids),
      transcript_id = representative_ids,
      distance_to_centroid = unname(
        distance_to_centroid[representative_ids]
      ),
      stringsAsFactors = FALSE
    )
  })
  representatives <- do.call(rbind, representative_rows)
  representative_annotation <- lineage_membership[
    match(representatives$transcript_id, lineage_membership$transcript_id),
    c("transcript_id", "gene_symbol", "is_novel"),
    drop = FALSE
  ]
  representatives$gene_symbol <- representative_annotation$gene_symbol
  representatives$is_novel <- representative_annotation$is_novel
  representatives <- representatives[order(
    representatives$program_id,
    representatives$representative_rank
  ), , drop = FALSE]
  
  representative_labels <- vapply(program_ids, function(id) {
    representative_subset <- representatives[
      representatives$program_id == id,
      ,
      drop = FALSE
    ]
    labels <- ifelse(
      !is.na(representative_subset$gene_symbol) &
        nzchar(representative_subset$gene_symbol),
      representative_subset$gene_symbol,
      representative_subset$transcript_id
    )
    paste(unique(labels), collapse = ", ")
  }, character(1))
  names(representative_labels) <- program_ids
  
  program_sizes <- vapply(
    program_ids,
    function(id) sum(program_id == id),
    integer(1)
  )
  panel_labels <- setNames(
    paste0(
      lineage,
      " P",
      program_ids,
      " - ",
      unname(program_shapes[as.character(program_ids)]),
      " (n=",
      program_sizes,
      ")\n",
      unname(representative_labels[as.character(program_ids)])
    ),
    program_ids
  )
  
  curve_time <- seq(0, 1, length.out = N_POINTS)
  plot_curves <- lineage_curves[assigned_isoforms, , drop = FALSE]
  curve_long <- data.frame(
    lineage = lineage,
    transcript_id = rep(rownames(plot_curves), each = N_POINTS),
    relative_pseudotime = rep(curve_time, times = nrow(plot_curves)),
    scaled_fitted_expression = as.vector(t(plot_curves)),
    program_id = rep(
      as.integer(program_id[rownames(plot_curves)]),
      each = N_POINTS
    ),
    stringsAsFactors = FALSE
  )
  curve_long$panel <- unname(
    panel_labels[as.character(curve_long$program_id)]
  )
  
  curve_summary <- do.call(
    rbind,
    lapply(program_ids, function(id) {
      program_matrix <- lineage_curves[program_id == id, , drop = FALSE]
      data.frame(
        lineage = lineage,
        program_id = id,
        relative_pseudotime = curve_time,
        mean = colMeans(program_matrix),
        q25 = apply(
          program_matrix,
          2,
          stats::quantile,
          probs = 0.25,
          na.rm = TRUE
        ),
        q75 = apply(
          program_matrix,
          2,
          stats::quantile,
          probs = 0.75,
          na.rm = TRUE
        ),
        n_isoforms = nrow(program_matrix),
        shape = program_shapes[[as.character(id)]],
        panel = panel_labels[[as.character(id)]],
        stringsAsFactors = FALSE
      )
    })
  )
  
  peak_position <- max.col(plot_curves, ties.method = "first")
  ordering_table <- data.frame(
    transcript_id = rownames(plot_curves),
    program_id = as.integer(program_id[rownames(plot_curves)]),
    peak_position = peak_position,
    stringsAsFactors = FALSE
  )
  ordered_isoforms <- ordering_table$transcript_id[order(
    ordering_table$program_id,
    ordering_table$peak_position
  )]
  row_rank <- setNames(seq_along(ordered_isoforms), ordered_isoforms)
  curve_long$row_rank <- unname(row_rank[curve_long$transcript_id])
  
  ordered_program <- program_id[ordered_isoforms]
  ordered_sizes <- as.integer(table(factor(
    ordered_program,
    levels = program_ids
  )))
  boundaries <- head(cumsum(ordered_sizes), -1) + 0.5
  boundary_table <- data.frame(
    lineage = lineage,
    boundary = length(ordered_isoforms) + 1 - boundaries
  )
  
  diagnostic_assigned <- clustering$diagnostic$program_id != -1L
  clustering$diagnostic$program_id[diagnostic_assigned] <- unname(
    program_map[
      as.character(
        clustering$diagnostic$program_id[diagnostic_assigned]
      )
    ]
  )
  clustering$diagnostic <- clustering$diagnostic[order(
    !clustering$diagnostic$assigned,
    clustering$diagnostic$program_id
  ), , drop = FALSE]
  clustering$diagnostic$lineage <- lineage
  clustering$diagnostic$clustering_method <- clustering$method
  clustering$diagnostic <- clustering$diagnostic[, c(
    "lineage", "program_id", "n_isoforms", "assigned",
    "clustering_method"
  )]
  
  lineage_program_results[[lineage]] <- list(
    scaled_curves = lineage_curves,
    program_id = program_id,
    program_shapes = program_shapes,
    representatives = representatives,
    diagnostic = clustering$diagnostic,
    n_programs = clustering$n_programs,
    n_unassigned = clustering$n_unassigned,
    clustering_method = clustering$method,
    fallback_diagnostic = clustering$fallback_diagnostic,
    rsec = clustering$rsec
  )
  membership_tables[[lineage]] <- lineage_membership
  diagnostic_tables[[lineage]] <- clustering$diagnostic
  representative_tables[[lineage]] <- representatives
  curve_tables[[lineage]] <- curve_long
  summary_tables[[lineage]] <- curve_summary
  boundary_tables[[lineage]] <- boundary_table
  
  say(
    "    %-10s: %d associated isoforms -> %d programs; %d unassigned [%s]",
    lineage,
    length(lineage_isoforms),
    clustering$n_programs,
    clustering$n_unassigned,
    clustering$method
  )
}

lineage_program_selection <- do.call(rbind, lineage_selection_tables)
rownames(lineage_program_selection) <- NULL
write.csv(
  lineage_program_selection,
  file.path(OUT, "lineage_specific_RSEC_selection_manifest.csv"),
  row.names = FALSE
)

lineage_program_membership <- do.call(rbind, membership_tables)
lineage_program_diagnostics <- do.call(rbind, diagnostic_tables)
lineage_program_representatives <- do.call(rbind, representative_tables)
lineage_curve_plot_data <- do.call(rbind, curve_tables)
lineage_curve_summary <- do.call(rbind, summary_tables)
lineage_heatmap_boundaries <- do.call(rbind, boundary_tables)

rownames(lineage_program_membership) <- NULL
rownames(lineage_program_diagnostics) <- NULL
rownames(lineage_program_representatives) <- NULL
rownames(lineage_curve_plot_data) <- NULL
rownames(lineage_curve_summary) <- NULL
rownames(lineage_heatmap_boundaries) <- NULL

lineage_curve_plot_data$lineage <- factor(
  lineage_curve_plot_data$lineage,
  levels = lineage_names
)
lineage_curve_summary$lineage <- factor(
  lineage_curve_summary$lineage,
  levels = lineage_names
)
panel_levels <- unique(lineage_curve_plot_data$panel)
lineage_curve_plot_data$panel <- factor(
  lineage_curve_plot_data$panel,
  levels = panel_levels
)
lineage_curve_summary$panel <- factor(
  lineage_curve_summary$panel,
  levels = panel_levels
)

write.csv(
  lineage_program_membership,
  file.path(OUT, "separate_4lineage_temporal_program_membership.csv"),
  row.names = FALSE
)
write.csv(
  lineage_program_diagnostics,
  file.path(OUT, "separate_4lineage_program_RSEC_diagnostics.csv"),
  row.names = FALSE
)
write.csv(
  lineage_program_representatives,
  file.path(OUT, "separate_4lineage_program_representatives.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    results = lineage_program_results,
    membership = lineage_program_membership,
    diagnostics = lineage_program_diagnostics,
    representatives = lineage_program_representatives,
    curve_summary = lineage_curve_summary,
    settings = list(
      selection = paste0(
        "lineage-specific 1.5-fold associationTest FDR hits; fallback to ",
        "unthresholded hits if fewer than two; strongest hits retained up ",
        "to MAX_LINEAGE_RSEC_ISOFORMS"
      ),
      FDR_CUTOFF = FDR_CUTOFF,
      effect_annotation = L2FC_THRESHOLD,
      N_POINTS = N_POINTS,
      minimum_program_size = LINEAGE_PROGRAM_MIN_SIZE,
      n_reduced_dims = LINEAGE_PROGRAM_N_REDUCED_DIMS,
      MAX_LINEAGE_RSEC_ISOFORMS = MAX_LINEAGE_RSEC_ISOFORMS,
      clustering = paste0(
        "clusterExperiment::RSEC on each lineage's row-z-scored fitted ",
        "curves, matching the engine used by tradeSeq::",
        "clusterExpressionPatterns"
      )
    )
  ),
  file.path(OUT, "separate_4lineage_temporal_programs.rds")
)

# =============================================================================
# 16. CANDIDATE FIGURE 3 PANEL: LINEAGE-SPECIFIC PROGRAMS
# =============================================================================

say("\n[16] Plotting candidate Figure 3 lineage-program panel...")

lineage_heatmap_data <- lineage_curve_plot_data
lineage_heatmap_data$display_row <- ave(
  lineage_heatmap_data$row_rank,
  lineage_heatmap_data$lineage,
  FUN = function(value) max(value) + 1 - value
)

heatmap_panel <- ggplot(
  lineage_heatmap_data,
  aes(
    x = relative_pseudotime,
    y = display_row,
    fill = scaled_fitted_expression
  )
) +
  geom_raster() +
  geom_hline(
    data = lineage_heatmap_boundaries,
    aes(yintercept = boundary),
    colour = "white",
    linewidth = 0.35
  ) +
  facet_wrap(~lineage, nrow = 1, scales = "free_y") +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-2.5, 2.5),
    oob = scales::squish,
    name = "Scaled fitted\nexpression"
  ) +
  labs(
    x = "Relative pseudotime",
    y = "Associated isoforms ordered by program",
    title = "Lineage-specific temporal isoform programs",
    subtitle = paste0(
      "tradeSeq association FDR < ",
      FDR_CUTOFF,
      "; fitted curves clustered independently within each lineage"
    )
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    strip.background = element_rect(fill = "grey95", colour = "grey60"),
    legend.position = "right"
  )

curve_panel <- ggplot(
  lineage_curve_plot_data,
  aes(
    x = relative_pseudotime,
    y = scaled_fitted_expression,
    colour = lineage
  )
) +
  geom_line(
    aes(group = transcript_id),
    alpha = 0.055,
    linewidth = 0.25
  ) +
  geom_ribbon(
    data = lineage_curve_summary,
    aes(
      x = relative_pseudotime,
      ymin = q25,
      ymax = q75,
      group = panel,
      fill = lineage
    ),
    inherit.aes = FALSE,
    alpha = 0.16,
    colour = NA
  ) +
  geom_line(
    data = lineage_curve_summary,
    aes(
      x = relative_pseudotime,
      y = mean,
      colour = lineage,
      group = panel
    ),
    inherit.aes = FALSE,
    linewidth = 1.15
  ) +
  facet_wrap(~panel, ncol = 4, scales = "free_y") +
  scale_colour_manual(values = lineage_colours, drop = FALSE) +
  scale_fill_manual(values = lineage_colours, drop = FALSE) +
  labs(
    x = "Relative pseudotime",
    y = "Within-lineage scaled fitted expression",
    colour = "Lineage",
    fill = "Lineage",
    caption = paste0(
      "Thin lines: individual isoforms; thick line: program mean; ",
      "ribbon: interquartile range. Representative genes are named ",
      "in each strip. Programs are descriptive groups of statistically ",
      "associated isoforms; the membership table records the clustering method."
    )
  ) +
  theme_classic(base_size = 9) +
  theme(
    strip.text = element_text(size = 7.2, lineheight = 0.95),
    strip.background = element_rect(fill = "grey95", colour = "grey60"),
    legend.position = "none"
  )

figure3_lineage_program_panel <- heatmap_panel / curve_panel +
  patchwork::plot_layout(heights = c(0.9, 2.2)) +
  patchwork::plot_annotation(tag_levels = "A")

number_of_program_panels <- length(unique(lineage_curve_plot_data$panel))
ggsave(
  file.path(OUT, "Figure3_candidate_lineage_specific_isoform_programs.pdf"),
  figure3_lineage_program_panel,
  width = 15,
  height = min(
    48,
    max(10, 4 + 2.1 * ceiling(number_of_program_panels / 4))
  )
)

ggsave(
  file.path(OUT, "separate_4lineage_program_heatmaps.pdf"),
  heatmap_panel,
  width = 15,
  height = 8
)

# A paginated curve PDF remains readable even if the full-data RSEC analysis
# yields many programs. Each page contains at most twelve program summaries.
separate_curve_file <- file.path(
  OUT,
  "separate_4lineage_program_curves_paginated.pdf"
)
grDevices::pdf(separate_curve_file, width = 14, height = 10, onefile = TRUE)
for (lineage in lineage_names) {
  lineage_panels <- unique(as.character(
    lineage_curve_summary$panel[
      lineage_curve_summary$lineage == lineage
    ]
  ))
  page_index <- split(
    lineage_panels,
    ceiling(seq_along(lineage_panels) / 12)
  )
  for (page_panels in page_index) {
    page_curves <- lineage_curve_plot_data[
      lineage_curve_plot_data$lineage == lineage &
        as.character(lineage_curve_plot_data$panel) %in% page_panels,
      ,
      drop = FALSE
    ]
    page_summary <- lineage_curve_summary[
      lineage_curve_summary$lineage == lineage &
        as.character(lineage_curve_summary$panel) %in% page_panels,
      ,
      drop = FALSE
    ]
    page_curves$panel <- droplevels(page_curves$panel)
    page_summary$panel <- droplevels(page_summary$panel)
    
    page_plot <- ggplot(
      page_curves,
      aes(relative_pseudotime, scaled_fitted_expression)
    ) +
      geom_line(
        aes(group = transcript_id),
        colour = lineage_colours[[lineage]],
        alpha = 0.055,
        linewidth = 0.25
      ) +
      geom_ribbon(
        data = page_summary,
        aes(
          x = relative_pseudotime,
          ymin = q25,
          ymax = q75,
          group = panel
        ),
        inherit.aes = FALSE,
        fill = lineage_colours[[lineage]],
        alpha = 0.16
      ) +
      geom_line(
        data = page_summary,
        aes(
          x = relative_pseudotime,
          y = mean,
          group = panel
        ),
        inherit.aes = FALSE,
        colour = lineage_colours[[lineage]],
        linewidth = 1.15
      ) +
      facet_wrap(~panel, ncol = 3, scales = "free_y") +
      labs(
        x = "Relative pseudotime",
        y = "Within-lineage scaled fitted expression",
        title = paste0(lineage, " temporal isoform programs"),
        subtitle = paste0(
          "Thin lines: isoforms; thick line: mean; ribbon: IQR. ",
          "RSEC discovery set capped at ",
          MAX_LINEAGE_RSEC_ISOFORMS,
          " strongest hits."
        )
      ) +
      theme_classic(base_size = 9) +
      theme(
        strip.text = element_text(size = 7.2, lineheight = 0.95),
        strip.background = element_rect(fill = "grey95", colour = "grey60")
      )
    print(page_plot)
  }
}
grDevices::dev.off()

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT, "sessionInfo.txt")
)

say("\nCompleted four-lineage full-isoform analysis.")
say("    -> %s", OUT)
say("    -> full_sce_4lineage_all_isoforms.rds")
say("    -> full_tests_4lineage_all_isoforms.rds")
say("    -> joint_4lineage_RSEC_checkpoint.rds")
say("    -> joint_4lineage_temporal_program_scaled_curves.pdf")
say("    -> joint_4lineage_temporal_program_heatmap_assigned.pdf")
say("    -> joint_4lineage_temporal_program_heatmap_with_unassigned.pdf")
say("    -> joint_4lineage_temporal_program_membership.csv")
say("    -> joint_program_lineage_statistical_support.pdf")
say("    -> separate_4lineage_temporal_programs.rds")
say("    -> separate_4lineage_temporal_program_membership.csv")
say("    -> separate_4lineage_program_heatmaps.pdf")
say("    -> separate_4lineage_program_curves_paginated.pdf")
say("    -> Figure3_candidate_lineage_specific_isoform_programs.pdf")
