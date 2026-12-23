# ============================================================================
# Reference mapping: organoid scRNA-seq onto Uzquiano et al. 2022 URD tree
# ============================================================================
#
# PURPOSE
# -------
# Project a query organoid scRNA-seq dataset onto the URD trajectory tree from
# Uzquiano et al. (Cell, 2022) "Proper acquisition of cell class identity in
# organoids allows definition of fate specification programs of the human
# cerebral cortex" (PMID 36179669). The published URD object (Figure 6B) is
# used as a frozen reference scaffold: pseudotime, branch identity, soft
# branch (tip-walk) probabilities, and tree-layout coordinates are transferred
# from URD reference cells to query cells via kNN in a shared PCA space.
#
# The query data here is dorsal forebrain organoids (PGP1 line, three
# timepoints: 1, 3, 6 months) but the script is general for any cortical
# organoid scRNA-seq dataset using a similar dorsal forebrain protocol.
#
# CRITICAL CONTEXT FOR FUTURE SESSIONS
# ====================================
# This script encodes hard-won lessons from extensive debugging. Read these
# before changing anything; many "obvious" simplifications break things.
#
# 1. WHY REFERENCE MAPPING (NOT INTEGRATION)
#    ---------------------------------------
#    The published URD tree IS our scaffold. We do NOT want to rebuild a
#    joint trajectory; we want query cells placed onto Uzquiano's tree as
#    published. So we use one-sided projection (query into frozen reference
#    PCA space), not Seurat IntegrateData / Harmony joint integration.
#
# 2. WHY SEURAT'S FindTransferAnchors / MapQuery FAILED
#    --------------------------------------------------
#    First attempt: Seurat v5 FindTransferAnchors() + MapQuery() on the
#    URD-derived reference Seurat object. Result: only 313 anchors found
#    for 9.5k query cells (we'd want >3000). Switching variable feature
#    set from Seurat's vst to URD's published var.genes lifted this to
#    ~533 — still too few. Anchor scores themselves were OK (median ~0.55),
#    so it wasn't anchor quality, it was anchor *quantity*. CCA-based anchor
#    finding requires shared variable-feature structure, which the two
#    datasets don't have enough of.
#
# 3. WHY SYMPHONY ALSO FAILED (ON ITS OWN)
#    -------------------------------------
#    Symphony uses soft-cluster mixture models — more robust to feature-set
#    differences than CCA. Built the reference with line_id as harmony
#    batch variable. Mapping ran cleanly but produced badly off-manifold
#    projections: query cells crammed into a small region, transferred
#    pseudotime collapsed to range [0.16, 0.41] regardless of timepoint
#    (1m, 3m and 6m all mapped to the same pseudotime band), and almost
#    everything got called CPN.
#
# 4. THE ROOT CAUSE: PER-GENE EXPRESSION MAGNITUDE MISMATCH
#    ------------------------------------------------------
#    Both datasets are properly log1p-normalized (ref via URD's median-UMI
#    normalization, query via Seurat NormalizeData). Both have data values
#    in [0, ~12]. BUT per-gene means and SDs differ by 2–5x at matched cell
#    types: e.g., reference aRG SOX2 mean = 5.49 vs query aRG SOX2 mean =
#    1.07. This is not a bug in either pipeline — it's a real chemistry/
#    depth/protocol-related difference. Reference data was generated with
#    different chemistry mix and different sequencing depth distribution
#    than the query.
#
#    Consequence: when the reference's ScaleData parameters (per-feature
#    means + SDs) are applied to query data, query PCA scores come out
#    systematically smaller in magnitude than reference PCA scores. Query
#    cells project into a shrunken corner of latent space rather than
#    spreading across the full reference manifold. Both Seurat anchors and
#    Symphony hit this issue.
#
# 5. THE FIX: PER-GENE SCALE MATCHING BEFORE PROJECTION
#    --------------------------------------------------
#    For each gene g:
#       query_g_matched = (query_g - mean(query_g)) / sd(query_g)
#                         * sd(ref_g) + mean(ref_g)
#    This z-scores the query within itself (preserving relative cell-cell
#    ranking, which we verified is correct) then rescales to match the
#    reference's per-gene distribution. After this transform, ScaleData
#    parameters from the reference apply correctly to the query. Query PC
#    ranges then span the full reference range. This is a heuristic, not
#    a principled normalization — for a publication-grade alternative
#    use scArches (deep latent net via Python). For our purposes the
#    heuristic produces biologically valid mapping; we validated against
#    >70% marker-gene-vs-pseudotime correlations passing expected signs.
#
# 6. THE NA-AS-ZERO RULE FOR URD WALK TRANSFER
#    -----------------------------------------
#    URD's pseudotime matrix has columns "1", "2", "3", "4" — these are
#    walk visitation frequencies for each tip. Cells not visited by a
#    given walk have NA values. Initial implementation transferred each
#    walk separately, dropping NA neighbors per walk — this caused walks
#    to be transferred from different reference subsets, breaking
#    cross-walk comparability (CFuPN-walk only "sees" CFuPN-near
#    neighbors, etc.). Result: query CFuPN cells got assigned CPN, query
#    CPN got CFuPN — systematic swap (21% accuracy).
#
#    Correct method: treat NA as 0 (a cell not visited by a walk has
#    visitation frequency = 0), then use the SAME 30 neighbors per query
#    cell to transfer all 4 walks. This makes walks comparable across
#    columns. After fix: 88.6% accuracy on cells with known lineage.
#
# 7. THE TIP-COLUMN-TO-FATE MAPPING (verified directly)
#    --------------------------------------------------
#    URD's pseudotime[,c("1","2","3","4")] columns correspond to:
#       Column "1" -> tip cluster 1 -> Astroglia
#       Column "2" -> tip cluster 2 -> CFuPN
#       Column "3" -> tip cluster 3 -> CPN
#       Column "4" -> tip cluster 4 -> Glial precursors
#
#    URD's tree.layout has tips at tree_x positions:
#       tree_x ~= 1  -> CFuPN tip
#       tree_x ~= 2  -> CPN tip
#       tree_x ~= 3  -> Astroglia tip
#       tree_x ~= 4  -> Glial precursors tip
#    (tree_x is layout-driven, not by tip ID — verify with median tree_x
#    per cell type before labeling figures.)
#
# 8. KNOWN LIMITATION: GlialPrec recall is poor
#    -------------------------------------------
#    Reference has only 525 Glial precursor cells, walks for tip 4 are
#    weak/diffuse. Query oligo progenitor cells often map to Astroglia
#    branch instead. Precision is high (when called, correct), recall is
#    low. This is data-driven, not a method bug.
#
# 9. INTERNEURONS, CORTICAL HEM, SUBCORTICAL ARE OUT OF SCOPE
#    --------------------------------------------------------
#    *** CRITICAL — read before interpreting any tree figure ***
#
#    The URD tree was built ONLY on dorsal cortical lineages (aRG, oRG, IP,
#    CFuPN, CPN, Astroglia, Glial precursors). The Uzquiano paper explicitly
#    excluded the following cell types from URD even though they're present
#    in the broader scRNA-seq atlas:
#       - Interneurons (originate from ventral telencephalon, not dorsal cortex)
#       - Cortical hem (CH)
#       - Subcortical progenitors
#       - Cajal-Retzius cells
#       - "Unspecified PN" (the metabolically-compromised population)
#
#    When query cells of these types are projected, they get mapped to
#    "nearest available dorsal cortical reference cells" — which is
#    biologically meaningless. They typically:
#       - Land in the inter-branch white space ("walking through gaps")
#       - Show low branch confidence (probabilities diffuse across all 4 tips)
#       - Cluster at mid-pseudotime regardless of their actual maturity
#       - Inflate the count of "transitional" cells in trajectory plots
#
#    EMPIRICAL EXAMPLE from this query (PGP1 organoids, 1m/3m/6m):
#    of ~915 cells in the inter-branch "bridge" region of 6m organoids,
#    760 (83%) were Immature INs being misplaced. Without filtering,
#    interneurons created the false impression of a large bipotent
#    progenitor population in 6m organoids.
#
#    ALWAYS filter these out before tree projection plots and trajectory
#    analysis. Step 11 of this script does this via `urd_in_scope` flag.
#    Do NOT skip it. We KEEP the cells in the query Seurat object (their
#    transferred labels are saved for completeness) but mark them for
#    exclusion from any URD-based interpretation.
#
#    Genuinely non-cortical cells (neural crest, unknown) ARE filtered
#    earlier (step 4) — they shouldn't even reach the projection step.
#
# 10. WHY URD's @count.data IS EMPTY
#     ------------------------------
#     The shared URD object has only @logupx.data (log-normalized) populated.
#     @count.data has dim 0. This is normal for shared trajectory objects.
#     We work entirely with log-normalized values; raw counts aren't needed
#     for projection.
#
# OUTPUT FILES (saved to out_dir)
# -------------------------------
#   ref_seurat_uzquiano_filtered.rds       - filtered reference Seurat
#   query_seurat_filtered.rds              - filtered query Seurat
#   ref_seurat_with_pca_umap.rds           - reference with PCA + UMAP built
#   query_seurat_FINAL.rds                 - fully annotated query (all cells,
#                                            filter on urd_in_scope for analysis)
#   query_on_urd_tree_FINAL.pdf/.png       - tree projection (in-scope only)
#   query_on_urd_tree_with_out_of_scope.pdf - same plot showing what was excluded
#   pseudotime_by_age_per_branch_FINAL.pdf - validation violin plot (in-scope)
#   marker_validation_correlations.csv     - marker validation table
#
# DEPENDENCIES
# ------------
#   R packages: Seurat (v5), URD, FNN, ggplot2, patchwork, dplyr
#   Reference URD object: published with Uzquiano et al. 2022,
#     Atlas_Uzquiano2022_URD_Object_Fig6.rds
#
# ============================================================================


# =============================================================================
# 0. SETUP — Paths and packages
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(URD)
  library(FNN)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

set.seed(2025)

# --- USER PATHS — adjust these to your environment -----------------------------
# Reference URD .rds (provided by Uzquiano et al.):
urd_path <- "data/atlas/Atlas_Uzquiano2022_URD_Object_Fig6.rds"

# Output directory:
out_dir  <- "output/uzquiano_label_transfer_new"

# Query Seurat object — must be log-normalized in `data` layer, raw counts in
# `counts` layer, with metadata columns: time_point (e.g. "one_month",
# "three_month", "six_month"), celltype (granular cell type annotation),
# lineage (broad annotation), and any other cols you want preserved.
# Replace with however you load yours; the chunk below assumes it's already in
# memory as `merged_cortex`.
# query_path <- "/path/to/your/merged_query_seurat.rds"
# merged_cortex <- readRDS(query_path)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# =============================================================================
# 1. LOAD AND INSPECT URD REFERENCE
# =============================================================================
# The URD object is an S4 with custom slots. Key slots we'll use:
#   @logupx.data     - log-normalized expression (genes x cells, dgCMatrix)
#   @group.ids       - per-cell metadata: age, FinalName, segment, tip.clusters
#   @pseudotime      - matrix with cols "pseudotime", "1", "2", "3", "4"
#                      where "pseudotime" is unified pseudotime and "1"-"4"
#                      are per-tip walk visitation frequencies
#   @tree$cell.layout - per-cell tree position (x, y) for plotting
#   @tree$tree.layout - tree skeleton segments (x1, y1, x2, y2)
#   @var.genes       - URD's 2000 variable genes used to build the trajectory

cat("Loading URD reference...\n")
urd_ref <- readRDS(urd_path)

cat("URD reference loaded:\n")
cat("  N cells:", ncol(urd_ref@logupx.data), "\n")
cat("  N genes:", nrow(urd_ref@logupx.data), "\n")
cat("  Ages:    ", paste(sort(unique(urd_ref@group.ids$age)), collapse = ", "), "\n")


# =============================================================================
# 2. FILTER REFERENCE — Drop 23-day cells (heavy non-cortical contamination)
# =============================================================================
# 23-day timepoint contains 25-60% non-cortical cells (midbrain, hindbrain,
# neural crest, etc. per the paper). These are not in the URD tree's scope
# and would only contribute noise to the projection. Keep all 1m+ timepoints
# for trajectory continuity even if your query doesn't span them all.

ref_keep_cells <- rownames(urd_ref@group.ids)[urd_ref@group.ids$age != "23days"]
cat("Reference filtering: dropping 23-day cells, keeping",
    length(ref_keep_cells), "of", nrow(urd_ref@group.ids), "cells\n")


# =============================================================================
# 3. BUILD REFERENCE SEURAT OBJECT FROM URD
# =============================================================================
# Note: URD's @count.data is empty (shared objects strip raw counts to save
# space). We build Seurat using @logupx.data as both counts and data, then
# overwrite the data layer explicitly so Seurat treats it as already-normalized.
# We never call NormalizeData on this object — values would be re-logged.

ref_lognorm <- urd_ref@logupx.data[, ref_keep_cells]

ref_meta <- data.frame(
  cell_id              = ref_keep_cells,
  age                  = urd_ref@group.ids[ref_keep_cells, "age"],
  cell_type            = urd_ref@group.ids[ref_keep_cells, "FinalName"],
  segment              = urd_ref@group.ids[ref_keep_cells, "segment"],
  tip_cluster          = urd_ref@group.ids[ref_keep_cells, "tip.clusters"],
  line_id              = urd_ref@group.ids[ref_keep_cells, "orig.ident"],
  pseudotime           = urd_ref@pseudotime[ref_keep_cells, "pseudotime"],
  walk_tip1_astroglia  = urd_ref@pseudotime[ref_keep_cells, "1"],
  walk_tip2_CFuPN      = urd_ref@pseudotime[ref_keep_cells, "2"],
  walk_tip3_CPN        = urd_ref@pseudotime[ref_keep_cells, "3"],
  walk_tip4_GlialPrec  = urd_ref@pseudotime[ref_keep_cells, "4"],
  row.names            = ref_keep_cells
)

ref_seurat <- CreateSeuratObject(
  counts    = ref_lognorm,                # placeholder — we overwrite below
  meta.data = ref_meta,
  project   = "Uzquiano2022_URDref"
)
LayerData(ref_seurat, assay = "RNA", layer = "data") <- ref_lognorm

# Sanity check that data layer is in expected log-normalized range
ref_data_max <- max(LayerData(ref_seurat, layer = "data")[, 1:100])
stopifnot("Reference data layer not log-normalized?" = ref_data_max < 20)
cat("Reference Seurat built:", ncol(ref_seurat), "cells,",
    nrow(ref_seurat), "genes. Data range OK (max =", round(ref_data_max, 2), ")\n")

saveRDS(ref_seurat, file.path(out_dir, "ref_seurat_uzquiano_filtered.rds"))


# =============================================================================
# 4. FILTER AND PREPARE QUERY
# =============================================================================
# Drop genuinely non-cortical cells (neural crest, unknown). Keep CH (cortical
# hem), Cajal-Retzius, Preplate/Subplate — these are cortical lineages even if
# the URD tree doesn't have explicit homes for them. They'll get mapped to
# nearest cortical reference cells.
#
# Harmonize timepoint labels so query "age" matches reference age values.

# Filter
cells_to_drop <- merged_cortex@meta.data$celltype %in%
  c("pre-delaminating Neural Crest", "Unknown")

query_seurat <- subset(merged_cortex,
                       cells = colnames(merged_cortex)[!cells_to_drop])

# Harmonize age label
query_seurat$age <- dplyr::recode(
  query_seurat$time_point,
  "one_month"   = "1m",
  "three_month" = "3m",
  "six_month"   = "6m"
)

cat("Query filtering: kept", ncol(query_seurat), "of",
    ncol(merged_cortex), "cells\n")
cat("Query age distribution:\n")
print(table(query_seurat$age))

saveRDS(query_seurat, file.path(out_dir, "query_seurat_filtered.rds"))


# =============================================================================
# 5. VARIABLE FEATURES AND GENE INTERSECTION
# =============================================================================
# Use URD's published 2000 variable genes intersected with genes present in
# the query. URD's var.genes were chosen to capture trajectory dynamics —
# they're the right feature set for projection onto the URD tree.
# (Seurat's vst-selected variable features on this reference picks up batch/
# line variance and gives lower overlap with query VF; URD VF gives better
# anchors and more biologically meaningful projection.)

# Find variable features in query (used for diagnostic only)
query_seurat <- FindVariableFeatures(query_seurat, nfeatures = 2000, verbose = FALSE)

# Use URD's var.genes ∩ shared genes for projection
shared_genes  <- intersect(rownames(ref_seurat), rownames(query_seurat))
urd_vf_shared <- intersect(urd_ref@var.genes, shared_genes)

cat("Shared genes:", length(shared_genes), "\n")
cat("URD var.genes ∩ shared:", length(urd_vf_shared), "\n")

VariableFeatures(ref_seurat) <- urd_vf_shared


# =============================================================================
# 6. SCALE AND PCA THE REFERENCE (frozen scaffold)
# =============================================================================
# This is the projection target. Once built, we never modify it.
# return.model=TRUE on RunUMAP keeps the uwot model so MapQuery could project
# into UMAP space (we don't end up using MapQuery, but the saved model is
# still useful if you want to extend later).

cat("Scaling reference...\n")
ref_seurat <- ScaleData(ref_seurat, features = urd_vf_shared, verbose = FALSE)

cat("Running PCA on reference...\n")
ref_seurat <- RunPCA(ref_seurat, features = urd_vf_shared,
                     npcs = 50, verbose = FALSE)

n_pcs <- 30  # 30 PCs covers ~92% variance for this dataset
cat("Building reference UMAP using", n_pcs, "PCs...\n")
ref_seurat <- RunUMAP(ref_seurat, dims = 1:n_pcs,
                      return.model = TRUE, verbose = FALSE)
ref_seurat <- FindNeighbors(ref_seurat, dims = 1:n_pcs, verbose = FALSE)

saveRDS(ref_seurat, file.path(out_dir, "ref_seurat_with_pca_umap.rds"))


# =============================================================================
# 7. SCALE-MATCHED PROJECTION OF QUERY INTO REFERENCE PCA
# =============================================================================
# THIS IS THE CRITICAL STEP. See header note #5 for full explanation.
# Standard projection (centering query with reference means/SDs, then matrix-
# multiplying by reference PCA loadings) FAILS because per-gene magnitudes
# differ between datasets — query PCs come out compressed.
#
# Fix: for each gene, z-score the query within itself, then rescale to the
# reference's per-gene mean and SD. After this, query data is on the same
# per-gene distribution as the reference, and reference scaling/PCA loadings
# project it correctly.

cat("Computing per-gene scale-matching transform...\n")

# Get expression on URD VF in both
ref_data_proj   <- LayerData(ref_seurat,   layer = "data")[urd_vf_shared, ]
query_data_proj <- LayerData(query_seurat, layer = "data")[urd_vf_shared, ]

# Per-gene stats
ref_gene_mean   <- rowMeans(ref_data_proj)
ref_gene_sd     <- apply(ref_data_proj, 1, sd)
query_gene_mean <- rowMeans(query_data_proj)
query_gene_sd   <- apply(query_data_proj, 1, sd)

# Apply per-gene matching: z-score query within itself, rescale to ref dist
query_dense   <- as.matrix(query_data_proj)
query_sd_safe <- pmax(query_gene_sd, 1e-6)  # avoid /0 for zero-SD genes

query_matched <- sweep(query_dense,   1, query_gene_mean, "-")
query_matched <- sweep(query_matched, 1, query_sd_safe,   "/")
query_matched <- sweep(query_matched, 1, ref_gene_sd,     "*")
query_matched <- sweep(query_matched, 1, ref_gene_mean,   "+")

# Now apply reference's standard scaling (z-score with ref params)
query_scaled <- sweep(query_matched, 1, ref_gene_mean, "-")
query_scaled <- sweep(query_scaled,  1, ref_gene_sd,   "/")
query_scaled[!is.finite(query_scaled)] <- 0

# Project: align gene order with PCA loadings (loadings drop zero-variance
# genes, so query may have features the loadings don't include)
ref_loadings         <- Loadings(ref_seurat, reduction = "pca")[, 1:n_pcs]
common_features      <- rownames(ref_loadings)
query_scaled_aligned <- query_scaled[common_features, ]
stopifnot(all(rownames(query_scaled_aligned) == rownames(ref_loadings)))

# Matrix multiplication: cells x features %*% features x PCs = cells x PCs
query_pca_matched <- t(query_scaled_aligned) %*% ref_loadings
colnames(query_pca_matched) <- paste0("PC_", 1:n_pcs)

cat("Query projected. PC1 range:", round(range(query_pca_matched[, 1]), 1),
    "(ref:", round(range(Embeddings(ref_seurat, 'pca')[, 1]), 1), ")\n")


# =============================================================================
# 8. kNN IN SHARED PCA SPACE — find reference neighbors for each query cell
# =============================================================================
# k = 30 is generous; gives stable weighted averages without crossing too far
# beyond local neighborhoods. Distance-weighted Gaussian kernel for downstream
# label transfer (closer neighbors get higher weight; bandwidth = median
# distance for adaptive scaling).

cat("Finding 30 nearest reference neighbors per query cell...\n")
ref_pca     <- Embeddings(ref_seurat, reduction = "pca")[, 1:n_pcs]
knn_matched <- get.knnx(data = ref_pca, query = query_pca_matched, k = 30)

cat("kNN distance summary:\n"); print(summary(as.vector(knn_matched$nn.dist)))

# Build distance-weighted kernel
sigma   <- median(knn_matched$nn.dist)
weights <- exp(-(knn_matched$nn.dist^2) / (2 * sigma^2))
weights <- weights / rowSums(weights)


# =============================================================================
# 9. TRANSFER LABELS — pseudotime, cell type, walks (with NA-as-zero)
# =============================================================================
# Critical: see header note #6. For walks specifically, NA values mean
# "this cell was not visited by walks targeting this tip" = visitation
# frequency 0. Replace NA with 0 BEFORE transfer, then use the SAME 30
# neighbors per query cell for all 4 walks. This keeps walks comparable.

# 9a. Pseudotime (no NAs in unified pseudotime)
cat("Transferring pseudotime...\n")
ref_pseudotime    <- ref_seurat$pseudotime
matched_pseudotime <- numeric(nrow(query_pca_matched))
for (i in seq_len(nrow(query_pca_matched))) {
  matched_pseudotime[i] <- sum(weights[i, ] * ref_pseudotime[knn_matched$nn.index[i, ]])
}
query_seurat$matched_pseudotime <- matched_pseudotime

# 9b. Tip walks (NA-as-zero method) — produces soft branch probabilities
cat("Transferring tip walks (NA = 0 method)...\n")
walk_label_map <- list(
  walk_tip1_astroglia = "Astroglia",
  walk_tip2_CFuPN     = "CFuPN",
  walk_tip3_CPN       = "CPN",
  walk_tip4_GlialPrec = "GlialPrec"
)

for (lbl in names(walk_label_map)) {
  ref_vals_zeroed <- ref_seurat@meta.data[[lbl]]
  ref_vals_zeroed[is.na(ref_vals_zeroed)] <- 0   # NA -> 0
  
  transferred <- numeric(nrow(query_pca_matched))
  for (i in seq_len(nrow(query_pca_matched))) {
    transferred[i] <- sum(weights[i, ] * ref_vals_zeroed[knn_matched$nn.index[i, ]])
  }
  query_seurat[[paste0("matched_", lbl)]] <- transferred
}

# 9c. Soft branch probabilities + hard branch assignment
walk_cols       <- paste0("matched_", names(walk_label_map))
walk_matrix     <- as.matrix(query_seurat@meta.data[, walk_cols])
walk_sums       <- rowSums(walk_matrix)
walk_sums[walk_sums == 0] <- 1
branch_probs    <- walk_matrix / walk_sums
colnames(branch_probs) <- paste0("prob_", unname(unlist(walk_label_map)))

for (j in seq_len(ncol(branch_probs))) {
  query_seurat[[colnames(branch_probs)[j]]] <- branch_probs[, j]
}

branch_label_order <- unname(unlist(walk_label_map))
query_seurat$branch_assignment <- branch_label_order[apply(branch_probs, 1, which.max)]
query_seurat$branch_max_prob   <- apply(branch_probs, 1, max)

# 9d. Categorical: cell type and segment (with confidence scores)
cat("Transferring cell type and segment...\n")
for (lbl in c("cell_type", "segment")) {
  ref_vals <- as.character(ref_seurat@meta.data[[lbl]])
  
  pred       <- character(nrow(query_pca_matched))
  confidence <- numeric(nrow(query_pca_matched))
  
  for (i in seq_len(nrow(query_pca_matched))) {
    neighbor_vals <- ref_vals[knn_matched$nn.index[i, ]]
    neighbor_wts  <- weights[i, ]
    valid <- !is.na(neighbor_vals)
    
    if (sum(valid) == 0) {
      pred[i] <- NA; confidence[i] <- 0; next
    }
    vt <- tapply(neighbor_wts[valid], neighbor_vals[valid], sum)
    pred[i]       <- names(vt)[which.max(vt)]
    confidence[i] <- max(vt) / sum(vt)
  }
  
  query_seurat[[paste0("matched_", lbl)]]      <- pred
  query_seurat[[paste0("matched_", lbl, "_conf")]] <- confidence
}

# 9e. Tree coordinates (NA-aware: skip ref cells that aren't on the tree)
cat("Projecting onto URD tree layout...\n")
ref_tree_layout_kept <- urd_ref@tree$cell.layout[colnames(ref_seurat), ]
ref_tree_x <- ref_tree_layout_kept$x
ref_tree_y <- ref_tree_layout_kept$y
ref_has_tree_pos <- !is.na(ref_tree_x) & !is.na(ref_tree_y)

query_tree_x <- numeric(nrow(query_pca_matched))
query_tree_y <- numeric(nrow(query_pca_matched))

for (i in seq_len(nrow(query_pca_matched))) {
  neighbor_idx <- knn_matched$nn.index[i, ]
  neighbor_wts <- weights[i, ]
  valid <- ref_has_tree_pos[neighbor_idx]
  
  if (sum(valid) == 0) {
    query_tree_x[i] <- NA; query_tree_y[i] <- NA
  } else {
    w <- neighbor_wts[valid] / sum(neighbor_wts[valid])
    query_tree_x[i] <- sum(w * ref_tree_x[neighbor_idx][valid])
    query_tree_y[i] <- sum(w * ref_tree_y[neighbor_idx][valid])
  }
}
query_seurat$tree_x <- query_tree_x
query_seurat$tree_y <- query_tree_y


# =============================================================================
# 10. VALIDATION — Do transferred labels match expected biology?
# =============================================================================

# 10a. Branch assignment vs query cell type annotation (where available)
celltype_to_branch <- c(
  "CFuPNs"            = "CFuPN",
  "Newborn CFuPNs"    = "CFuPN",
  "DL PNs"            = "CFuPN",
  "Newborn DL PNs"    = "CFuPN",
  "CPNs"              = "CPN",
  "Newborn CPNs"      = "CPN",
  "Astroglia"         = "Astroglia",
  "oRG/Astroglia"     = "Astroglia",
  "Oligo progenitors" = "GlialPrec"
)
query_seurat$expected_branch <- unname(celltype_to_branch[query_seurat$celltype])

m  <- !is.na(query_seurat$expected_branch)
cm <- table(expected = query_seurat$expected_branch[m],
            assigned = query_seurat$branch_assignment[m])
cat("\n=== Confusion matrix: expected (from celltype) vs assigned ===\n")
print(cm)
common_branches <- intersect(rownames(cm), colnames(cm))
diag_sum <- sum(sapply(common_branches, function(b) cm[b, b]))
cat(sprintf("Accuracy: %.1f%% (%d / %d)\n",
            100 * diag_sum / sum(cm), diag_sum, sum(cm)))

# 10b. Marker correlations vs transferred pseudotime (within branches)
markers_to_validate <- list(
  SOX2     = list(pattern = "early",          lineages = "all"),
  VIM      = list(pattern = "early",          lineages = "all"),
  HES1     = list(pattern = "early",          lineages = "all"),
  PAX6     = list(pattern = "early",          lineages = "all"),
  NEUROD2  = list(pattern = "late",           lineages = c("CFuPN", "CPN")),
  STMN2    = list(pattern = "late",           lineages = c("CFuPN", "CPN")),
  BCL11B   = list(pattern = "late_CFuPN",     lineages = "CFuPN"),
  FEZF2    = list(pattern = "late_CFuPN",     lineages = "CFuPN"),
  TBR1     = list(pattern = "late_CFuPN",     lineages = "CFuPN"),
  SATB2    = list(pattern = "late_CPN",       lineages = "CPN"),
  CUX2     = list(pattern = "late_CPN",       lineages = "CPN"),
  GFAP     = list(pattern = "late_Astroglia", lineages = "Astroglia"),
  HOPX     = list(pattern = "late_Astroglia", lineages = "Astroglia"),
  S100B    = list(pattern = "late_Astroglia", lineages = "Astroglia"),
  PDGFRA   = list(pattern = "late_GlialPrec", lineages = "GlialPrec"),
  OLIG1    = list(pattern = "late_GlialPrec", lineages = "GlialPrec")
)

results <- data.frame()
for (g in names(markers_to_validate)) {
  if (!(g %in% rownames(query_seurat))) next
  
  expr <- LayerData(query_seurat, layer = "data")[g, ]
  pst  <- query_seurat$matched_pseudotime
  
  branch_target <- markers_to_validate[[g]]$lineages
  if (identical(branch_target, "all")) {
    r <- suppressWarnings(cor(expr, pst, method = "spearman"))
    branch_str <- "all"
  } else {
    in_branch <- query_seurat$branch_assignment %in% branch_target
    if (sum(in_branch) >= 50) {
      r <- suppressWarnings(cor(expr[in_branch], pst[in_branch], method = "spearman"))
      branch_str <- paste(branch_target, collapse = "/")
    } else {
      r <- NA; branch_str <- "n<50"
    }
  }
  
  expected_sign <- markers_to_validate[[g]]$pattern
  pass <- !is.na(r) && (
    (expected_sign == "early" && r <= -0.15) ||
      (expected_sign != "early" && r >=  0.15)
  )
  
  results <- rbind(results, data.frame(
    gene = g, expected = expected_sign,
    r = r, branch = branch_str, pass = pass,
    stringsAsFactors = FALSE
  ))
}

cat("\n=== Marker validation ===\n")
print(results)
cat(sprintf("Pass: %d / %d markers\n", sum(results$pass), nrow(results)))
write.csv(results, file.path(out_dir, "marker_validation_correlations.csv"),
          row.names = FALSE)


# =============================================================================
# 11. FLAG OUT-OF-SCOPE CELLS BEFORE TREE PLOTTING
# =============================================================================
# *** This step is critical — see header note #9 ***
#
# The URD tree was built on dorsal cortical lineages only. Cells from other
# lineages (interneurons, cortical hem, subcortical, Cajal-Retzius) get
# projected to "nearest dorsal cortical reference cell" which is biologically
# meaningless — they typically land in the inter-branch white space with low
# branch confidence and falsely inflate the apparent transitional population.
#
# Empirical example from this query: 760 of 915 cells in the 6m inter-branch
# region were Immature INs being misplaced. They created the appearance of a
# large bipotent progenitor pool that wasn't real.
#
# We KEEP these cells in the query Seurat object (their transferred labels are
# saved for completeness — useful for benchmarking the projection itself) but
# flag them as out of scope. All trajectory-based plots and analyses should
# subset to `urd_in_scope == TRUE` cells.
#
# IF YOU ADD NEW CELL TYPE LABELS to your annotation, update this list so the
# script keeps working. Anything not in the URD tree's vocabulary should be
# excluded.

out_of_scope_celltypes <- c(
  # Interneurons — ventral telencephalic origin, not in URD tree
  "Immature IN",
  "IN progenitors",
  # Other non-dorsal-cortical
  "Subcortical progenitors",
  "Cajal-Retzius",
  "CH"                          # cortical hem, not on the dorsal trajectory
)

query_seurat$urd_in_scope <- !(query_seurat$celltype %in% out_of_scope_celltypes)

cat("\n=== URD-in-scope filtering ===\n")
cat("Cells in URD scope:    ", sum(query_seurat$urd_in_scope), "\n")
cat("Cells out of URD scope:", sum(!query_seurat$urd_in_scope), "\n")
cat("\nOut-of-scope breakdown:\n")
print(table(query_seurat$celltype[!query_seurat$urd_in_scope], useNA = "ifany"))

# Sanity check: out-of-scope cells should have lower branch confidence on average
cat("\nMean branch confidence:\n")
cat(sprintf("  In scope:     %.3f\n",
            mean(query_seurat$branch_max_prob[query_seurat$urd_in_scope], na.rm = TRUE)))
cat(sprintf("  Out of scope: %.3f\n",
            mean(query_seurat$branch_max_prob[!query_seurat$urd_in_scope], na.rm = TRUE)))
cat("(Out-of-scope should be lower if the misplacement effect is real)\n")


# =============================================================================
# 12. PUBLICATION FIGURE — query on URD tree (in-scope cells only)
# =============================================================================
# The tree layout x-position-to-tip mapping is NOT 1->Astroglia, 2->CFuPN etc.
# It's determined by URD's force-directed layout. Verify using median tree_x
# per reference cell type before labeling.
# Empirically (this dataset):  CFuPN @ 1, CPN @ 2, Astroglia @ 3, GlialPrec @ 4

ref_tree_df <- data.frame(
  tree_x     = ref_tree_x,
  tree_y     = ref_tree_y,
  cell_type  = ref_seurat$cell_type,
  pseudotime = ref_seurat$pseudotime
)

# Build the query tree dataframe — INCLUDE the urd_in_scope flag
query_tree_df <- data.frame(
  tree_x             = query_seurat$tree_x,
  tree_y             = query_seurat$tree_y,
  matched_pseudotime = query_seurat$matched_pseudotime,
  age                = query_seurat$age,
  branch             = query_seurat$branch_assignment,
  celltype           = query_seurat$celltype,
  urd_in_scope       = query_seurat$urd_in_scope
)

# Two versions of the plot data:
#   query_tree_df_all     - everything with valid tree pos (for reference)
#   query_tree_df_inscope - in-scope cells only (for headline figure)
query_tree_df_all     <- query_tree_df[!is.na(query_tree_df$tree_x), ]
query_tree_df_inscope <- query_tree_df_all[query_tree_df_all$urd_in_scope, ]

cat(sprintf("\nFor figure: %d in-scope cells (of %d with valid tree pos)\n",
            nrow(query_tree_df_inscope), nrow(query_tree_df_all)))

tree_segments_df <- urd_ref@tree$tree.layout

tip_labels_df <- data.frame(
  tree_x = c(1, 2, 3, 4),
  tree_y = max(ref_tree_df$tree_y, na.rm = TRUE) + 0.04,
  label  = c("CFuPN", "CPN", "Astroglia", "GlialPrec")
)

branch_colors <- c(
  "CFuPN"     = "#377EB8",
  "CPN"       = "#4DAF4A",
  "Astroglia" = "#E41A1C",
  "GlialPrec" = "#984EA3"
)

set.seed(42)
query_shuffled <- query_tree_df_inscope[sample(nrow(query_tree_df_inscope)), ]

# Headline figure: in-scope cells only
p_tree <- ggplot() +
  geom_segment(data = tree_segments_df,
               aes(x = x1, y = y1, xend = x2, yend = y2),
               color = "black", linewidth = 0.6, inherit.aes = FALSE) +
  geom_point(data = ref_tree_df[!is.na(ref_tree_df$tree_x), ],
             aes(x = tree_x, y = tree_y),
             color = "grey85", size = 0.25, alpha = 0.4) +
  geom_point(data = query_shuffled,
             aes(x = tree_x, y = tree_y, color = branch),
             size = 0.5, alpha = 0.8) +
  geom_text(data = tip_labels_df,
            aes(x = tree_x, y = tree_y, label = label),
            inherit.aes = FALSE, size = 3.5, fontface = "bold") +
  facet_wrap(~ age, ncol = 3) +
  scale_color_manual(values = branch_colors, name = "Branch") +
  theme_classic(base_size = 11) +
  labs(x = NULL, y = "Pseudotime",
       title = "Query organoid cells on Uzquiano et al. URD tree",
       subtitle = sprintf("URD-in-scope cells only (%d cells; out-of-scope cell types excluded)",
                          nrow(query_tree_df_inscope))) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "query_on_urd_tree_FINAL.pdf"),
       p_tree, width = 13, height = 5.5)
ggsave(file.path(out_dir, "query_on_urd_tree_FINAL.png"),
       p_tree, width = 13, height = 5.5, dpi = 300)

# Companion figure: full data with out-of-scope highlighted, for transparency.
# Useful for a supplementary panel showing what was excluded and why.
query_tree_df_all$plot_group <- ifelse(query_tree_df_all$urd_in_scope,
                                       as.character(query_tree_df_all$branch),
                                       "OUT OF SCOPE")
all_colors <- c(branch_colors, "OUT OF SCOPE" = "grey40")

set.seed(42)
all_shuffled <- query_tree_df_all[sample(nrow(query_tree_df_all)), ]

p_tree_all <- ggplot() +
  geom_segment(data = tree_segments_df,
               aes(x = x1, y = y1, xend = x2, yend = y2),
               color = "black", linewidth = 0.6, inherit.aes = FALSE) +
  geom_point(data = ref_tree_df[!is.na(ref_tree_df$tree_x), ],
             aes(x = tree_x, y = tree_y),
             color = "grey85", size = 0.25, alpha = 0.4) +
  geom_point(data = all_shuffled,
             aes(x = tree_x, y = tree_y, color = plot_group),
             size = 0.5, alpha = 0.8) +
  geom_text(data = tip_labels_df,
            aes(x = tree_x, y = tree_y, label = label),
            inherit.aes = FALSE, size = 3.5, fontface = "bold") +
  facet_wrap(~ age, ncol = 3) +
  scale_color_manual(values = all_colors, name = "Group") +
  theme_classic(base_size = 11) +
  labs(x = NULL, y = "Pseudotime",
       title = "Query cells on URD tree — all cells, out-of-scope highlighted",
       subtitle = "Out-of-scope cells (interneurons, CH, subcortical, etc.) are mapped where the URD tree can't accommodate them") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "query_on_urd_tree_with_out_of_scope.pdf"),
       p_tree_all, width = 13, height = 5.5)


# Pseudotime by age, faceted by branch — IN-SCOPE only
p_violin <- ggplot(query_tree_df_inscope,
                   aes(x = age, y = matched_pseudotime, fill = age)) +
  geom_violin(scale = "width", trim = FALSE) +
  geom_boxplot(width = 0.15, outlier.size = 0.5, fill = "white") +
  facet_wrap(~ branch, scales = "free_x") +
  theme_classic(base_size = 11) +
  labs(title = "Transferred pseudotime by query age, faceted by branch",
       subtitle = "URD-in-scope cells only",
       y = "Transferred pseudotime")

ggsave(file.path(out_dir, "pseudotime_by_age_per_branch_FINAL.pdf"),
       p_violin, width = 10, height = 8)


# =============================================================================
# 13. SAVE FINAL ANNOTATED QUERY
# =============================================================================
# query_seurat keeps ALL cells, including out-of-scope ones, but with the
# urd_in_scope flag set. Downstream analyses should filter on this flag.
saveRDS(query_seurat, file.path(out_dir, "query_seurat_FINAL.rds"))

cat("\n=============================================\n")
cat("DONE. Outputs in:", out_dir, "\n")
cat("Key file: query_seurat_FINAL.rds — fully annotated query Seurat\n")
cat("            (filter on urd_in_scope == TRUE for trajectory analyses)\n")
cat("=============================================\n")



# =============================================================================
# EXTRA FIGURES — combined tree views + UMAP overlays
# =============================================================================
# Run after the main script. Assumes query_seurat has urd_in_scope flag and
# all matched_* columns; ref_seurat has umap reduction.

library(ggplot2)
library(patchwork)

# ── Recover plotting data (in case session was restarted) ────────────────────
ref_tree_x <- urd_ref@tree$cell.layout[colnames(ref_seurat), "x"]
ref_tree_y <- urd_ref@tree$cell.layout[colnames(ref_seurat), "y"]

ref_tree_df <- data.frame(
  tree_x     = ref_tree_x,
  tree_y     = ref_tree_y,
  cell_type  = ref_seurat$cell_type,
  age        = ref_seurat$age,
  pseudotime = ref_seurat$pseudotime
)

query_tree_df <- data.frame(
  cell_id            = colnames(query_seurat),
  tree_x             = query_seurat$tree_x,
  tree_y             = query_seurat$tree_y,
  matched_pseudotime = query_seurat$matched_pseudotime,
  age                = query_seurat$age,
  branch             = query_seurat$branch_assignment,
  branch_max_prob    = query_seurat$branch_max_prob,
  celltype           = query_seurat$celltype,
  lineage            = query_seurat$lineage,
  urd_in_scope       = query_seurat$urd_in_scope
)
query_tree_df_inscope <- query_tree_df[query_tree_df$urd_in_scope &
                                         !is.na(query_tree_df$tree_x), ]

tree_segments_df <- urd_ref@tree$tree.layout

tip_labels_df <- data.frame(
  tree_x = c(1, 2, 3, 4),
  tree_y = max(ref_tree_df$tree_y, na.rm = TRUE) + 0.04,
  label  = c("CFuPN", "CPN", "Astroglia", "GlialPrec")
)

branch_colors <- c(
  "CFuPN"     = "#377EB8",
  "CPN"       = "#4DAF4A",
  "Astroglia" = "#E41A1C",
  "GlialPrec" = "#984EA3"
)

# Helper: shared base layer with tree skeleton + greyed-out reference
tree_base_layers <- function() {
  list(
    geom_segment(data = tree_segments_df,
                 aes(x = x1, y = y1, xend = x2, yend = y2),
                 color = "black", linewidth = 0.6, inherit.aes = FALSE),
    geom_point(data = ref_tree_df[!is.na(ref_tree_df$tree_x), ],
               aes(x = tree_x, y = tree_y),
               color = "grey85", size = 0.25, alpha = 0.4),
    geom_text(data = tip_labels_df,
              aes(x = tree_x, y = tree_y, label = label),
              inherit.aes = FALSE, size = 3.5, fontface = "bold"),
    theme_classic(base_size = 11),
    labs(x = NULL, y = "Pseudotime"),
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank())
  )
}

set.seed(42)
shuf <- query_tree_df_inscope[sample(nrow(query_tree_df_inscope)), ]


# =============================================================================
# A. COMBINED TREE PLOTS — all timepoints together
# =============================================================================

# A1. By BRANCH (one panel, all ages combined)
p_tree_branch_all <- ggplot() +
  tree_base_layers() +
  geom_point(data = shuf, aes(x = tree_x, y = tree_y, color = branch),
             size = 0.4, alpha = 0.7) +
  scale_color_manual(values = branch_colors, name = "Branch") +
  labs(title = "Query cells on URD tree — all ages combined",
       subtitle = sprintf("Coloured by transferred branch (n = %d in-scope cells)",
                          nrow(shuf)))

ggsave(file.path(out_dir, "tree_combined_by_branch.pdf"),
       p_tree_branch_all, width = 8, height = 7)
ggsave(file.path(out_dir, "tree_combined_by_branch.png"),
       p_tree_branch_all, width = 8, height = 7, dpi = 300)

# A2. By YOUR CELLTYPE (granular)
# Make a colour palette since there are many cell types
n_celltypes <- length(unique(shuf$celltype))
celltype_colors <- setNames(
  scales::hue_pal()(n_celltypes),
  sort(unique(shuf$celltype))
)

p_tree_celltype_all <- ggplot() +
  tree_base_layers() +
  geom_point(data = shuf, aes(x = tree_x, y = tree_y, color = celltype),
             size = 0.4, alpha = 0.7) +
  scale_color_manual(values = celltype_colors, name = "Cell type") +
  labs(title = "Query cells on URD tree — all ages combined",
       subtitle = "Coloured by your celltype annotation") +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1),
                              ncol = 1)) +
  theme(legend.text = element_text(size = 7),
        legend.key.size = unit(0.4, "cm"))

ggsave(file.path(out_dir, "tree_combined_by_celltype.pdf"),
       p_tree_celltype_all, width = 10, height = 7)
ggsave(file.path(out_dir, "tree_combined_by_celltype.png"),
       p_tree_celltype_all, width = 10, height = 7, dpi = 300)

# A3. By LINEAGE (broad)
p_tree_lineage_all <- ggplot() +
  tree_base_layers() +
  geom_point(data = shuf, aes(x = tree_x, y = tree_y, color = lineage),
             size = 0.4, alpha = 0.7) +
  scale_color_brewer(palette = "Set1", name = "Lineage") +
  labs(title = "Query cells on URD tree — all ages combined",
       subtitle = "Coloured by your lineage annotation")

ggsave(file.path(out_dir, "tree_combined_by_lineage.pdf"),
       p_tree_lineage_all, width = 8, height = 7)
ggsave(file.path(out_dir, "tree_combined_by_lineage.png"),
       p_tree_lineage_all, width = 8, height = 7, dpi = 300)

# A4. By TRANSFERRED PSEUDOTIME (continuous)
p_tree_pst_all <- ggplot() +
  tree_base_layers() +
  geom_point(data = shuf, aes(x = tree_x, y = tree_y, color = matched_pseudotime),
             size = 0.4, alpha = 0.7) +
  scale_color_viridis_c(name = "Transferred\npseudotime") +
  labs(title = "Query cells on URD tree — all ages combined",
       subtitle = "Coloured by transferred pseudotime")

ggsave(file.path(out_dir, "tree_combined_by_pseudotime.pdf"),
       p_tree_pst_all, width = 8, height = 7)


# =============================================================================
# B. UMAP OVERLAYS — query projected into reference UMAP space
# =============================================================================
# We use the kNN-averaged UMAP projection (already computed earlier as
# query_seurat[["ref_umap"]]). If that reduction wasn't saved, recompute.

if (!"ref_umap" %in% Reductions(query_seurat)) {
  cat("Recomputing query UMAP projection via kNN averaging...\n")
  ref_umap <- Embeddings(ref_seurat, "umap")
  query_umap_proj <- t(sapply(seq_len(nrow(query_pca_matched)), function(i) {
    neighbor_idx <- knn_matched$nn.index[i, 1:15]
    colMeans(ref_umap[neighbor_idx, ])
  }))
  colnames(query_umap_proj) <- c("UMAP_1", "UMAP_2")
  rownames(query_umap_proj) <- colnames(query_seurat)
  query_seurat[["ref_umap"]] <- CreateDimReducObject(
    embeddings = query_umap_proj,
    key        = "refUMAP_",
    assay      = "RNA"
  )
}

ref_umap_emb   <- Embeddings(ref_seurat, "umap")
query_umap_emb <- Embeddings(query_seurat, "ref_umap")

ref_umap_df <- data.frame(
  UMAP_1     = ref_umap_emb[, 1],
  UMAP_2     = ref_umap_emb[, 2],
  cell_type  = ref_seurat$cell_type,
  pseudotime = ref_seurat$pseudotime,
  age        = ref_seurat$age
)

query_umap_df <- data.frame(
  UMAP_1             = query_umap_emb[, 1],
  UMAP_2             = query_umap_emb[, 2],
  matched_pseudotime = query_seurat$matched_pseudotime,
  age                = query_seurat$age,
  celltype           = query_seurat$celltype,
  lineage            = query_seurat$lineage,
  branch             = query_seurat$branch_assignment,
  urd_in_scope       = query_seurat$urd_in_scope
)
query_umap_inscope <- query_umap_df[query_umap_df$urd_in_scope, ]

# Helper: base UMAP layer with reference cells in grey
umap_base_layers <- function() {
  list(
    geom_point(data = ref_umap_df, aes(x = UMAP_1, y = UMAP_2),
               color = "grey85", size = 0.25, alpha = 0.4),
    theme_classic(base_size = 11)
  )
}

set.seed(42)
q_shuf_umap <- query_umap_inscope[sample(nrow(query_umap_inscope)), ]

# B1. UMAP coloured by your CELLTYPE (in-scope only)
p_umap_celltype <- ggplot() +
  umap_base_layers() +
  geom_point(data = q_shuf_umap, aes(x = UMAP_1, y = UMAP_2, color = celltype),
             size = 0.35, alpha = 0.7) +
  scale_color_manual(values = celltype_colors, name = "Cell type") +
  labs(title = "Query on reference UMAP — coloured by celltype",
       subtitle = sprintf("Reference in grey; in-scope query cells (n=%d)",
                          nrow(q_shuf_umap))) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1),
                              ncol = 1)) +
  theme(legend.text = element_text(size = 7),
        legend.key.size = unit(0.4, "cm"))

ggsave(file.path(out_dir, "umap_query_by_celltype.pdf"),
       p_umap_celltype, width = 11, height = 8)

# B2. UMAP coloured by LINEAGE
p_umap_lineage <- ggplot() +
  umap_base_layers() +
  geom_point(data = q_shuf_umap, aes(x = UMAP_1, y = UMAP_2, color = lineage),
             size = 0.35, alpha = 0.7) +
  scale_color_brewer(palette = "Set1", name = "Lineage") +
  labs(title = "Query on reference UMAP — coloured by lineage",
       subtitle = "Reference in grey; in-scope query cells")

ggsave(file.path(out_dir, "umap_query_by_lineage.pdf"),
       p_umap_lineage, width = 9, height = 7)

# B3. UMAP coloured by TIMEPOINT
p_umap_age <- ggplot() +
  umap_base_layers() +
  geom_point(data = q_shuf_umap, aes(x = UMAP_1, y = UMAP_2, color = age),
             size = 0.35, alpha = 0.7) +
  scale_color_brewer(palette = "Dark2", name = "Age") +
  labs(title = "Query on reference UMAP — coloured by timepoint",
       subtitle = "Reference in grey; in-scope query cells")

ggsave(file.path(out_dir, "umap_query_by_age.pdf"),
       p_umap_age, width = 9, height = 7)

# B4. UMAP coloured by TRANSFERRED PSEUDOTIME
p_umap_pst <- ggplot() +
  umap_base_layers() +
  geom_point(data = q_shuf_umap,
             aes(x = UMAP_1, y = UMAP_2, color = matched_pseudotime),
             size = 0.35, alpha = 0.7) +
  scale_color_viridis_c(name = "Transferred\npseudotime",
                        limits = range(ref_umap_df$pseudotime)) +
  labs(title = "Query on reference UMAP — transferred pseudotime",
       subtitle = "Reference in grey; in-scope query cells")

ggsave(file.path(out_dir, "umap_query_by_pseudotime.pdf"),
       p_umap_pst, width = 9, height = 7)

# B5. UMAP coloured by transferred BRANCH
p_umap_branch <- ggplot() +
  umap_base_layers() +
  geom_point(data = q_shuf_umap, aes(x = UMAP_1, y = UMAP_2, color = branch),
             size = 0.35, alpha = 0.7) +
  scale_color_manual(values = branch_colors, name = "Branch") +
  labs(title = "Query on reference UMAP — transferred branch",
       subtitle = "Reference in grey; in-scope query cells")

ggsave(file.path(out_dir, "umap_query_by_branch.pdf"),
       p_umap_branch, width = 9, height = 7)


# =============================================================================
# C. SIDE-BY-SIDE — reference vs query for direct comparison
# =============================================================================
# Useful for showing reviewers that the query covers similar regions of the
# manifold as the reference at matched timepoints.

# C1. Reference celltype next to query celltype
p_ref_ct <- ggplot(ref_umap_df, aes(x = UMAP_1, y = UMAP_2, color = cell_type)) +
  geom_point(size = 0.25, alpha = 0.6) +
  theme_classic(base_size = 11) +
  labs(title = "Reference: cell type") +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1),
                              ncol = 1)) +
  theme(legend.text = element_text(size = 6),
        legend.key.size = unit(0.3, "cm"))

p_query_ct <- ggplot() +
  umap_base_layers() +
  geom_point(data = q_shuf_umap, aes(x = UMAP_1, y = UMAP_2, color = celltype),
             size = 0.35, alpha = 0.7) +
  scale_color_manual(values = celltype_colors, name = "Query celltype") +
  labs(title = "Query: your celltype labels (in-scope)") +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1),
                              ncol = 1)) +
  theme(legend.text = element_text(size = 6),
        legend.key.size = unit(0.3, "cm"))

ggsave(file.path(out_dir, "umap_side_by_side_celltype.pdf"),
       p_ref_ct | p_query_ct, width = 18, height = 7)

# C2. Reference pseudotime next to query transferred pseudotime
p_ref_pst <- ggplot(ref_umap_df,
                    aes(x = UMAP_1, y = UMAP_2, color = pseudotime)) +
  geom_point(size = 0.25, alpha = 0.6) +
  scale_color_viridis_c(limits = range(ref_umap_df$pseudotime)) +
  theme_classic(base_size = 11) +
  labs(title = "Reference: URD pseudotime")

p_query_pst <- ggplot() +
  umap_base_layers() +
  geom_point(data = q_shuf_umap,
             aes(x = UMAP_1, y = UMAP_2, color = matched_pseudotime),
             size = 0.35, alpha = 0.7) +
  scale_color_viridis_c(limits = range(ref_umap_df$pseudotime)) +
  labs(title = "Query: transferred pseudotime")

ggsave(file.path(out_dir, "umap_side_by_side_pseudotime.pdf"),
       p_ref_pst | p_query_pst, width = 14, height = 6)


# =============================================================================
# D. UMAP FACETED BY YOUR TIMEPOINT
# =============================================================================
# Same UMAP space, but split by your age — shows the temporal progression
# across the reference manifold.

p_umap_facet_age <- ggplot() +
  umap_base_layers() +
  geom_point(data = q_shuf_umap,
             aes(x = UMAP_1, y = UMAP_2, color = matched_pseudotime),
             size = 0.4, alpha = 0.8) +
  scale_color_viridis_c(name = "Transferred\npseudotime",
                        limits = range(ref_umap_df$pseudotime)) +
  facet_wrap(~ age, ncol = 3) +
  labs(title = "Query on reference UMAP, faceted by your timepoint",
       subtitle = "Reference cells in grey, query coloured by transferred pseudotime") +
  theme(strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "umap_faceted_by_age.pdf"),
       p_umap_facet_age, width = 14, height = 5.5)
ggsave(file.path(out_dir, "umap_faceted_by_age.png"),
       p_umap_facet_age, width = 14, height = 5.5, dpi = 300)

# Also faceted, coloured by branch
p_umap_facet_branch <- ggplot() +
  umap_base_layers() +
  geom_point(data = q_shuf_umap,
             aes(x = UMAP_1, y = UMAP_2, color = branch),
             size = 0.4, alpha = 0.8) +
  scale_color_manual(values = branch_colors, name = "Branch") +
  facet_wrap(~ age, ncol = 3) +
  labs(title = "Query on reference UMAP, faceted by your timepoint",
       subtitle = "Coloured by transferred branch (in-scope cells only)") +
  theme(strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "umap_faceted_by_age_branch.pdf"),
       p_umap_facet_branch, width = 14, height = 5.5)


cat("\n=== Extra plots saved to:", out_dir, "===\n")
cat("Combined tree plots:\n")
cat("  tree_combined_by_branch.pdf/png\n")
cat("  tree_combined_by_celltype.pdf/png\n")
cat("  tree_combined_by_lineage.pdf/png\n")
cat("  tree_combined_by_pseudotime.pdf\n")
cat("UMAP overlays:\n")
cat("  umap_query_by_celltype.pdf\n")
cat("  umap_query_by_lineage.pdf\n")
cat("  umap_query_by_age.pdf\n")
cat("  umap_query_by_pseudotime.pdf\n")
cat("  umap_query_by_branch.pdf\n")
cat("Side-by-side:\n")
cat("  umap_side_by_side_celltype.pdf\n")
cat("  umap_side_by_side_pseudotime.pdf\n")
cat("Faceted:\n")
cat("  umap_faceted_by_age.pdf/png\n")
cat("  umap_faceted_by_age_branch.pdf\n")




# Plot reference oRG cells on the tree to see their actual distribution
library(ggplot2)

ref_orig_df <- data.frame(
  tree_x     = ref_tree_x[ref_seurat$cell_type == "oRG"],
  tree_y     = ref_tree_y[ref_seurat$cell_type == "oRG"],
  pseudotime = ref_seurat$pseudotime[ref_seurat$cell_type == "oRG"]
)
ref_orig_df <- ref_orig_df[!is.na(ref_orig_df$tree_x), ]

cat("N reference oRG cells with valid tree pos:", nrow(ref_orig_df), "\n")

p_ref_orig <- ggplot() +
  geom_segment(data = tree_segments_df,
               aes(x = x1, y = y1, xend = x2, yend = y2),
               color = "black", linewidth = 0.6, inherit.aes = FALSE) +
  geom_point(data = ref_orig_df, aes(x = tree_x, y = tree_y),
             color = "darkblue", size = 0.4, alpha = 0.5) +
  geom_text(data = tip_labels_df,
            aes(x = tree_x, y = tree_y, label = label),
            inherit.aes = FALSE, size = 3.5, fontface = "bold") +
  theme_classic() +
  labs(title = sprintf("Reference oRG cells on tree (n = %d)", nrow(ref_orig_df)),
       subtitle = "If most blue points are on the Astroglia branch, the pattern in your data matches",
       x = NULL, y = "Pseudotime") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

ggsave(file.path(out_dir, "reference_oRG_distribution.pdf"),
       p_ref_orig, width = 8, height = 7)


#### plot on URD tree by cell trype 

plot_celltypes("CFuPNs")                    # auto-highlights ref CFuPN
plot_celltypes("CPNs")                      # auto-highlights ref CPN
plot_celltypes(c("aRG", "aRG (cycling)"))   # both map to ref aRG
plot_celltypes("Newborn CPNs")              # auto-highlights ref Newborn CPN
plot_celltypes("oRG", space = "umap") | plot_celltypes("Astroglia", space = "tree", color_by = "age")

plot_celltypes("CPNs", space = "tree", color_by = "age")
plot_celltypes(c("Newborn DL PNs"), space = "tree", color_by = "age") | plot_celltypes("DL PNs", space = "tree", color_by = "age")
plot_celltypes(c("IPs"), space = "tree", color_by = "age") 
