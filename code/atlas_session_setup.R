# atlas_session_setup.R — source this at the start of every atlas session
# Loads all objects + helpers needed for plotting and analysis

library(Seurat)
library(URD)
library(ggplot2)
library(patchwork)

# ── Paths ────────────────────────────────────────────────────────────────────
URD_PATH <- "data/atlas/Atlas_Uzquiano2022_URD_Object_Fig6.rds"
OUT_DIR  <- "output/uzquiano_label_transfer_new/"
PLOT_FN_PATH <- "code/plot_celltypes.R"  # adjust

# ── Load objects ─────────────────────────────────────────────────────────────
cat("Loading URD reference...\n")
urd_ref <- readRDS(URD_PATH)

cat("Loading reference Seurat (with PCA/UMAP)...\n")
ref_seurat <- readRDS(file.path(OUT_DIR, "ref_seurat_with_pca_umap.rds"))

cat("Loading annotated query Seurat...\n")
query_seurat <- readRDS(file.path(OUT_DIR, "query_seurat_FINAL.rds"))

# ── Rebuild plotting helpers ─────────────────────────────────────────────────
ref_tree_x <- urd_ref@tree$cell.layout[colnames(ref_seurat), "x"]
ref_tree_y <- urd_ref@tree$cell.layout[colnames(ref_seurat), "y"]

tree_segments_df <- urd_ref@tree$tree.layout

tip_labels_df <- data.frame(
  tree_x = c(1, 2, 3, 4),
  tree_y = max(ref_tree_y, na.rm = TRUE) + 0.04,
  label  = c("CFuPN", "CPN", "Astroglia", "GlialPrec")
)

branch_colors <- c(
  "CFuPN"     = "#377EB8",
  "CPN"       = "#4DAF4A",
  "Astroglia" = "#E41A1C",
  "GlialPrec" = "#984EA3"
)


# Re-create the segment palette (was defined in Panel A)
segment_palette <- c(
  "1" = "#E41A1C",   # Astroglia (red)
  "2" = "#377EB8",   # CFuPN (blue)
  "3" = "#4DAF4A",   # CPN (green)
  "4" = "#984EA3",   # GlialPrec (purple)
  "5" = "#999999",   # neuronal trunk (light grey)
  "6" = "#666666",   # glial trunk (medium grey)
  "7" = "#333333"    # root (dark grey)
)

# Add to atlas_session_setup.R after the existing helpers
segment_palette <- c(
  "1" = "#E41A1C", "2" = "#377EB8", "3" = "#4DAF4A", "4" = "#984EA3",
  "5" = "#999999", "6" = "#666666", "7" = "#333333"
)

# Common figure-3 plot bounds (computed once, used across panels)
tree_segs <- urd_ref@tree$tree.layout
y_min  <- min(tree_segs$y1, na.rm = TRUE)
y_max  <- max(tree_segs$y2, na.rm = TRUE)
x_axis <- min(tree_segs$x1, na.rm = TRUE) - 0.45
xlim_panel <- c(x_axis - 0.25, max(tree_segs$x2, na.rm = TRUE) + 0.3)
ylim_panel <- c(y_min - 0.04, y_max + 0.08)

#query_cells_df$color <- segment_palette[query_cells_df$segment]

#######
# ── Add to atlas_session_setup.R: figure-3 reusable objects ────────────────
# These are computed once at session start and used across all figure 3 panels

# Tree segments and bounds
tree_segs <- urd_ref@tree$tree.layout
y_min     <- min(tree_segs$y1, na.rm = TRUE)
y_max     <- max(tree_segs$y2, na.rm = TRUE)
x_axis    <- min(tree_segs$x1, na.rm = TRUE) - 0.45
xlim_panel <- c(x_axis - 0.25, max(tree_segs$x2, na.rm = TRUE) + 0.3)
ylim_panel <- c(y_min - 0.04, y_max + 0.08)

# Segment palette (consistent across all figure 3 panels)
segment_palette <- c(
  "1" = "#E41A1C", "2" = "#377EB8", "3" = "#4DAF4A", "4" = "#984EA3",
  "5" = "#999999", "6" = "#666666", "7" = "#333333"
)

# Branch point coordinates
bp_definitions <- data.frame(
  bp_label   = c("BP1", "BP3", "BP2"),
  parent_seg = c("7", "6", "5"),
  stringsAsFactors = FALSE
)
bp_definitions$x <- NA_real_
bp_definitions$y <- NA_real_
for (i in seq_len(nrow(bp_definitions))) {
  parent <- bp_definitions$parent_seg[i]
  parent_lines <- tree_segs[tree_segs$segment.1 == parent & 
                              tree_segs$segment.2 == parent, ]
  if (nrow(parent_lines) > 0) {
    max_y_idx <- which.max(parent_lines$y2)
    bp_definitions$x[i] <- parent_lines$x2[max_y_idx]
    bp_definitions$y[i] <- parent_lines$y2[max_y_idx]
  }
}

# Reference cells data frame (re-used across panels A, B, C)
ref_cells_df <- data.frame(
  cell_id = colnames(ref_seurat),
  x       = ref_tree_x,
  y       = ref_tree_y,
  segment = as.character(ref_seurat$segment),
  stringsAsFactors = FALSE
)
ref_cells_df <- ref_cells_df[!is.na(ref_cells_df$x) & 
                               !is.na(ref_cells_df$y) & 
                               !is.na(ref_cells_df$segment), ]
ref_cells_df$color <- segment_palette[ref_cells_df$segment]

cat("Figure-3 reusables loaded: tree_segs, segment_palette, bp_definitions, ref_cells_df\n")

# ── Source plotting functions ────────────────────────────────────────────────
source(PLOT_FN_PATH)

# ── Helper: extract gene symbol from isoform name ────────────────────────────
# Used by isoform-related plotting and analyses
extract_gene_symbol <- function(iso_names) {
  sub("^(ENST[0-9]+\\.[0-9]+|BambuTx[0-9]+)-", "", iso_names)
}

## read in projections
proj <- readRDS(file.path(OUT_DIR, "projection_intermediates.rds"))
nn_idx <- proj$knn_matched$nn.index

### read in working atlas df
atlas <- readRDS(file.path(OUT_DIR, "atlas_phase2.rds"))

# Remove all MT isoforms 
atlas_no_mt <- atlas[!grepl("^MT-", atlas[["gene_symbol"]]), ]

atlas <- atlas_no_mt
# ── Confirm everything loaded ────────────────────────────────────────────────
cat("\n=== Setup complete ===\n")
cat(sprintf("query_seurat: %d cells x %d features in RNA, %d in iso\n",
            ncol(query_seurat),
            nrow(query_seurat[["RNA"]]),
            nrow(query_seurat[["iso"]])))
cat(sprintf("ref_seurat: %d cells x %d features\n",
            ncol(ref_seurat), nrow(ref_seurat)))
cat(sprintf("Plotting helpers built: ref_tree_x/y (%d cells), tree_segments_df, tip_labels_df, branch_colors\n",
            length(ref_tree_x)))
cat("Functions available: plot_celltypes(), extract_gene_symbol(), plot_isoforms_on_tree() if loaded\n")