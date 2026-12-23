# =============================================================================
# Inspection function: plot a subset of query celltypes on tree or UMAP
# =============================================================================
# Use to interactively check where specific cell types land — useful for
# building confidence in the mapping (e.g., "do my oRG cells cluster near
# reference oRG cells?").
#
# Handles the celltype-name mismatch between query and reference automatically:
#   - Query uses plurals ("CFuPNs", "CPNs", "IPs", "Newborn CPNs")
#   - Reference uses singulars ("CFuPN", "CPN", "IP", "Newborn CPN")
# When you pass `highlight_ref = "auto"` (default), the function tries to
# find the matching reference celltype for each query celltype using
# pluralization rules. You can also pass an explicit vector of reference
# celltype names if the auto match fails.
#
# Args:
#   celltypes_to_show  : character vector of QUERY celltype values to highlight
#                        (must match values in query_seurat$celltype)
#   space              : "tree" or "umap"
#   color_by           : "celltype" (default), "branch", "pseudotime", "age"
#   facet_by           : NULL (default), "age", "celltype", or "branch"
#   in_scope_only      : TRUE (default) — restrict to URD-in-scope cells
#   point_size         : default 0.6
#   point_alpha        : default 0.8
#   ref_alpha          : default 0.4 — alpha for grey background reference
#   show_tip_labels    : TRUE (default) — only relevant for tree
#   highlight_ref      : "auto" (default) | NULL | character vector
#                        - "auto": automatically find matching ref celltypes
#                          for the query celltypes via pluralization rules
#                        - NULL: don't highlight any reference cells
#                        - character vector: explicit ref celltype names to
#                          highlight (use sort(unique(ref_seurat$cell_type))
#                          to see options)
#   verbose            : TRUE (default) — print which ref celltypes were
#                        auto-matched
#
# Returns: ggplot object. Save with ggsave() if needed.
# =============================================================================


# ── Helper: map query celltype names to reference celltype names ─────────────
# Strategy: try in order
#   1. Exact match (handles cases where names already agree, e.g., "aRG", "oRG")
#   2. Hardcoded mapping for known query→ref pairs (most reliable for the
#      Uzquiano dataset specifically — extends easily for new annotations)
#   3. Strip trailing "s" from each space-separated token in the query name
#      (handles "Newborn CPNs" → "Newborn CPN", "DL PNs" → "DL PN", etc.)
# Returns NULL if no match found.

map_query_to_ref_celltype <- function(query_ct, ref_celltypes) {
  
  # Hardcoded mapping for the Uzquiano dataset — explicit and unambiguous
  # Extend this dictionary if your future query data uses different annotations
  hardcoded_map <- c(
    "CFuPNs"             = "CFuPN",
    "CPNs"               = "CPN",
    "IPs"                = "IP",
    "DL PNs"             = "Newborn DL PN",     # query DL PNs ≈ ref Newborn DL PN
    "Newborn CFuPNs"     = "Newborn CFuPN",
    "Newborn CPNs"       = "Newborn CPN",
    "Newborn DL PNs"     = "Newborn DL PN",
    "aRG"                = "aRG",
    "aRG (cycling)"      = "aRG",                # cycling aRG maps to aRG
    "oRG"                = "oRG",
    "oRG/Astroglia"      = "oRG/Astroglia",
    "Astroglia"          = "Astroglia",
    "Oligo progenitors"  = "Glial precursors",   # query OPC ≈ ref GlialPrec
    "Progenitors neurons" = "Newborn PN",        # transitional cells
    "Preplate/Subplate Neurons" = "Newborn PN"
  )
  
  # 1. Hardcoded mapping
  if (query_ct %in% names(hardcoded_map)) {
    candidate <- hardcoded_map[[query_ct]]
    if (candidate %in% ref_celltypes) return(candidate)
  }
  
  # 2. Exact match
  if (query_ct %in% ref_celltypes) return(query_ct)
  
  # 3. Try stripping trailing 's' from each space-separated token
  tokens <- strsplit(query_ct, " ")[[1]]
  candidate <- paste(sub("s$", "", tokens), collapse = " ")
  if (candidate %in% ref_celltypes) return(candidate)
  
  # 4. Try stripping 's' just from the final token
  if (length(tokens) > 1) {
    final_singular <- sub("s$", "", tokens[length(tokens)])
    candidate <- paste(c(tokens[-length(tokens)], final_singular), collapse = " ")
    if (candidate %in% ref_celltypes) return(candidate)
  }
  
  # No match
  return(NULL)
}


# ── Main plotting function ───────────────────────────────────────────────────
plot_celltypes <- function(celltypes_to_show,
                           space          = c("tree", "umap"),
                           color_by       = "celltype",
                           facet_by       = NULL,
                           in_scope_only  = TRUE,
                           point_size     = 0.6,
                           point_alpha    = 0.8,
                           ref_alpha      = 0.4,
                           show_tip_labels = TRUE,
                           highlight_ref  = "auto",
                           verbose        = TRUE) {
  
  space <- match.arg(space)
  
  # ── Validate query celltypes ────────────────────────────────────────────────
  available_q_ct <- unique(query_seurat$celltype)
  bad_ct <- setdiff(celltypes_to_show, available_q_ct)
  if (length(bad_ct) > 0) {
    stop("Query celltypes not found: ", paste(bad_ct, collapse = ", "),
         "\n\nAvailable query celltypes:\n  ",
         paste(sort(available_q_ct), collapse = "\n  "))
  }
  
  # ── Resolve highlight_ref argument ──────────────────────────────────────────
  available_ref_ct <- unique(ref_seurat$cell_type)
  
  if (is.null(highlight_ref)) {
    ref_to_highlight <- character(0)
  } else if (length(highlight_ref) == 1 && highlight_ref == "auto") {
    # Auto-match each query celltype to a reference celltype
    matched <- vapply(celltypes_to_show,
                      map_query_to_ref_celltype,
                      character(1),
                      ref_celltypes = available_ref_ct,
                      USE.NAMES = TRUE)
    
    # matched can be character(0) when NULL is returned — coerce
    matched_clean <- matched[!sapply(matched, is.null) & matched != ""]
    ref_to_highlight <- unique(unlist(matched_clean))
    
    if (verbose) {
      cat("Auto-matched query → reference celltypes:\n")
      for (qct in celltypes_to_show) {
        rct <- matched[qct]
        if (is.null(rct) || rct == "" || is.na(rct)) {
          cat(sprintf("  %-25s -> (no match found in reference)\n", qct))
        } else {
          cat(sprintf("  %-25s -> %s\n", qct, rct))
        }
      }
    }
  } else {
    # Explicit vector of reference celltype names
    bad_ref <- setdiff(highlight_ref, available_ref_ct)
    if (length(bad_ref) > 0) {
      stop("Reference celltypes not found: ", paste(bad_ref, collapse = ", "),
           "\n\nAvailable reference celltypes:\n  ",
           paste(sort(available_ref_ct), collapse = "\n  "))
    }
    ref_to_highlight <- highlight_ref
  }
  
  # ── Build query subset ──────────────────────────────────────────────────────
  cell_mask <- query_seurat$celltype %in% celltypes_to_show
  if (in_scope_only) {
    cell_mask <- cell_mask & query_seurat$urd_in_scope
  }
  
  if (sum(cell_mask) == 0) {
    stop("No query cells matched the requested celltypes",
         ifelse(in_scope_only, " (after in-scope filter; ",
                " ("),
         "try in_scope_only = FALSE if you intended an out-of-scope type)")
  }
  
  if (verbose) {
    cat(sprintf("\nPlotting %d query cells (of %d total in data)\n",
                sum(cell_mask), ncol(query_seurat)))
  }
  
  # ── Build the plotting dataframes ───────────────────────────────────────────
  if (space == "tree") {
    
    ref_df <- data.frame(
      x          = ref_tree_x,
      y          = ref_tree_y,
      cell_type  = ref_seurat$cell_type,
      pseudotime = ref_seurat$pseudotime,
      age        = ref_seurat$age
    )
    ref_df <- ref_df[!is.na(ref_df$x), ]
    
    query_df <- data.frame(
      x          = query_seurat$tree_x[cell_mask],
      y          = query_seurat$tree_y[cell_mask],
      celltype   = query_seurat$celltype[cell_mask],
      pseudotime = query_seurat$matched_pseudotime[cell_mask],
      branch     = query_seurat$branch_assignment[cell_mask],
      age        = query_seurat$age[cell_mask]
    )
    query_df <- query_df[!is.na(query_df$x), ]
    
    if (nrow(query_df) == 0) {
      stop("All matched query cells have NA tree coordinates")
    }
    
    y_label <- "Pseudotime"
    
  } else {
    # UMAP space
    if (!"ref_umap" %in% Reductions(query_seurat)) {
      stop("ref_umap reduction not found in query_seurat. ",
           "Recompute via kNN projection first.")
    }
    
    ref_umap_emb   <- Embeddings(ref_seurat, "umap")
    query_umap_emb <- Embeddings(query_seurat, "ref_umap")
    
    ref_df <- data.frame(
      x          = ref_umap_emb[, 1],
      y          = ref_umap_emb[, 2],
      cell_type  = ref_seurat$cell_type,
      pseudotime = ref_seurat$pseudotime,
      age        = ref_seurat$age
    )
    
    query_df <- data.frame(
      x          = query_umap_emb[cell_mask, 1],
      y          = query_umap_emb[cell_mask, 2],
      celltype   = query_seurat$celltype[cell_mask],
      pseudotime = query_seurat$matched_pseudotime[cell_mask],
      branch     = query_seurat$branch_assignment[cell_mask],
      age        = query_seurat$age[cell_mask]
    )
    
    y_label <- "UMAP_2"
  }
  
  # Reference highlight subset
  ref_highlight_df <- ref_df[ref_df$cell_type %in% ref_to_highlight, ]
  
  if (verbose && length(ref_to_highlight) > 0) {
    cat(sprintf("Highlighting %d reference cells of types: %s\n",
                nrow(ref_highlight_df),
                paste(ref_to_highlight, collapse = ", ")))
  }
  
  # ── Build plot ──────────────────────────────────────────────────────────────
  p <- ggplot()
  
  # Tree skeleton (only for tree)
  if (space == "tree") {
    p <- p + geom_segment(data = tree_segments_df,
                          aes(x = x1, y = y1, xend = x2, yend = y2),
                          color = "black", linewidth = 0.6,
                          inherit.aes = FALSE)
  }
  
  # Background reference cells in light grey
  p <- p + geom_point(data = ref_df, aes(x = x, y = y),
                      color = "grey85", size = 0.25, alpha = ref_alpha)
  
  # Highlighted reference cells in darker grey (drawn ABOVE the background
  # but BELOW the query cells — provides visual context for where the
  # corresponding ref celltypes sit)
  if (nrow(ref_highlight_df) > 0) {
    p <- p + geom_point(data = ref_highlight_df,
                        aes(x = x, y = y),
                        color = "grey40", size = 0.4, alpha = 0.7)
  }
  
  # Query cells, coloured by chosen variable
  if (!color_by %in% colnames(query_df)) {
    stop("color_by '", color_by, "' not a valid query column. Try one of: ",
         paste(intersect(c("celltype", "branch", "pseudotime", "age"),
                         colnames(query_df)), collapse = ", "))
  }
  query_df$plot_color <- query_df[[color_by]]
  
  if (color_by == "pseudotime") {
    p <- p + geom_point(data = query_df,
                        aes(x = x, y = y, color = plot_color),
                        size = point_size, alpha = point_alpha) +
      scale_color_viridis_c(name = "Pseudotime",
                            limits = range(ref_df$pseudotime))
  } else if (color_by == "branch") {
    p <- p + geom_point(data = query_df,
                        aes(x = x, y = y, color = plot_color),
                        size = point_size, alpha = point_alpha) +
      scale_color_manual(values = branch_colors, name = "Branch")
  } else {
    p <- p + geom_point(data = query_df,
                        aes(x = x, y = y, color = plot_color),
                        size = point_size, alpha = point_alpha) +
      scale_color_brewer(palette = "Set1",
                         name = tools::toTitleCase(color_by))
  }
  
  # Tree tip labels
  if (space == "tree" && show_tip_labels) {
    p <- p + geom_text(data = tip_labels_df,
                       aes(x = tree_x, y = tree_y, label = label),
                       inherit.aes = FALSE,
                       size = 3.5, fontface = "bold")
  }
  
  # Faceting
  if (!is.null(facet_by)) {
    if (!facet_by %in% colnames(query_df)) {
      warning("facet_by '", facet_by, "' not a query column; skipping facet")
    } else {
      p <- p + facet_wrap(as.formula(paste("~", facet_by)))
    }
  }
  
  # Theme + labels
  # Theme + labels
  ref_str <- if (length(ref_to_highlight) > 0) {
    sprintf(" (ref %s in dark grey)", paste(ref_to_highlight, collapse = "/"))
  } else { "" }
  
  x_label <- if (space == "tree") NULL else "UMAP_1"
  
  p <- p + theme_classic(base_size = 11) +
    labs(x = x_label,
         y = y_label,
         title = paste0("Query celltypes: ",
                        paste(celltypes_to_show, collapse = ", ")),
         subtitle = sprintf("%s space; %d query cells; coloured by %s%s",
                            toupper(space),
                            nrow(query_df),
                            color_by,
                            ref_str))
  
  if (space == "tree") {
    p <- p + theme(axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
  }
  
  return(p)
}
