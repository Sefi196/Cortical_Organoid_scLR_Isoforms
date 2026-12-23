# ───────────────────────────────────────────────────────────────────────────────
# Function: perform_qc_filtering
#
# Adds systematic, data-adaptive auto QC thresholds (10x 3') using:
#   - min thresholds: max(hard_floor, low_percentile)
#   - max thresholds: high_percentile
# Only computed for parameters that are NULL.
#
# Auto defaults (tunable via args):
#   min.features: max(200, 1st percentile of nFeature_RNA)
#   min.counts  : max(500, 1st percentile of nCount_RNA)
#   max.features: 99.5th percentile of nFeature_RNA
#   max.counts  : 99.5th percentile of nCount_RNA
#
# ───────────────────────────────────────────────────────────────────────────────

perform_qc_filtering <- function(
    count.matrix,
    min.features = NULL,
    max.features = NULL,
    min.counts   = NULL,
    max.counts   = NULL,
    npc,
    cluster_res,
    project,
    MT,
    doublet_rate,
    # --- auto-threshold controls (10x 3' defaults) ---
    auto_low_q   = 0.05,
    auto_high_q  = 0.985,
    hard_min_features = 200,
    hard_min_counts   = 500,
    round_digits = -2,          # rounding for auto values (nearest 100 by default)
    verbose_thresholds = TRUE
) {
  # Load required libraries
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(DoubletFinder)
  library(gridExtra)
  library(grid)

  # --------------------------------------------------------------------------
  # 1) Create Seurat object & compute percent.mt
  # --------------------------------------------------------------------------
  seurat_obj <- CreateSeuratObject(counts = count.matrix, project = project)
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

  # --------------------------------------------------------------------------
  # 1b) Systematic auto-thresholds (percentiles + hard floors) for NULL params
  #     NOTE: Only compute suggestions for thresholds that are NULL.
  # --------------------------------------------------------------------------
  md <- seurat_obj@meta.data

  auto_thresholds <- list(
    suggested_min.counts   = NA,
    suggested_max.counts   = NA,
    suggested_min.features = NA,
    suggested_max.features = NA,
    auto_low_q             = auto_low_q,
    auto_high_q            = auto_high_q,
    hard_min_features      = hard_min_features,
    hard_min_counts        = hard_min_counts,
    round_digits_used      = round_digits
  )

  # helper
  suggest_bounds_percentile <- function(x, low_q, high_q, hard_min, round_digits) {
    x <- x[is.finite(x)]
    if (length(x) == 0) return(c(min = hard_min, max = hard_min))

    lo <- as.numeric(stats::quantile(x, probs = low_q,  na.rm = TRUE))
    hi <- as.numeric(stats::quantile(x, probs = high_q, na.rm = TRUE))

    lo <- max(lo, hard_min, 0)
    hi <- max(hi, lo + 1)  # ensure max > min minimally

    lo <- round(lo, digits = round_digits)
    hi <- round(hi, digits = round_digits)

    # if rounding collapses them, relax rounding for safety
    if (!is.finite(lo)) lo <- hard_min
    if (!is.finite(hi)) hi <- max(x, na.rm = TRUE)
    if (lo >= hi) {
      lo <- max(hard_min, round(as.numeric(stats::quantile(x, probs = low_q,  na.rm = TRUE)), digits = 0))
      hi <- max(lo + 1,  round(as.numeric(stats::quantile(x, probs = high_q, na.rm = TRUE)), digits = 0))
    }

    c(min = lo, max = hi)
  }

  # nCount_RNA
  if (is.null(min.counts) || is.null(max.counts)) {
    cb <- suggest_bounds_percentile(
      x = md$nCount_RNA,
      low_q = auto_low_q,
      high_q = auto_high_q,
      hard_min = hard_min_counts,
      round_digits = round_digits
    )
    auto_thresholds$suggested_min.counts <- cb["min"]
    auto_thresholds$suggested_max.counts <- cb["max"]
    if (is.null(min.counts)) min.counts <- cb["min"]
    if (is.null(max.counts)) max.counts <- cb["max"]
  }

  # nFeature_RNA
  if (is.null(min.features) || is.null(max.features)) {
    fb <- suggest_bounds_percentile(
      x = md$nFeature_RNA,
      low_q = auto_low_q,
      high_q = auto_high_q,
      hard_min = hard_min_features,
      round_digits = round_digits
    )
    auto_thresholds$suggested_min.features <- fb["min"]
    auto_thresholds$suggested_max.features <- fb["max"]
    if (is.null(min.features)) min.features <- fb["min"]
    if (is.null(max.features)) max.features <- fb["max"]
  }

  if (isTRUE(verbose_thresholds)) {
    message(sprintf(
      "[%s] Thresholds: nCount_RNA in (%s, %s), nFeature_RNA in (%s, %s), percent.mt < %s",
      project, min.counts, max.counts, min.features, max.features, MT
    ))
    message(sprintf(
      "[%s] Auto settings (only applied where NULL): low_q=%.3f high_q=%.3f hard_min_counts=%s hard_min_features=%s rounding_digits=%s",
      project, auto_low_q, auto_high_q, hard_min_counts, hard_min_features, round_digits
    ))
  }

  # --------------------------------------------------------------------------
  # 2) Pre‐QC: scatter (nCount vs nFeature) and violin (nFeature, nCount, percent.mt)
  # --------------------------------------------------------------------------
  scatter_before <- FeatureScatter(
    object   = seurat_obj,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA"
  ) +
    geom_smooth(method = "lm", color = "darkblue", se = FALSE) +
    labs(
      title = paste0(project, ": Pre‐QC nCount vs nFeature"),
      x     = "nCount_RNA",
      y     = "nFeature_RNA"
    ) +
    NoLegend()

  violin_before <- VlnPlot(
    object   = seurat_obj,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol     = 3
  ) +
    plot_annotation(title = paste0(project, ": Pre‐QC Violin Metrics"))

  pre_qc_panel <- scatter_before + violin_before + plot_layout(ncol = 2)

  # --------------------------------------------------------------------------
  # 3) Filter cells by QC thresholds
  # --------------------------------------------------------------------------
  filtered_obj <- subset(
    x      = seurat_obj,
    subset = nFeature_RNA > min.features &
      nFeature_RNA < max.features &
      nCount_RNA   > min.counts   &
      nCount_RNA   < max.counts   &
      percent.mt   < MT
  )

  # --------------------------------------------------------------------------
  # 4) Normalize → VariableFeatures → Scale → PCA
  # --------------------------------------------------------------------------
  filtered_obj <- NormalizeData(
    filtered_obj,
    normalization.method = "LogNormalize",
    scale.factor = 10000
  )
  filtered_obj <- FindVariableFeatures(filtered_obj, selection.method = "vst", nfeatures = 2000)
  filtered_obj <- ScaleData(filtered_obj, features = rownames(filtered_obj))
  filtered_obj <- RunPCA(filtered_obj, features = VariableFeatures(filtered_obj))

  # --------------------------------------------------------------------------
  # 5) Elbow plot for PCs
  # --------------------------------------------------------------------------
  elbow_plot <- ElbowPlot(filtered_obj, ndims = 25) +
    labs(title = paste0(project, ": ElbowPlot (post‐QC)"))

  # --------------------------------------------------------------------------
  # 6) Cluster & UMAP on QC‐filtered cells
  # --------------------------------------------------------------------------
  filtered_obj <- FindNeighbors(filtered_obj, dims = 1:npc)
  filtered_obj <- FindClusters(filtered_obj, resolution = cluster_res)
  filtered_obj <- RunUMAP(filtered_obj, dims = 1:npc)

  # --------------------------------------------------------------------------
  # 7) Default Seurat violin of QC metrics by cluster (post‐QC)
  # --------------------------------------------------------------------------
  violin_cluster <- VlnPlot(
    object   = filtered_obj,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    group.by = "orig.ident",
    pt.size  = 0.5
  ) +
    labs(title = paste0(project, ": QC Metrics by Cluster (post‐QC)"))

  # --------------------------------------------------------------------------
  # 8) DoubletFinder: paramSweep → find.pK → homotypic → doubletFinder
  # --------------------------------------------------------------------------
  sweep.res.list <- paramSweep(filtered_obj, PCs = 1:20, sct = FALSE)
  sweep.stats     <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- DoubletFinder::find.pK(sweep.stats)
  bcmvn <- as.data.frame(bcmvn)   
  # minimal robustness across DF versions
  if (!("pK" %in% colnames(bcmvn))) bcmvn$pK <- rownames(bcmvn)
  bcmvn$BCmetric <- suppressWarnings(as.numeric(as.character(bcmvn$BCmetric)))
  
  optimal_pK <- bcmvn$pK[which.max(bcmvn$BCmetric)]
  optimal_pK <- as.numeric(as.character(optimal_pK))
  
  
  
  #replaced this for run on flames benchark
  #bcmvn           <- find.pK(sweep.stats)
  #optimal_pK <- bcmvn %>%
  #  filter(BCmetric == max(BCmetric, na.rm = TRUE)) %>%
  #  slice(1) %>%                     # just in case ties
  #  pull(pK) %>%
  #  as.character() %>%
  #  as.numeric()

  annotations    <- filtered_obj@meta.data$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations)
  nExp_poi       <- round(doublet_rate * ncol(filtered_obj))
  nExp_adj       <- round(nExp_poi * (1 - homotypic.prop))

  filtered_obj <- doubletFinder(
    filtered_obj,
    PCs        = 1:20,
    pN         = 0.25,
    pK         = optimal_pK,
    nExp       = nExp_adj,
    reuse.pANN = FALSE,
    sct        = FALSE
  )

  colnames(filtered_obj@meta.data) <- sub(
    pattern     = "^DF.classifications_.*$",
    replacement = "DF.classifications",
    x           = colnames(filtered_obj@meta.data)
  )

  # --------------------------------------------------------------------------
  # 9) Summarize doublet vs singlet
  # --------------------------------------------------------------------------
  doublet_table <- filtered_obj@meta.data %>%
    group_by(DF.classifications) %>%
    summarize(
      Median_nCount_RNA   = median(nCount_RNA),
      Median_nFeature_RNA = median(nFeature_RNA),
      Count               = n()
    ) %>%
    ungroup()

  # --------------------------------------------------------------------------
  # 10) UMAP: Singlet vs Doublet
  # --------------------------------------------------------------------------
  umap_doublets <- DimPlot(
    object    = filtered_obj,
    reduction = "umap",
    group.by  = "DF.classifications"
  ) +
    labs(title = paste0(project, ": UMAP (Singlet vs Doublet)")) +
    NoLegend()

  obj_with_doublets <- filtered_obj  # preserve before subsetting

  # --------------------------------------------------------------------------
  # 11) Subset to Singlets Only
  # --------------------------------------------------------------------------
  filtered_obj <- subset(filtered_obj, subset = DF.classifications == "Singlet")

  # --------------------------------------------------------------------------
  # 12) UMAP of Singlets Only
  # --------------------------------------------------------------------------
  umap_singlets <- DimPlot(
    object    = filtered_obj,
    reduction = "umap",
    label     = TRUE
  ) +
    labs(title = paste0(project, ": UMAP (Singlets Only)")) +
    NoLegend()

  # --------------------------------------------------------------------------
  # 13) Scatter: nCount vs nFeature (post‐QC & doublet removal)
  # --------------------------------------------------------------------------
  scatter_after <- FeatureScatter(
    object   = filtered_obj,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA"
  ) +
    geom_smooth(method = "lm", color = "black", se = FALSE) +
    labs(
      title = paste0(project, ": Post‐QC nCount vs nFeature"),
      x     = "nCount_RNA",
      y     = "nFeature_RNA"
    ) +
    NoLegend()

  # --------------------------------------------------------------------------
  # 14) Histogram of percent.mt (post‐QC singlets)
  # --------------------------------------------------------------------------
  hist_mt <- ggplot(filtered_obj@meta.data, aes(x = percent.mt)) +
    geom_histogram(fill = "#66A61E", bins = 30, alpha = 0.7) +
    labs(
      title = paste0(project, ": Histogram of percent.mt (Singlets)"),
      x     = "percent.mt",
      y     = "Cell Count"
    ) +
    theme_minimal()

  feature1 <- FeaturePlot(filtered_obj, features = "nCount_RNA")
  feature2 <- FeaturePlot(filtered_obj, features = "nFeature_RNA")

  # --------------------------------------------------------------------------
  # 15) Build post‐QC plot grid (NOTE: this is not 2×3 as written; preserved)
  # --------------------------------------------------------------------------
  post_qc_panel <- (elbow_plot + umap_singlets + scatter_after) /
    (violin_cluster + umap_doublets + feature1 + feature2) +
    plot_annotation(
      title = paste0(project, ": Post‐QC & Doublet Removal"),
      theme = theme(plot.title = element_text(size = 16, face = "bold"))
    )

  # --------------------------------------------------------------------------
  # 16) Compile summary metrics into a data.frame & tableGrob
  # --------------------------------------------------------------------------
  summary_metrics <- c(
    Sample_ID                               = project,
    Cells_before_QC                         = ncol(seurat_obj),
    Cells_after_QC                          = ncol(obj_with_doublets),
    Cells_after_doublet_removal             = ncol(filtered_obj),
    Median_nFeature_before_QC               = median(seurat_obj$nFeature_RNA),
    Median_nCount_before_QC                 = median(seurat_obj$nCount_RNA),
    Median_nFeature_post_QC                 = median(obj_with_doublets$nFeature_RNA),
    Median_nCount_post_QC                   = median(obj_with_doublets$nCount_RNA),
    Median_nFeature_after_doublet_removal   = median(filtered_obj$nFeature_RNA),
    Median_nCount_after_doublet_removal     = median(filtered_obj$nCount_RNA),
    Min_Features_threshold                  = min.features,
    Max_Features_threshold                  = max.features,
    Min_Counts_threshold                    = min.counts,
    Max_Counts_threshold                    = max.counts,
    MT_Percent_threshold                    = MT,
    Used_PCs                                = npc,
    Doublet_rate_assumed                    = doublet_rate,
    Median_percent_mt_before_QC             = median(seurat_obj$percent.mt),
    Median_percent_mt_post_QC               = median(obj_with_doublets$percent.mt),
    Median_percent_mt_after_doublet_removal = median(filtered_obj$percent.mt),
    Auto_suggested_min.counts               = auto_thresholds$suggested_min.counts,
    Auto_suggested_max.counts               = auto_thresholds$suggested_max.counts,
    Auto_suggested_min.features             = auto_thresholds$suggested_min.features,
    Auto_suggested_max.features             = auto_thresholds$suggested_max.features,
    Auto_low_q                              = auto_thresholds$auto_low_q,
    Auto_high_q                             = auto_thresholds$auto_high_q,
    Auto_hard_min_counts                    = auto_thresholds$hard_min_counts,
    Auto_hard_min_features                  = auto_thresholds$hard_min_features,
    Auto_round_digits_used                  = auto_thresholds$round_digits_used
  )

  summary_metrics_df <- data.frame(
    Metric           = names(summary_metrics),
    Value            = as.character(summary_metrics),
    row.names        = NULL,
    stringsAsFactors = FALSE
  )

  summary_table_grob <- tableGrob(summary_metrics_df, rows = NULL)
  print(summary_table_grob)

  # --------------------------------------------------------------------------
  # 17) Return all outputs
  # --------------------------------------------------------------------------
  return(list(
    pre_qc_panel          = pre_qc_panel,
    post_qc_panel         = post_qc_panel,
    summary_table_grob    = summary_table_grob,
    singlet_seurat_object = filtered_obj,
    doublet_table         = doublet_table,
    summary_metrics_df    = summary_metrics_df,
    auto_thresholds       = auto_thresholds
  ))
}
