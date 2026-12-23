#!/usr/bin/env Rscript
# DTUrtle, all pairwise contrasts between the REVISED broad cell-type groups (reviewer response, 2026-12-09): aRG, oRG, IP, preplate,
# deep-layer PNs, upper-layer PNs, interneurons, astroglia, OPC (code/broad_celltype_groups.R) -> 36 contrasts. Same object, filtering
# and settings as dturtle_job.R (old 7-group run, output/DTU/DTUrtle_lineage_no_mt, 21 contrasts, 9 h 40 min, 204 GB peak).
# Resumable: contrasts whose final dturtle_<contrast>.qs exists are skipped. DTU_DRYRUN=1 stops after printing the groups and contrasts.
# Submit:  sbatch code/dturtle_broad_v2.slurm   (writes to output/DTU/DTUrtle_broad_v2_no_mt/)

# --- fail fast & log info ---
options(error = function() { traceback(2); q(status = 1) })
cat("Starting DTUrtle batch at", as.character(Sys.time()), "\n")
cat("SLURM_CPUS_PER_TASK:", Sys.getenv("SLURM_CPUS_PER_TASK", "unset"), "\n")

# --- packages ---
suppressPackageStartupMessages({
  library(DTUrtle)
  library(Seurat)
  library(dplyr)
  library(qs)
})

# --- parallel per Slurm ---
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
if (is.na(ncores) || ncores < 1) ncores <- 1
biocpar <- BiocParallel::MulticoreParam(ncores)

# --- load merged object ---
#obj <- qs::qread("output/seurat_objects/merged_all_stages/merged_rna_iso_all_stages_updated_subclusters_org.qs")

#obj <- qs::qread("output/seurat_objects/merged_all_stages/merged_all_broad_inter.qs")

obj <- qread("output/seurat_objects/no_mt_iso_assays/harm_iso_all_stages_no_mt.qs")
DefaultAssay(obj) <- "iso"
obj <- JoinLayers(obj)

# --- revised broad groups (reviewer response 2026-12-09; code/broad_celltype_groups.R): 9 groups, Other dropped ---
source("code/broad_celltype_groups.R")
obj@meta.data$broad <- broad_group(obj@meta.data$celltype)          # errors on any unrecognised cell-type label
obj <- subset(obj, subset = broad != "Other")

message("Cells after filtering: ", ncol(obj))
message("Broad group breakdown:")
print(table(factor(obj@meta.data$broad, levels = BROAD_ORDER)))

# --- tx2gene from iso assay rownames ---
iso_names <- rownames(GetAssayData(obj, assay = "iso", layer = "counts"))
tx2gene <- data.frame(
  transcript_id = iso_names,
  gene_id       = sub("^[^-]+-", "", iso_names),
  stringsAsFactors = FALSE
)

# --- pd (metadata) ---
pd <- obj@meta.data[, , drop = FALSE]
pd$cond <- pd$broad
rownames(pd) <- colnames(obj)

# --- group levels ---
all_levels <- BROAD_ORDER

present_levels <- intersect(all_levels, unique(pd$cond))
message("Lineage groups present: ", paste(present_levels, collapse = ", "))

if (length(present_levels) < 2) stop("Need at least 2 groups")

# --- all pairwise contrasts ---
contrasts <- t(combn(present_levels, 2))
colnames(contrasts) <- c("A", "B")
message("Total pairwise comparisons: ", nrow(contrasts))
print(contrasts)
if (nzchar(Sys.getenv("DTU_DRYRUN"))) { cat("DTU_DRYRUN set: stopping before DTUrtle\n"); quit(status = 0) }

# --- output base ---
out_base <- "output/DTU/DTUrtle_broad_v2_no_mt"                # old 7-group results stay in DTUrtle_lineage_no_mt
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

# --- save run metadata ---
write.csv(as.data.frame(table(obj@meta.data$broad)),
          file.path(out_base, "_cell_counts.csv"),
          row.names = FALSE)
write.csv(tx2gene,
          file.path(out_base, "tx2gene.csv"),
          row.names = FALSE)

message("Outputs will be saved to: ", out_base)

# --- run one contrast ---
run_one_contrast <- function(A, B) {
  contrast_name <- paste0(A, "_vs_", B)
  message("\n==== Running contrast: ", contrast_name, " ====")
  out_dir <- file.path(out_base, contrast_name)
  final_qs <- file.path(out_dir, paste0("dturtle_", contrast_name, ".qs"))
  if (file.exists(final_qs)) { message("already done, skipping: ", contrast_name); return(invisible(TRUE)) }   # resume after a restart
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # subset to cells in these two groups
  pd_sub <- pd[pd$cond %in% c(A, B), , drop = FALSE]
  pd_sub$cond <- factor(pd_sub$cond, levels = c(A, B))
  pd_sub <- droplevels(pd_sub)
  
  cells_keep <- intersect(colnames(obj), rownames(pd_sub))
  message("Cells in comparison: ", length(cells_keep),
          " (", A, ": ", sum(pd_sub$cond == A),
          ", ", B, ": ", sum(pd_sub$cond == B), ")")
  
  if (length(cells_keep) < 10) {
    warning("Too few cells for ", contrast_name, "; skipping.")
    return(invisible(NULL))
  }
  
  obj_sub <- subset(obj, cells = cells_keep)
  
  # run DTUrtle
  dturtle <- tryCatch({
    run_drimseq(
      counts             = obj_sub,
      tx2gene            = tx2gene,
      pd                 = pd_sub,
      id_col             = NULL,
      cond_col           = "cond",
      cond_levels        = c(A, B),
      filtering_strategy = "sc",
      add_pseudocount    = FALSE,
      BPPARAM            = biocpar,
      force_dense        = TRUE
    )
  }, error = function(e) {
    message("run_drimseq failed for ", contrast_name, ": ", e$message)
    return(NULL)
  })
  if (is.null(dturtle)) return(invisible(NULL))
  
  qs::qsave(dturtle,
            file.path(out_dir, paste0("dturtle_", contrast_name, "_raw.qs")))
  
  dturtle <- tryCatch({
    posthoc_and_stager(dturtle = dturtle, ofdr = 0.01)
  }, error = function(e) {
    message("posthoc_and_stager failed for ", contrast_name, ": ", e$message)
    return(NULL)
  })
  if (is.null(dturtle)) return(invisible(NULL))
  
  dturtle <- tryCatch({
    create_dtu_table(dturtle = dturtle)
  }, error = function(e) {
    message("create_dtu_table failed for ", contrast_name, ": ", e$message)
    return(NULL)
  })
  if (is.null(dturtle)) return(invisible(NULL))
  
  qs::qsave(dturtle,
            file.path(out_dir, paste0("dturtle_", contrast_name, ".qs")))
  
  if (!is.null(dturtle$dtu_table)) {
    tbl <- dturtle$dtu_table
    write.csv(tbl,
              file.path(out_dir, paste0("dtu_table_", contrast_name, ".csv")),
              row.names = FALSE)
    
    if ("isoform_switch_q_value" %in% colnames(tbl)) {
      write.csv(subset(tbl, isoform_switch_q_value <= 0.01),
                file.path(out_dir,
                          paste0("dtu_sig_isoforms_", contrast_name, ".csv")),
                row.names = FALSE)
    }
    if ("gene_switch_q_value" %in% colnames(tbl)) {
      write.csv(subset(tbl, gene_switch_q_value <= 0.01),
                file.path(out_dir,
                          paste0("dtu_sig_genes_", contrast_name, ".csv")),
                row.names = FALSE)
    }
  }
  
  # summary
  sink(file.path(out_dir, paste0("summary_", contrast_name, ".txt")))
  cat("Contrast:", contrast_name, "\n")
  cat("Cells:", length(cells_keep), "\n")
  if (!is.null(dturtle$dtu_table)) {
    cat("Rows in dtu_table:", nrow(dturtle$dtu_table), "\n")
    if ("isoform_switch_q_value" %in% colnames(dturtle$dtu_table)) {
      cat("Isoforms OFDR <= 0.01:",
          sum(dturtle$dtu_table$isoform_switch_q_value <= 0.01,
              na.rm = TRUE), "\n")
    }
    if ("gene_switch_q_value" %in% colnames(dturtle$dtu_table)) {
      cat("Genes OFDR <= 0.01:",
          sum(dturtle$dtu_table$gene_switch_q_value <= 0.01,
              na.rm = TRUE), "\n")
    }
  }
  sink()
  
  message("✓ Finished: ", contrast_name)
  invisible(TRUE)
}

# --- run all pairwise ---
apply(contrasts, 1, function(x) run_one_contrast(x[1], x[2]))

cat("Finished DTUrtle batch at", as.character(Sys.time()), "\n")