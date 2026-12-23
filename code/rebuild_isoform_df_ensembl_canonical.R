#!/usr/bin/env Rscript

# Rebuild isoform annotations with Ensembl canonical transcript status.
# This script does not overwrite the existing output/marker_analysis/isoform_df.rds.

suppressPackageStartupMessages({
  library(biomaRt)
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
})

project_dir <- "."

input_isoform_df <- file.path(project_dir, "output", "marker_analysis", "isoform_df.rds")
out_dir <- file.path(project_dir, "output", "marker_analysis_ensembl_canonical")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_rds <- file.path(out_dir, "isoform_df_ensembl_canonical.rds")
out_csv <- file.path(out_dir, "isoform_df_ensembl_canonical.csv")
out_audit <- file.path(out_dir, "isoform_df_ensembl_canonical_audit.csv")

message("Reading feature list from: ", input_isoform_df)
old_isoform_df <- readRDS(input_isoform_df)

features <- old_isoform_df |>
  dplyr::select(feature) |>
  dplyr::distinct()

base_df <- features |>
  dplyr::mutate(
    is_novel = stringr::str_detect(feature, "^BambuTx"),
    id_part = sub("-.*$", "", feature),
    gene_symbol_from_feature = sub("^[^-]+-", "", feature),
    enst_id_versioned = dplyr::if_else(
      stringr::str_detect(id_part, "^ENST"),
      id_part,
      NA_character_
    ),
    enst_id_bare = dplyr::if_else(
      !is.na(enst_id_versioned),
      sub("\\.[0-9]+$", "", enst_id_versioned),
      NA_character_
    )
  ) |>
  dplyr::select(-id_part)

known_tx <- base_df |>
  dplyr::filter(!is.na(enst_id_bare)) |>
  dplyr::pull(enst_id_bare) |>
  unique()

message("Features: ", nrow(base_df))
message("Known ENST transcripts to annotate: ", length(known_tx))
message("Novel BambuTx transcripts: ", sum(base_df$is_novel))

connect_ensembl <- function() {
  mirrors <- c("useast", "uswest", "asia", "www")
  last_error <- NULL

  for (mirror in mirrors) {
    message("Connecting to Ensembl BioMart mirror: ", mirror)
    mart <- tryCatch(
      biomaRt::useEnsembl(
        biomart = "genes",
        dataset = "hsapiens_gene_ensembl",
        mirror = mirror
      ),
      error = function(e) {
        last_error <<- e
        NULL
      }
    )
    if (!is.null(mart)) return(mart)
  }

  stop("Could not connect to Ensembl BioMart. Last error: ", conditionMessage(last_error))
}

mart <- connect_ensembl()

available_attrs <- biomaRt::listAttributes(mart)$name
required_attrs <- c(
  "ensembl_transcript_id",
  "transcript_version",
  "transcript_biotype",
  "external_gene_name",
  "hgnc_symbol",
  "transcript_appris",
  "transcript_is_canonical"
)

missing_attrs <- setdiff(required_attrs, available_attrs)
if (length(missing_attrs) > 0) {
  stop(
    "BioMart is missing required attributes: ",
    paste(missing_attrs, collapse = ", "),
    "\nRun biomaRt::listAttributes(mart) to inspect current attribute names."
  )
}

fetch_biomart_chunk <- function(tx_ids) {
  biomaRt::getBM(
    attributes = required_attrs,
    filters = "ensembl_transcript_id",
    values = tx_ids,
    mart = mart
  ) |>
    dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
}

chunks <- split(known_tx, ceiling(seq_along(known_tx) / 5000))

message("Fetching BioMart annotations in ", length(chunks), " chunks")
anno <- lapply(seq_along(chunks), function(i) {
  message("  chunk ", i, " / ", length(chunks), " (", length(chunks[[i]]), " transcripts)")
  fetch_biomart_chunk(chunks[[i]])
}) |>
  dplyr::bind_rows() |>
  dplyr::distinct()

message("BioMart rows returned: ", nrow(anno))

anno_clean <- anno |>
  dplyr::mutate(
    transcript_version = as.character(transcript_version),
    enst_id_versioned_biomart = dplyr::if_else(
      is.na(transcript_version) | transcript_version == "",
      ensembl_transcript_id,
      paste0(ensembl_transcript_id, ".", transcript_version)
    ),
    ensembl_canonical_raw = transcript_is_canonical,
    is_ensembl_canonical = transcript_is_canonical %in% c(1, "1", TRUE, "true", "TRUE"),
    is_appris_principal = stringr::str_detect(
      dplyr::coalesce(transcript_appris, ""),
      "^principal"
    )
  ) |>
  dplyr::group_by(ensembl_transcript_id) |>
  dplyr::arrange(
    dplyr::desc(is_ensembl_canonical),
    dplyr::desc(is_appris_principal),
    .by_group = TRUE
  ) |>
  dplyr::slice(1) |>
  dplyr::ungroup()

new_isoform_df <- base_df |>
  dplyr::left_join(
    anno_clean,
    by = c("enst_id_bare" = "ensembl_transcript_id")
  ) |>
  dplyr::mutate(
    gene_symbol = dplyr::coalesce(
      dplyr::na_if(hgnc_symbol, ""),
      dplyr::na_if(external_gene_name, ""),
      gene_symbol_from_feature
    ),
    transcript_biotype = dplyr::case_when(
      is_novel ~ "Novel",
      is.na(transcript_biotype) | transcript_biotype == "" ~ "Unannotated",
      TRUE ~ transcript_biotype
    ),
    biotype_group = dplyr::case_when(
      transcript_biotype == "protein_coding" ~ "Protein coding",
      transcript_biotype == "lncRNA" ~ "lncRNA",
      transcript_biotype == "nonsense_mediated_decay" ~ "NMD",
      transcript_biotype == "retained_intron" ~ "Retained intron",
      stringr::str_detect(transcript_biotype, "pseudogene") ~ "Pseudogene",
      transcript_biotype == "Novel" ~ "Novel",
      transcript_biotype == "Unannotated" ~ "Unannotated",
      TRUE ~ "Other"
    ),
    is_ensembl_canonical = dplyr::if_else(
      is.na(is_ensembl_canonical),
      FALSE,
      is_ensembl_canonical
    ),
    is_appris_principal = dplyr::if_else(
      is.na(is_appris_principal),
      FALSE,
      is_appris_principal
    ),
    is_canonical = is_ensembl_canonical
  ) |>
  dplyr::select(
    feature,
    is_novel,
    enst_id_versioned,
    enst_id_bare,
    gene_symbol,
    gene_symbol_from_feature,
    external_gene_name,
    hgnc_symbol,
    transcript_biotype,
    biotype_group,
    transcript_appris,
    is_appris_principal,
    ensembl_canonical_raw,
    is_ensembl_canonical,
    is_canonical
  )

audit_df <- new_isoform_df |>
  dplyr::count(biotype_group, is_canonical, name = "n") |>
  dplyr::arrange(biotype_group, dplyr::desc(is_canonical))

message("Canonical counts by biotype_group:")
print(audit_df)

message("Writing: ", out_rds)
saveRDS(new_isoform_df, out_rds)

message("Writing: ", out_csv)
readr::write_csv(new_isoform_df, out_csv)

message("Writing: ", out_audit)
readr::write_csv(audit_df, out_audit)

message("Done.")
