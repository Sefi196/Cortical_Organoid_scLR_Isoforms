library(Seurat)
library(qs)
library(dplyr)

# ── 1. Load Seurat and extract clean transcript IDs ───────────────────────
merged_cortex <- qs::qread("output/seurat_objects/merged_all_stages/harm_iso_all_stages.with_meta.qs")

seurat_ids <- rownames(merged_cortex[["iso"]])

# Anchor regex to ENST or BambuTx — avoids hyphenated gene names (e.g. HLA-A)
# breaking the strip
transcript_ids_clean <- ifelse(
  grepl("^ENST", seurat_ids),
  sub("^(ENST[0-9]+).*$", "\\1", seurat_ids),      # bare ENST, no version
  sub("^(BambuTx[0-9]+).*$", "\\1", seurat_ids)    # bare BambuTx
)

cat("Total isoforms in Seurat:  ", length(transcript_ids_clean), "\n")
cat("  Known (ENST):            ", sum(grepl("^ENST", transcript_ids_clean)), "\n")
cat("  Novel (BambuTx):         ", sum(grepl("^BambuTx", transcript_ids_clean)), "\n")
cat("  Sample IDs after strip:  \n")
print(head(transcript_ids_clean, 10))

# ── 2. Load GTF ───────────────────────────────────────────────────────────
gtf_path <- "data/ref_files/isoform_annotated.gtf"

cat("\nReading GTF...\n")
gtf <- read.table(gtf_path,
                  sep          = "\t",
                  quote        = "",
                  comment.char = "#",
                  header       = FALSE,
                  stringsAsFactors = FALSE)

colnames(gtf) <- c("seqname","source","feature","start","end",
                   "score","strand","frame","attributes")

# ── 3. Extract transcript_id from attributes ──────────────────────────────
cat("Extracting transcript_ids from GTF attributes...\n")
gtf$transcript_id <- sapply(gtf$attributes, function(a) {
  m <- regmatches(a, regexpr('transcript_id "[^"]+"', a))
  if (length(m) == 0) return(NA_character_)
  sub('transcript_id "([^"]+)"', "\\1", m)
})

# Strip version from GTF transcript_id for matching (ENST only, BambuTx has none)
gtf$transcript_id_bare <- ifelse(
  grepl("^ENST", gtf$transcript_id),
  sub("^(ENST[0-9]+).*$", "\\1", gtf$transcript_id),
  gtf$transcript_id   # BambuTx — leave as-is
)

cat("Unique transcripts in GTF:", length(unique(na.omit(gtf$transcript_id))), "\n")

# ── 4. Sanity check matching before subsetting ────────────────────────────
matched   <- transcript_ids_clean %in% gtf$transcript_id_bare
unmatched <- transcript_ids_clean[!matched]

cat("\nMatching summary:\n")
cat("  Matched in GTF:  ", sum(matched), "\n")
cat("  Unmatched:       ", sum(!matched), "\n")
if (length(unmatched) > 0) {
  cat("  Sample unmatched:\n")
  print(head(unmatched, 10))
}

# ── 5. Subset GTF ─────────────────────────────────────────────────────────
# Keep gene-level rows (transcript_id is NA) + all rows for matched transcripts
gtf_sub <- gtf[is.na(gtf$transcript_id_bare) |
                 gtf$transcript_id_bare %in% transcript_ids_clean, ]

cat("\nGTF subsetting:\n")
cat("  Rows in original GTF:    ", nrow(gtf), "\n")
cat("  Rows in subset GTF:      ", nrow(gtf_sub), "\n")
cat("  Transcripts retained:    ", length(unique(na.omit(gtf_sub$transcript_id_bare))), "\n")

# ── 6. Write output (original 9 GTF columns only) ────────────────────────
out_path <- "output/sqanti/for_sqanti.gtf"

write.table(gtf_sub[, 1:9],
            file      = out_path,
            sep       = "\t",
            quote     = FALSE,
            row.names = FALSE,
            col.names = FALSE)

cat("\nDone — written to:", out_path, "\n")
