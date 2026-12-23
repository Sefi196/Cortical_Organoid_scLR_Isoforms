#!/usr/bin/env Rscript
# =============================================================================
# FLAMES isoform coverage on the subsampled transcript BAMs (run by run_coverage_qc.sh
# inside the FLAMESv2 conda env, clean environment).
#   get_coverage()  per-transcript read coverage along 100 bins (transcripts with >= 10 reads,
#                   primary alignments with MAPQ >= 5); bin value = fraction of the
#                   transcript's reads covering that position
#   plot_coverage() coverage profiles by transcript length bin, one page per organoid
# The profiles are also exported as a table for the supplementary figure, using plot_coverage's
# own summary: weighted mean per fixed length bin, weights from FLAMES:::weight_transcripts
# (default sigmoid on read counts).
# Arg: folder of subsampled transcript BAMs. Output (sibling flames/ folder):
#   flames_coverage.rds (list of get_coverage results), flames_coverage_by_sample.pdf,
#   flames_coverage_profiles.csv (sample x length bin x position)
# =============================================================================
suppressPackageStartupMessages(library(FLAMES))

sub_dir <- commandArgs(trailingOnly = TRUE)[1]          # folder of subsampled transcript BAMs
out_dir <- file.path(dirname(sub_dir), "flames")
rds <- file.path(out_dir, "flames_coverage.rds")
LENGTH_BINS <- c(0, 1, 2, 5, Inf)                         # kb

if (file.exists(rds)) {
  cov <- readRDS(rds)
} else {
  bams <- sort(Sys.glob(file.path(sub_dir, "org_*_transcript_sub.bam")))
  names(bams) <- sub("_transcript_sub.bam$", "", basename(bams))
  cov <- lapply(bams, function(b) {
    message("get_coverage: ", basename(b))
    get_coverage(b, min_counts = 10)
  })
  saveRDS(cov, rds)
  pdf(file.path(out_dir, "flames_coverage_by_sample.pdf"), width = 6, height = 4)
  for (s in names(cov)) print(plot_coverage(cov[[s]]) + ggplot2::ggtitle(s))
  dev.off()
}

bin_labels <- c("<1 kb", "1-2 kb", "2-5 kb", ">5 kb")
pos_cols <- paste0("coverage_", 1:100)
profiles <- do.call(rbind, lapply(names(cov), function(s) {
  x <- as.data.frame(cov[[s]])
  x$length_bin <- cut(x$tr_length / 1000, breaks = LENGTH_BINS, labels = bin_labels)
  x$weight <- FLAMES:::weight_transcripts(x$read_counts)
  do.call(rbind, lapply(split(x, x$length_bin, drop = TRUE), function(b) {
    data.frame(sample = s, length_bin = b$length_bin[1], n_transcripts = nrow(b),
               n_reads = sum(b$read_counts), position = 1:100,
               coverage = vapply(pos_cols, function(p) stats::weighted.mean(b[[p]], b$weight), numeric(1)))
  }))
}))
write.csv(profiles, file.path(out_dir, "flames_coverage_profiles.csv"), row.names = FALSE)
message("FLAMES coverage done: ", length(cov), " samples")
