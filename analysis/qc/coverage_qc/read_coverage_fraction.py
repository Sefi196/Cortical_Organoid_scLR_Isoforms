#!/usr/bin/env python3
"""Per-read isoform coverage from a transcript-aligned (realign2transcript) BAM.

For every primary alignment: the fraction of the transcript it spans, the uncovered
bases at the transcript's 5' and 3' ends, the transcript length, the read length (soft clips included) and the MAPQ
(FLAMES get_coverage keeps MAPQ >= 5). Writes one
summary row per read to stdout (tab-separated), for plotting coverage fractions by
sample and transcript length.

usage: read_coverage_fraction.py <transcript_sub.bam> <sample>
"""
import sys

import pysam

bam_path, sample = sys.argv[1], sys.argv[2]
print("sample\ttranscript\ttx_length\tspan\tcoverage_fraction\tgap_5p\tgap_3p\tmapq\tread_length")
with pysam.AlignmentFile(bam_path, "rb") as bam:
    for r in bam:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        tx_len = bam.get_reference_length(r.reference_name)
        span = r.reference_end - r.reference_start
        print(f"{sample}\t{r.reference_name}\t{tx_len}\t{span}\t{span / tx_len:.4f}\t"
              f"{r.reference_start}\t{tx_len - r.reference_end}\t{r.mapping_quality}\t{r.infer_read_length()}")
