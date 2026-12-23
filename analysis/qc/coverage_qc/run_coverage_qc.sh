#!/usr/bin/env bash
# =============================================================================
# Coverage QC supplement: gene-body coverage (RSeQC) and isoform coverage (FLAMES).
# Input: the FLAMES v2 run (Nov 2025) archived in
#   data/flames_output.tar   (uncompressed, 1.45 TB)
#     org_<s>_align2genome.bam        genome alignments    -> RSeQC geneBody_coverage.py
#     org_<s>_realign2transcript.bam  transcript alignments -> FLAMES get_coverage / plot_coverage
#                                                              + per-read coverage fraction
# Each BAM is streamed straight out of the tar (byte offset from `tar -tvR`, see
# output/qc_coverage/ref/tar_member_offsets.txt; data start = (header block + 1) * 512),
# so nothing is extracted. A fixed-seed 1% random subsample of primary alignments is kept
# (secondary, supplementary and unmapped dropped).
# Every step writes its output and is skipped when it exists, so a rerun resumes
# (interactive-node background jobs end with the session).
# Run from the project root:  bash analysis/qc/coverage_qc/run_coverage_qc.sh
# =============================================================================
set -euo pipefail

ROOT=$(pwd)   # run from the project folder
TAR=data/flames_output.tar
OUT=$ROOT/output/qc_coverage
SUB=$OUT/subsampled_flamesv2
OFFSETS=$OUT/ref/tar_member_offsets.txt
SAMTOOLS=samtools
RSEQC_PY=$ROOT/py_env_rseqc/bin
FLAMES_ENV=path/to/conda/envs/FLAMESv2
SAMPLES="1A 1B 3A 3B 3C 6A 6B 6C"
FRACTION=0.01
SEED=1441

mkdir -p "$SUB" "$OUT"/rseqc "$OUT"/flames "$OUT"/logs
log() { echo "[$(date '+%F %T')] $*"; }

stream_member() {   # $1 member name -> BAM bytes on stdout
  local blk size
  read -r blk size < <(awk -v m="$1" '$3 == m {print $1, $2}' "$OFFSETS")
  [[ -n "$blk" ]] || { echo "member $1 not in $OFFSETS" >&2; return 1; }
  # head closes the pipe once the member is read; tail's SIGPIPE is expected, so no pipefail here
  ( set +o pipefail; tail -c +$(( (blk + 1) * 512 + 1 )) "$TAR" | head -c "$size" )
}

subsample() {   # $1 member  $2 out.bam  $3 sort (yes/no)
  local member=$1 out=$2 sort=$3
  if [[ -s "$out.bai" ]]; then log "skip (exists) $(basename "$out")"; return; fi
  log "subsample $member (fraction $FRACTION)"
  stream_member "$member" |
    "$SAMTOOLS" view -b -F 0x904 --subsample "$FRACTION" --subsample-seed $SEED -o "$out.tmp" -
  if [[ $sort == yes ]]; then
    "$SAMTOOLS" sort -o "$out.sorted.tmp" "$out.tmp" && mv "$out.sorted.tmp" "$out.tmp"
  fi
  mv "$out.tmp" "$out"
  "$SAMTOOLS" index "$out"
  log "  wrote $(basename "$out"): $("$SAMTOOLS" view -c "$out") alignments"
}

# ---- 1. genome BAMs -> RSeQC gene-body coverage ------------------------------------------------
for s in $SAMPLES; do
  subsample "org_${s}_align2genome.bam" "$SUB/org_${s}_genome_sub.bam" no
done
HK=$OUT/ref/hg38.HouseKeepingGenes.bed
[[ -s "$HK" ]] || zcat "$OUT/ref/hg38.HouseKeepingGenes.bed.gz" > "$HK"
if [[ ! -s "$OUT/rseqc/geneBodyCoverage.geneBodyCoverage.txt" ]]; then
  log "RSeQC geneBody_coverage on ${SAMPLES// /, }"
  ls "$SUB"/org_*_genome_sub.bam > "$OUT/rseqc/bam_list.txt"
  (cd "$OUT/rseqc" && "$RSEQC_PY/python" "$RSEQC_PY/geneBody_coverage.py" \
      -r "$HK" -i bam_list.txt -o geneBodyCoverage -f pdf)
else
  log "skip (exists) RSeQC"
fi

# ---- 2. transcript BAMs -> FLAMES isoform coverage + per-read coverage fraction ----------------
for s in $SAMPLES; do
  subsample "org_${s}_realign2transcript.bam" "$SUB/org_${s}_transcript_sub.bam" yes
done
for s in $SAMPLES; do
  f=$OUT/flames/org_${s}_read_coverage_fraction.tsv
  if [[ -s "$f" ]]; then log "skip (exists) $(basename "$f")"; continue; fi
  "$RSEQC_PY/python" "$ROOT/analysis/qc/coverage_qc/read_coverage_fraction.py" \
      "$SUB/org_${s}_transcript_sub.bam" "org_${s}" > "$f.tmp" && mv "$f.tmp" "$f"
  log "wrote $(basename "$f")"
done
if [[ ! -s "$OUT/flames/flames_coverage.rds" ]]; then
  log "FLAMES get_coverage / plot_coverage"
  (cd "$OUT/flames" && env -i HOME="$HOME" PATH="$FLAMES_ENV/bin:/usr/bin:/bin" \
      "$FLAMES_ENV/bin/Rscript" --vanilla "$ROOT/analysis/qc/coverage_qc/flames_coverage.R" "$SUB")
else
  log "skip (exists) FLAMES"
fi
log "done"
