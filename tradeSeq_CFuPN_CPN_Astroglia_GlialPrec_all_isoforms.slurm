#!/bin/bash
#SBATCH --partition=bigmem
#SBATCH --nodes=1
#SBATCH --job-name="tradeSeq_4lin_all"
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=800GB    # >= 745GB is what routes the job to bigmem (cluster lua filter)
#SBATCH --time=7-0:0:00

# =============================================================================
# Production tradeSeq run: the full eligible isoform universe across the four
# URD lineages (CFuPN, CPN, Astroglia, GlialPrec).
#
# The script reads SLURM_CPUS_PER_TASK, so the 32 cores requested above drive
# fitGAM (MulticoreParam) and the RSEC clustering (ncores). Off SLURM it falls
# back to 1 core; export N_CORES to override either way.
#
# Every expensive stage (fitGAM, the tradeSeq tests, the joint and per-lineage
# RSEC clusterings) is checkpointed to the output folder, so re-submitting this
# job resumes rather than recomputing. The input-prep stage has already run
# (full_4lineage_inputs.rds is on disk); fitGAM is the first thing this job
# will actually do.
#
# R 4.5.0-update: the project renv library is built for R 4.5, NOT the R/4.4.0
# used by the older DTU/tradeSeq jobs in code/.
# =============================================================================

module purge
module load GCC/11.3.0 OpenMPI/4.1.4
module load R/4.5.0-update

PROJ="."
OUT="$PROJ/output/uzquiano_label_transfer_no_mt_iso/tradseq_4lineage_all_isoforms"

mkdir -p "$OUT/logs"

cd "$PROJ"          # so the project .Rprofile activates renv (do NOT use --vanilla)

echo "host   : $(hostname)"
echo "job    : ${SLURM_JOB_ID}"
echo "cores  : ${SLURM_CPUS_PER_TASK}"
echo "mem    : ${SLURM_MEM_PER_NODE} MB"
echo "start  : $(date)"
Rscript -e 'cat(R.version.string, "\n")'

# Keep the BLAS/OpenMP threads out of the way of the 32 forked R workers.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

set -e
Rscript "$PROJ/tradeSeq_CFuPN_CPN_Astroglia_GlialPrec_all_isoforms.R"

echo "end    : $(date)"
