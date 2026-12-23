#!/bin/bash
# DTUrtle on the REVISED broad cell-type groups (reviewer response, 2026-12-09): 9 groups, 36 pairwise contrasts.
# Same environment as dturtle.slurm (old 7-group run: 21 contrasts, 9 h 40 min, 204 GB peak on 32 CPUs).
# Memory 320 GB (not 800 GB): largest new contrast (deep- vs upper-layer PNs, 4,019 cells) is ~9% bigger than the largest old one.
# Partition cascade: < 745 GB is otherwise re-routed to sapphire (full; checked 2026-12-09: sapphire est. start 12-15, cascade 12-10); cascade nodes have the same
# CPU features (avx512,physg5) as bigmem node bm030 where the old run worked. Resumable: resubmitting skips finished contrasts.
# Submit from the project root:  sbatch code/dturtle_broad_v2.slurm
#SBATCH --partition=cascade
#SBATCH --nodes=1
#SBATCH --job-name="DTUrtle_broad_v2"
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=320G
#SBATCH --time=3-00:00:00

module purge
module load GCC/11.3.0  OpenMPI/4.1.4
module load R/4.4.0

# export R_LIBS_USER=<R library with DTUrtle and sparseDRIMSeq, if not your default one>

echo "Using R at: $(which R)"
R --version


Rscript --vanilla code/dturtle_job_broad_v2.R
