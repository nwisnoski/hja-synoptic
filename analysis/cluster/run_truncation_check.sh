#!/bin/bash -l

# Read retention at candidate DADA2 truncation lengths for the soil, sediment,
# and porewater libraries (analysis/preparation/check_truncation.R).
#
# Submit from the repository root with:
#   sbatch analysis/cluster/run_truncation_check.sh

#SBATCH --partition=normal
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=48GB
#SBATCH --job-name=hja2016_truncation
#SBATCH --chdir=/mnt/home/niw7/scratch/GitHub/hja-synoptic
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

module load R/4.4.0

echo "[$(date --iso-8601=seconds)] job ${SLURM_JOB_ID:-none} on $(hostname), ${SLURM_CPUS_PER_TASK:-?} CPUs"
Rscript --vanilla analysis/preparation/check_truncation.R
echo "[$(date --iso-8601=seconds)] Truncation check complete."
