#!/bin/bash -l

# Quality profiles, DADA2 denoising with SILVA taxonomy, and read-retention
# summaries for the 92 in-scope 2016 libraries listed in
# data/derived/hja_2016_sample_manifest.csv. Every setting is in the R scripts;
# output goes to results/dada2_2016_inscope. 02_dada2.R stops if that folder
# already holds a completed sequence table, so a finished run is never
# overwritten. The original 120-library run in results/dada2_2016 is not
# touched.
#
# Submit from the repository root with:
#   sbatch analysis/cluster/run_dada2.sh

#SBATCH --partition=normal
#SBATCH --time=96:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128GB
#SBATCH --job-name=hja2016_dada2_inscope
#SBATCH --chdir=/mnt/home/niw7/scratch/GitHub/hja-synoptic
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

# Taxonomy is the last step, so a missing reference would otherwise fail only
# after denoising has finished.
for reference in \
  reference/silva_nr99_v138.2_toGenus_trainset.fa.gz \
  reference/silva_v138.2_assignSpecies.fa.gz; do
  if [[ ! -f "${reference}" ]]; then
    echo "Missing taxonomy reference: ${reference}"
    exit 3
  fi
done

module load R/4.6.1
mkdir -p results/dada2_2016_inscope
{
  echo "job_id=${SLURM_JOB_ID:-none}"
  echo "host=$(hostname)"
  echo "start_time=$(date --iso-8601=seconds)"
  echo "git_commit=$(git rev-parse HEAD)"
  echo "allocated_cpus=${SLURM_CPUS_PER_TASK:-none}"
  module list
} > results/dada2_2016_inscope/cluster_environment.txt 2>&1

echo "[$(date --iso-8601=seconds)] Quality profiles."
Rscript --vanilla analysis/preparation/plot_quality_profiles.R

echo "[$(date --iso-8601=seconds)] DADA2 and taxonomy."
Rscript --vanilla analysis/preparation/02_dada2.R

echo "[$(date --iso-8601=seconds)] Read-retention summaries."
Rscript --vanilla analysis/preparation/03_dada2_summary.R

echo "end_time=$(date --iso-8601=seconds)" >> results/dada2_2016_inscope/cluster_environment.txt
echo "[$(date --iso-8601=seconds)] Done."
