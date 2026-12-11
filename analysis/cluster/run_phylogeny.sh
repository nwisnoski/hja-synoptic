#!/bin/bash -l

# Master phylogeny of the screened ASV catalog: align the sequences with
# DECIPHER (analysis/preparation/05_align_asvs.R), then build an approximate
# maximum-likelihood tree with FastTree.
#
# Submit from the repository root with:
#   sbatch analysis/cluster/run_phylogeny.sh

#SBATCH --partition=normal
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128GB
#SBATCH --job-name=hja2016_tree
#SBATCH --chdir=/mnt/home/niw7/scratch/GitHub/hja-synoptic
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

module load openmpi4
module load R/4.6.1

fasttree="${HOME}/scratch/shared/bioinformatics/FastTree/FastTree"
output_dir=results/phylogeny_2016
mkdir -p "${output_dir}"

# Record what ran.
{
  echo "job_id=${SLURM_JOB_ID:-none}"
  echo "host=$(hostname)"
  echo "start_time=$(date --iso-8601=seconds)"
  echo "git_commit=$(git rev-parse HEAD)"
  echo "allocated_cpus=${SLURM_CPUS_PER_TASK:-none}"
  module list
} > "${output_dir}/cluster_environment.txt" 2>&1

echo "[$(date --iso-8601=seconds)] Aligning."
Rscript --vanilla analysis/preparation/05_align_asvs.R

# Nucleotide GTR model with gamma-rescaled branch lengths. -fastest uses the
# quicker neighbor-joining search suited to more than 50,000 tips, and -pseudo
# adds pseudocounts for sequences whose alignments are mostly gaps.
echo "[$(date --iso-8601=seconds)] Building the tree."
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
"${fasttree}" -nt -gtr -gamma -fastest -pseudo -seed 2016 \
  -out "${output_dir}/asv_tree_screened_fasttree.nwk" \
  "${output_dir}/asv_alignment_screened.fasta"

echo "end_time=$(date --iso-8601=seconds)" >> "${output_dir}/cluster_environment.txt"
echo "[$(date --iso-8601=seconds)] Done."
