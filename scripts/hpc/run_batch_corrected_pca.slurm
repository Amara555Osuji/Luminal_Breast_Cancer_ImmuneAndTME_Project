#!/bin/bash

#SBATCH --job-name=batch_pca
#SBATCH --partition=shared
#SBATCH --constraint=lustre
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/batch_pca_%j.out
#SBATCH --error=logs/batch_pca_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_analysis_environment "${RNASEQ_ENV:-}"

echo "Starting batch_pca at $(date)"

Rscript scripts/batch_corrected_pca.R "$@"

echo "Completed batch_pca at $(date)"
