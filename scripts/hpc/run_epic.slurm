#!/bin/bash

#SBATCH --job-name=epic
#SBATCH --partition=shared
#SBATCH --constraint=lustre
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/epic_%j.out
#SBATCH --error=logs/epic_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_analysis_environment "${RNASEQ_ENV:-}"

echo "Starting epic at $(date)"

Rscript scripts/run_epic.R "$@"

echo "Completed epic at $(date)"
