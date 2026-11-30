#!/bin/bash

#SBATCH --job-name=pathway_figures
#SBATCH --partition=shared
#SBATCH --constraint=lustre
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/pathway_figures_%j.out
#SBATCH --error=logs/pathway_figures_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_analysis_environment "${PATHWAY_ENV:-}"

echo "Starting pathway_figures at $(date)"

Rscript scripts/create_final_pathway_figures.R "$@"

echo "Completed pathway_figures at $(date)"
