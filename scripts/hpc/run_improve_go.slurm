#!/bin/bash

#SBATCH --job-name=improve_go
#SBATCH --partition=shared
#SBATCH --constraint=lustre
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=logs/improve_go_%j.out
#SBATCH --error=logs/improve_go_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_analysis_environment "${PATHWAY_ENV:-}"

echo "Starting improve_go at $(date)"

Rscript scripts/improve_go_dotplot.R "$@"

echo "Completed improve_go at $(date)"
