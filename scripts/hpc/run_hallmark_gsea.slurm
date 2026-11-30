#!/bin/bash

#SBATCH --job-name=hallmark_gsea
#SBATCH --partition=shared
#SBATCH --constraint=lustre
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/hallmark_gsea_%j.out
#SBATCH --error=logs/hallmark_gsea_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_analysis_environment "${PATHWAY_ENV:-}"

echo "Starting hallmark_gsea at $(date)"

Rscript scripts/run_hallmark_gsea.R "$@"

echo "Completed hallmark_gsea at $(date)"
