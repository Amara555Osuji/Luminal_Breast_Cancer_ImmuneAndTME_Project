#!/bin/bash

#SBATCH --job-name=go_enrichment
#SBATCH --partition=shared
#SBATCH --constraint=lustre
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/go_enrichment_%j.out
#SBATCH --error=logs/go_enrichment_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_analysis_environment "${PATHWAY_ENV:-}"

echo "Starting go_enrichment at $(date)"

Rscript scripts/run_go_enrichment.R "$@"

echo "Completed go_enrichment at $(date)"
