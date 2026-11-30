#!/bin/bash

#SBATCH --job-name=immune_stats
#SBATCH --partition=shared
#SBATCH --constraint=lustre
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/immune_stats_%j.out
#SBATCH --error=logs/immune_stats_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_analysis_environment "${RNASEQ_ENV:-}"

echo "Starting immune_stats at $(date)"

Rscript scripts/immune_statistical_analysis.R "$@"

echo "Completed immune_stats at $(date)"
