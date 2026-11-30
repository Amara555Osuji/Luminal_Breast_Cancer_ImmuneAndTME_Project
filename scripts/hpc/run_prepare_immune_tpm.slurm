#!/bin/bash

#SBATCH --job-name=immune_tpm
#SBATCH --partition=shared
#SBATCH --constraint=lustre
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=logs/immune_tpm_%j.out
#SBATCH --error=logs/immune_tpm_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_analysis_environment "${RNASEQ_ENV:-}"

echo "Starting immune_tpm at $(date)"

Rscript scripts/prepare_immune_tpm.R "$@"

echo "Completed immune_tpm at $(date)"
