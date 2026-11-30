#!/bin/bash

#SBATCH --job-name=fastqc
#SBATCH --partition=shared
#SBATCH --constraint=lustre
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/fastqc_%j.out
#SBATCH --error=logs/fastqc_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_nextflow_environment

FASTQ_DIR="${FASTQ_DIR:-$PROJECT_DIR/data/raw/fetchngs/fastq}"

OUT_DIR="${QC_OUTDIR:-$PROJECT_DIR/results/qc/fastqc}"

THREADS="${SLURM_CPUS_PER_TASK:-4}"

command -v fastqc >/dev/null 2>&1 || {
    echo "FastQC is not installed." >&2
    exit 1
}

mkdir -p "$OUT_DIR"

shopt -s nullglob

FASTQ_FILES=("$FASTQ_DIR"/*.fastq.gz)

if [ "${#FASTQ_FILES[@]}" -eq 0 ]; then
    echo "No FASTQ files found in $FASTQ_DIR" >&2
    exit 1
fi

echo "FASTQ files: ${#FASTQ_FILES[@]}"

fastqc \
    --threads "$THREADS" \
    --outdir "$OUT_DIR" \
    "${FASTQ_FILES[@]}"

echo "FastQC completed."
