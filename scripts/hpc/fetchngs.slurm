#!/bin/bash

#SBATCH --job-name=fetchngs
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --constraint=lustre
#SBATCH --export=ALL
#SBATCH --output=logs/fetchngs_%j.out
#SBATCH --error=logs/fetchngs_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_nextflow_environment

export NXF_HOME="${NXF_HOME:-$PROJECT_DIR/.nextflow}"

export NXF_VER="${NXF_VER:-26.10.5}"

export NXF_PROFILE="${NXF_PROFILE:-hpc,singularity}"

export NXF_SINGULARITY_CACHEDIR="${NXF_SINGULARITY_CACHEDIR:-$PROJECT_DIR/containers/singularity}"

INPUT="${SRA_INPUT:-$PROJECT_DIR/data/metadata/sra_run_ids.csv}"

OUTDIR="${FETCH_OUTDIR:-$PROJECT_DIR/data/raw/fetchngs}"

WORKDIR="$PROJECT_DIR/work/fetchngs"

JOB_ID="${SLURM_JOB_ID:-manual}"

if [ ! -f "$INPUT" ]; then
    echo "Accession file not found: $INPUT" >&2
    exit 1
fi

mkdir -p "$OUTDIR"
mkdir -p "$WORKDIR"
mkdir -p "$NXF_SINGULARITY_CACHEDIR"

echo "Starting nf-core/fetchngs at $(date)"

nextflow -version
java -version

nextflow run nf-core/fetchngs \
    -r 1.13.0 \
    -profile "$NXF_PROFILE" \
    -c "$PROJECT_DIR/config/nextflow.config" \
    -work-dir "$WORKDIR" \
    --input "$INPUT" \
    --outdir "$OUTDIR" \
    --nf_core_pipeline rnaseq \
    --download_method ftp \
    -with-report "$PROJECT_DIR/logs/fetchngs_report_${JOB_ID}.html" \
    -with-trace "$PROJECT_DIR/logs/fetchngs_trace_${JOB_ID}.txt" \
    -with-timeline "$PROJECT_DIR/logs/fetchngs_timeline_${JOB_ID}.html" \
    -ansi-log false \
    "$@"

echo "fetchngs workflow completed at $(date)"
