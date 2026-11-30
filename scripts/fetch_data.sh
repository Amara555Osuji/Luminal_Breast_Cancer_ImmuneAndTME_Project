
#!/usr/bin/env bash

# Download public RNA-seq sequencing data

set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

cd "$PROJECT_DIR"

if [ "${1:-}" = "--help" ]; then
    echo "Usage: bash scripts/fetch_data.sh"
    echo "Downloads public SRA sequencing data using nf-core/fetchngs."
    echo "Set NXF_PROFILE to override the execution profile."
    exit 0
fi

PROFILE="${NXF_PROFILE:-hpc,singularity}"

export NXF_SINGULARITY_CACHEDIR="${NXF_SINGULARITY_CACHEDIR:-$PROJECT_DIR/containers/singularity}"

mkdir -p data/raw/fetchngs
mkdir -p work/fetchngs
mkdir -p logs
mkdir -p "$NXF_SINGULARITY_CACHEDIR"

nextflow run nf-core/fetchngs \
    -r 1.13.0 \
    -profile "$PROFILE" \
    -c config/nextflow.config \
    -work-dir work/fetchngs \
    --input data/metadata/sra_run_ids.csv \
    --outdir data/raw/fetchngs \
    --nf_core_pipeline rnaseq \
    --download_method ftp \
    -with-report logs/fetchngs_report.html \
    -with-trace logs/fetchngs_trace.txt \
    -with-timeline logs/fetchngs_timeline.html \
    -ansi-log false

echo "Data acquisition completed."
