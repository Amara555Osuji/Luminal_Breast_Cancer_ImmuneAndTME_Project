
#!/usr/bin/env bash

# ============================================================
# RNA-seq processing using nf-core/rnaseq
# ============================================================

set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

export PROJECT_DIR

SAMPLESHEET="$PROJECT_DIR/data/metadata/nfcore_samplesheet.csv"
FASTA="$PROJECT_DIR/references/GRCh38.primary_assembly.genome.fa.gz"
GTF="$PROJECT_DIR/references/gencode.v50.primary_assembly.annotation.gtf.gz"
OUTDIR="$PROJECT_DIR/results/rnaseq"
PROFILE="hpc,singularity"

usage() {
    cat <<EOF
Usage: bash scripts/run_rnaseq.sh [options]

Options:
  --samplesheet FILE
  --fasta FILE
  --gtf FILE
  --outdir DIRECTORY
  --profile PROFILE
  --help

Default execution profile: hpc,singularity
Pipeline version: nf-core/rnaseq 3.26.0
EOF
}

while [ "$#" -gt 0 ]; do

    case "$1" in

        --help|-h)
            usage
            exit 0
            ;;

        --samplesheet|--fasta|--gtf|--outdir|--profile)
            if [ "$#" -lt 2 ]; then
                echo "Missing value for $1" >&2
                exit 1
            fi

            case "$1" in
                --samplesheet) SAMPLESHEET="$2" ;;
                --fasta) FASTA="$2" ;;
                --gtf) GTF="$2" ;;
                --outdir) OUTDIR="$2" ;;
                --profile) PROFILE="$2" ;;
            esac

            shift 2
            ;;

        *)
            echo "Unknown argument: $1" >&2
            exit 1
            ;;
    esac
done

cd "$PROJECT_DIR"

for input in "$SAMPLESHEET" "$FASTA" "$GTF"; do
    if [ ! -f "$input" ]; then
        echo "Required file not found: $input" >&2
        exit 1
    fi
done

command -v nextflow >/dev/null 2>&1 || {
    echo "Nextflow is not installed or activated." >&2
    exit 1
}

export NXF_OPTS="${NXF_OPTS:--Xms512m -Xmx2g -XX:MaxMetaspaceSize=512m}"

export NXF_SINGULARITY_CACHEDIR="${NXF_SINGULARITY_CACHEDIR:-$PROJECT_DIR/containers/singularity}"

mkdir -p "$OUTDIR"
mkdir -p "$PROJECT_DIR/work"
mkdir -p "$NXF_SINGULARITY_CACHEDIR"

echo "Starting nf-core/rnaseq at $(date)"

nextflow -version

nextflow run nf-core/rnaseq \
    -r 3.26.0 \
    -resume \
    -profile "$PROFILE" \
    -c "$PROJECT_DIR/config/nextflow.config" \
    -work-dir "$PROJECT_DIR/work/rnaseq" \
    --input "$SAMPLESHEET" \
    --outdir "$OUTDIR" \
    --fasta "$FASTA" \
    --gtf "$GTF" \
    --gencode \
    --aligner star_salmon \
    -with-report "$OUTDIR/execution_report.html" \
    -with-timeline "$OUTDIR/execution_timeline.html" \
    -with-trace "$OUTDIR/execution_trace.txt" \
    -ansi-log false

echo "RNA-seq processing completed at $(date)"
