#!/usr/bin/env bash

# ============================================================
# Luminal Breast Cancer Immune and TME Project
# Centralized Pipeline Controller
# ============================================================

set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

export PROJECT_DIR

cd "$PROJECT_DIR"

source "$PROJECT_DIR/scripts/hpc/common.sh"

# ------------------------------------------------------------
# Default parameters
# ------------------------------------------------------------

STAGE=""
METADATA="$PROJECT_DIR/data/metadata/analysis_samples.csv"
QUANT_DIR=""
TX2GENE="$PROJECT_DIR/data/metadata/tx2gene_gencode_v50.tsv"
GTF="$PROJECT_DIR/references/gencode.v50.primary_assembly.annotation.gtf.gz"
FASTA="$PROJECT_DIR/references/GRCh38.primary_assembly.genome.fa.gz"
SAMPLESHEET="$PROJECT_DIR/data/metadata/nfcore_samplesheet.csv"
OUTDIR="$PROJECT_DIR/results"
PROFILE="hpc,singularity"
DRY_RUN=false

# ------------------------------------------------------------
# Help interface
# ------------------------------------------------------------

usage() {
    cat <<HELP

Luminal Breast Cancer Immune and TME Pipeline

Usage:
  bash run_pipeline.sh --stage STAGE [options]

Available stages:

  fetch               Download public sequencing data
  qc                  Raw sequencing quality control
  rnaseq              RNA-seq alignment and quantification
  de                  Differential expression and PCA
  immune              Immune infiltration analysis
  immune-statistics   MCP-counter statistical analysis
  pathway             Hallmark GSEA and GO enrichment
  figures             Final pathway visualizations
  all                 All downstream analyses from Salmon
  full                RNA-seq processing and downstream analyses
  test                Run statistical utility tests

Options:

  --metadata FILE
  --quant-dir DIRECTORY
  --tx2gene FILE
  --gtf FILE
  --fasta FILE
  --samplesheet FILE
  --outdir DIRECTORY
  --profile PROFILE
  --dry-run
  --help

Examples:

  bash run_pipeline.sh --stage test

  bash run_pipeline.sh --stage immune-statistics

  bash run_pipeline.sh --stage pathway --dry-run

  bash run_pipeline.sh --stage all --outdir reproduced_results

Notes:

  Activate the appropriate software environment before execution.

  RNASEQ_ENV and PATHWAY_ENV can specify separate micromamba
  environments for downstream analysis.

  The full stage requires existing FASTQ and reference files.

  The all stage requires existing Salmon quantifications,
  reference annotation and transcript-to-gene mapping.

  Existing output files may be overwritten.

  Use a separate output directory to preserve original results.

HELP
}

# ------------------------------------------------------------
# Parse command-line arguments
# ------------------------------------------------------------

while [ "$#" -gt 0 ]; do

    case "$1" in

        --help|-h)
            usage
            exit 0
            ;;

        --dry-run)
            DRY_RUN=true
            shift
            ;;

        --stage|--metadata|--quant-dir|--tx2gene|--gtf|--fasta|--samplesheet|--outdir|--profile)

            if [ "$#" -lt 2 ]; then
                echo "Missing value for $1" >&2
                exit 1
            fi

            case "$2" in
                --*|"")
                    echo "Missing value for $1" >&2
                    exit 1
                    ;;
            esac

            case "$1" in
                --stage) STAGE="$2" ;;
                --metadata) METADATA="$2" ;;
                --quant-dir) QUANT_DIR="$2" ;;
                --tx2gene) TX2GENE="$2" ;;
                --gtf) GTF="$2" ;;
                --fasta) FASTA="$2" ;;
                --samplesheet) SAMPLESHEET="$2" ;;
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

if [ -z "$STAGE" ]; then
    usage
    exit 1
fi

QUANT_DIR="${QUANT_DIR:-$PROJECT_DIR/results/rnaseq/star_salmon}"

DE_RESULTS="$OUTDIR/differential_expression/LuminalB_vs_LuminalA_DESeq2.csv"

IMMUNE_DIR="$OUTDIR/immune_infiltration"

PATHWAY_DIR="$OUTDIR/pathway_enrichment"

# ------------------------------------------------------------
# Execute or preview commands
# ------------------------------------------------------------

run_command() {

    printf '\n>>> '
    printf '%q ' "$@"
    printf '\n'

    if [ "$DRY_RUN" = false ]; then
        "$@"
    fi
}

# ------------------------------------------------------------
# Environment management
# ------------------------------------------------------------

activate_environment() {

    if [ "$DRY_RUN" = false ]; then

        # Environment activation scripts may reference
        # unset variables.
        set +u

        activate_analysis_environment "$1"

        set -u

    fi
}

# ------------------------------------------------------------
# Stage 1: Data acquisition
# ------------------------------------------------------------

run_fetch() {

    export NXF_PROFILE="$PROFILE"

    run_command bash scripts/fetch_data.sh
}

# ------------------------------------------------------------
# Stage 2: Raw sequencing quality control
# ------------------------------------------------------------

run_qc() {

    export QC_OUTDIR="$OUTDIR/qc/fastqc"

    run_command bash scripts/hpc/run_fastqc.slurm
}

# ------------------------------------------------------------
# Stage 3: RNA-seq processing
# ------------------------------------------------------------

run_rnaseq() {

    run_command bash scripts/run_rnaseq.sh \
        --samplesheet "$SAMPLESHEET" \
        --fasta "$FASTA" \
        --gtf "$GTF" \
        --outdir "$OUTDIR/rnaseq" \
        --profile "$PROFILE"
}

# ------------------------------------------------------------
# Stage 4: Differential expression and PCA
# ------------------------------------------------------------

run_de() {

    activate_environment "${RNASEQ_ENV:-}"

    run_command Rscript scripts/run_deseq2.R \
        --metadata "$METADATA" \
        --quant-dir "$QUANT_DIR" \
        --tx2gene "$TX2GENE" \
        --outdir "$OUTDIR"

    run_command Rscript scripts/batch_corrected_pca.R \
        --input "$OUTDIR/differential_expression/vst_data.rds" \
        --outdir "$OUTDIR"
}

# ------------------------------------------------------------
# Stage 5: MCP-counter statistical analysis
# ------------------------------------------------------------

run_immune_statistics() {

    activate_environment "${RNASEQ_ENV:-}"

    run_command Rscript scripts/immune_statistical_analysis.R \
        --input "$IMMUNE_DIR/MCPcounter_immune_scores.csv" \
        --metadata "$METADATA" \
        --outdir "$OUTDIR"
}

# ------------------------------------------------------------
# Stage 6: Immune infiltration
# ------------------------------------------------------------

run_immune() {

    activate_environment "${RNASEQ_ENV:-}"

    run_command Rscript scripts/prepare_immune_tpm.R \
        --metadata "$METADATA" \
        --quant-dir "$QUANT_DIR" \
        --tx2gene "$TX2GENE" \
        --gtf "$GTF" \
        --outdir "$OUTDIR"

    run_command Rscript scripts/run_mcpcounter.R \
        --input "$IMMUNE_DIR/gene_log2TPM_symbols.csv" \
        --metadata "$METADATA" \
        --outdir "$OUTDIR"

    run_command Rscript scripts/plot_immune_infiltration.R \
        --input "$IMMUNE_DIR/MCPcounter_immune_scores.csv" \
        --metadata "$METADATA" \
        --outdir "$OUTDIR"

    run_immune_statistics

    run_command Rscript scripts/run_epic.R \
        --input "$IMMUNE_DIR/gene_TPM_symbols.csv" \
        --metadata "$METADATA" \
        --outdir "$OUTDIR"

    run_command Rscript scripts/plot_and_analyze_epic.R \
        --input "$IMMUNE_DIR/EPIC/EPIC_cell_fractions.csv" \
        --metadata "$METADATA" \
        --outdir "$OUTDIR"
}

# ------------------------------------------------------------
# Stage 7: Pathway enrichment
# ------------------------------------------------------------

run_pathway() {

    activate_environment "${PATHWAY_ENV:-}"

    run_command Rscript scripts/prepare_pathway_genes.R \
        --input "$DE_RESULTS" \
        --outdir "$OUTDIR"

    run_command Rscript scripts/run_hallmark_gsea.R \
        --input "$PATHWAY_DIR/ranked_genes_with_symbols.csv" \
        --outdir "$OUTDIR"

    run_command Rscript scripts/run_go_enrichment.R \
        --input "$DE_RESULTS" \
        --outdir "$OUTDIR"
}

# ------------------------------------------------------------
# Stage 8: Final pathway figures
# ------------------------------------------------------------

run_figures() {

    activate_environment "${PATHWAY_ENV:-}"

    run_command Rscript scripts/improve_go_dotplot.R \
        --input "$PATHWAY_DIR/go/GO_BP_enrichment_results.csv" \
        --outdir "$OUTDIR"

    run_command Rscript scripts/create_final_pathway_figures.R \
        --gsea "$PATHWAY_DIR/hallmark/Hallmark_GSEA_results.csv" \
        --ranked "$PATHWAY_DIR/ranked_genes_with_symbols.csv" \
        --outdir "$OUTDIR" \
        --mode all
}

# ------------------------------------------------------------
# Dispatch requested stage
# ------------------------------------------------------------

case "$STAGE" in

    fetch)
        run_fetch
        ;;

    qc)
        run_qc
        ;;

    rnaseq)
        run_rnaseq
        ;;

    de)
        run_de
        ;;

    immune)
        run_immune
        ;;

    immune-statistics)
        run_immune_statistics
        ;;

    pathway)
        run_pathway
        ;;

    figures)
        run_figures
        ;;

    all)
        run_de
        run_immune
        run_pathway
        run_figures
        ;;

    full)
        QUANT_DIR="$OUTDIR/rnaseq/star_salmon"
        run_rnaseq
        run_de
        run_immune
        run_pathway
        run_figures
        ;;

    test)
        run_command Rscript tests/test_statistics.R
        ;;

    *)
        echo "Unknown stage: $STAGE" >&2
        usage
        exit 1
        ;;
esac

if [ "$DRY_RUN" = true ]; then
    echo "Dry run completed. No analysis commands executed."
else
    echo "SUCCESS: Stage '$STAGE' completed."
fi
