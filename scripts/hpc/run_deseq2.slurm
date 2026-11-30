#!/bin/bash

#SBATCH --job-name=luminal_deseq2
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --constraint=lustre
#SBATCH --output=logs/deseq2_%j.out
#SBATCH --error=logs/deseq2_%j.err

set -eo pipefail

export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

source "$PROJECT_DIR/scripts/hpc/common.sh"

initialize_hpc

activate_analysis_environment "${RNASEQ_ENV:-}"

GTF="${GTF:-$PROJECT_DIR/references/gencode.v50.primary_assembly.annotation.gtf.gz}"

TX2GENE="${TX2GENE:-$PROJECT_DIR/data/metadata/tx2gene_gencode_v50.tsv}"

# Generate transcript mapping when missing

if [ ! -s "$TX2GENE" ]; then

    if [ ! -f "$GTF" ]; then
        echo "Reference annotation not found: $GTF" >&2
        exit 1
    fi

    mkdir -p "$(dirname "$TX2GENE")"

    TEMP_MAPPING="$(mktemp "${TX2GENE}.XXXXXX")"

    trap 'rm -f "$TEMP_MAPPING"' EXIT

    echo "Generating transcript-to-gene mapping..."

    printf 'transcript_id\tgene_id\n' > "$TEMP_MAPPING"

    gzip -dc "$GTF" | awk -F '\t' '
    $3 == "transcript" {
        gene = ""
        tx = ""

        if (match($9, /gene_id "[^"]+"/))
            gene = substr($9, RSTART + 9, RLENGTH - 10)

        if (match($9, /transcript_id "[^"]+"/))
            tx = substr($9, RSTART + 15, RLENGTH - 16)

        if (gene != "" && tx != "")
            print tx "\t" gene
    }' >> "$TEMP_MAPPING"

    if [ "$(wc -l < "$TEMP_MAPPING")" -le 1 ]; then
        echo "Transcript mapping is empty." >&2
        exit 1
    fi

    mv "$TEMP_MAPPING" "$TX2GENE"

fi

echo "Transcript-to-gene mapping:"
wc -l "$TX2GENE"

echo "Starting DESeq2 analysis..."

Rscript scripts/run_deseq2.R \
    --tx2gene "$TX2GENE" \
    "$@"

echo "DESeq2 job completed."
