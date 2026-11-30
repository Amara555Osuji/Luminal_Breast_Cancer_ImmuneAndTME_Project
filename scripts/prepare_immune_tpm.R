
# ============================================================
# Immune Expression Matrix Preparation
# Luminal Breast Cancer Immune and TME Project
# Usage: Rscript scripts/prepare_immune_tpm.R --help
# ============================================================


# 1. Load pipeline utilities

script_arg <- grep(
    "^--file=",
    commandArgs(trailingOnly = FALSE),
    value = TRUE
)

script_path <- normalizePath(
    sub("^--file=", "", script_arg[1]),
    mustWork = TRUE
)

source(file.path(
    dirname(script_path),
    "utils",
    "common.R"
))

project_dir <- get_project_dir()


# 2. Define command-line parameters

args <- parse_args(list(

    metadata = file.path(
        project_dir,
        "data/metadata/analysis_samples.csv"
    ),

    "quant-dir" = file.path(
        project_dir,
        "results/rnaseq/star_salmon"
    ),

    tx2gene = file.path(
        project_dir,
        "data/metadata/tx2gene_gencode_v50.tsv"
    ),

    gtf = file.path(
        project_dir,
        "references/gencode.v50.primary_assembly.annotation.gtf.gz"
    ),

    outdir = file.path(
        project_dir,
        "results"
    )
))


# 3. Resolve input and output paths

metadata_file <- args$metadata
quant_dir <- args[["quant-dir"]]
tx2gene_file <- args$tx2gene
gtf_file <- args$gtf

output_dir <- file.path(
    args$outdir,
    "immune_infiltration"
)


# 4. Validate inputs and dependencies

check_file(metadata_file)
check_directory(quant_dir)
check_file(tx2gene_file)
check_file(gtf_file)

check_packages(c("tximport"))

suppressPackageStartupMessages({
    library(tximport)
})

create_output_dir(output_dir)

log_message("Starting immune expression matrix preparation")


# 5. Load sample identifiers from centralized metadata

metadata <- load_metadata(metadata_file)

samples <- metadata$sample

cat("Number of samples:", length(samples), "\n")
cat("Quantification directory:", quant_dir, "\n")
cat("Transcript mapping:", tx2gene_file, "\n")
cat("Gene annotation:", gtf_file, "\n")
cat("Output directory:", output_dir, "\n")


# 6. Locate Salmon quantification files

files <- file.path(
    quant_dir,
    samples,
    "quant.sf"
)

names(files) <- samples

for (file in files) {
    check_file(file)
}


# 7. Load transcript-to-gene mapping

tx2gene <- read.delim(
    tx2gene_file
)


# 8. Aggregate Salmon transcript TPMs to gene level

log_message("Importing Salmon quantifications")

txi <- tximport(
    files,
    type = "salmon",
    tx2gene = tx2gene,
    ignoreTxVersion = FALSE
)

gene_tpm <- txi$abundance


# 9. Read GENCODE gene annotation

log_message("Reading gene annotation")

gtf <- gzfile(gtf_file)

annotation <- read.delim(
    gtf,
    comment.char = "#",
    header = FALSE,
    sep = "\t",
    quote = "",
    stringsAsFactors = FALSE
)

close(gtf)

genes <- annotation[annotation$V3 == "gene", ]


# 10. Extract gene identifiers and symbols

extract_attribute <- function(x, key) {

    pattern <- paste0(key, ' "([^"]+)"')

    matches <- regmatches(
        x,
        regexec(pattern, x)
    )

    vapply(
        matches,
        function(m) if (length(m) > 1) m[2] else NA_character_,
        character(1)
    )
}

gene_ids <- extract_attribute(
    genes$V9,
    "gene_id"
)

gene_symbols <- extract_attribute(
    genes$V9,
    "gene_name"
)

mapping <- data.frame(
    gene_id = gene_ids,
    symbol = gene_symbols
)

mapping <- mapping[
    !is.na(mapping$symbol) &
    mapping$symbol != "",
]


# 11. Match Ensembl genes to gene symbols

matched <- match(
    rownames(gene_tpm),
    mapping$gene_id
)

valid <- !is.na(matched)

gene_tpm <- gene_tpm[valid, , drop = FALSE]

symbols <- mapping$symbol[matched[valid]]


# 12. Combine genes sharing the same symbol

symbol_tpm <- rowsum(
    gene_tpm,
    group = symbols,
    reorder = TRUE
)


# 13. Validate generated expression matrix

stopifnot(
    nrow(symbol_tpm) > 0,
    identical(colnames(symbol_tpm), samples),
    !anyDuplicated(rownames(symbol_tpm)),
    all(is.finite(symbol_tpm)),
    all(symbol_tpm >= 0)
)


# 14. Save linear TPM expression matrix

write.csv(
    symbol_tpm,
    file.path(
        output_dir,
        "gene_TPM_symbols.csv"
    )
)


# 15. Save log-transformed TPM expression matrix

write.csv(
    log2(symbol_tpm + 1),
    file.path(
        output_dir,
        "gene_log2TPM_symbols.csv"
    )
)


# 16. Report completion

log_message(
    "SUCCESS: Immune expression matrices generated."
)

cat("Genes:", nrow(symbol_tpm), "\n")
cat("Samples:", ncol(symbol_tpm), "\n")
cat("Results saved to:", output_dir, "\n")
