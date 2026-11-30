# ============================================================
# EPIC Immune and Stromal Cell Deconvolution
# Luminal Breast Cancer Immune and TME Project
# ============================================================


# 1. Load shared pipeline utilities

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

    input = file.path(
        project_dir,
        "results/immune_infiltration/gene_TPM_symbols.csv"
    ),

    metadata = file.path(
        project_dir,
        "data/metadata/analysis_samples.csv"
    ),

    outdir = file.path(
        project_dir,
        "results"
    )
))

input_file <- args$input

output_dir <- file.path(
    args$outdir,
    "immune_infiltration",
    "EPIC"
)


# 3. Validate inputs and dependencies

check_file(input_file)
check_file(args$metadata)

check_packages(c("EPIC"))

suppressPackageStartupMessages({
    library(EPIC)
})

create_output_dir(output_dir)

log_message("Starting EPIC analysis")


# 4. Load centralized sample metadata

metadata <- load_metadata(args$metadata)


# 5. Load gene-level TPM expression

expression <- as.matrix(
    read.csv(
        input_file,
        row.names = 1,
        check.names = FALSE
    )
)

storage.mode(expression) <- "numeric"


# 6. Validate input expression matrix

stopifnot(
    nrow(expression) > 0,
    ncol(expression) == nrow(metadata),
    !anyDuplicated(colnames(expression)),
    setequal(colnames(expression), metadata$sample),
    !anyNA(expression),
    all(is.finite(expression)),
    all(expression >= 0),
    !anyDuplicated(rownames(expression))
)

# Align expression columns with metadata

expression <- expression[
    ,
    metadata$sample,
    drop = FALSE
]

cat(
    "Input matrix:",
    nrow(expression),
    "genes x",
    ncol(expression),
    "samples\n"
)


# 7. Run EPIC with the tumor reference

result <- EPIC::EPIC(
    bulk = expression,
    reference = "TRef"
)


# 8. Save estimated cell fractions

write.csv(
    result$cellFractions,
    file.path(
        output_dir,
        "EPIC_cell_fractions.csv"
    )
)


# 9. Save mRNA fractions if available

if (!is.null(result$mRNAProportions)) {

    write.csv(
        result$mRNAProportions,
        file.path(
            output_dir,
            "EPIC_mRNA_proportions.csv"
        )
    )
}


# 10. Save complete result for reproducibility

saveRDS(
    result,
    file.path(
        output_dir,
        "EPIC_complete_results.rds"
    )
)


# 11. Report completion

cat("\n--- Estimated cell fractions ---\n")

print(result$cellFractions)

log_message(
    "SUCCESS: EPIC analysis completed."
)

cat("Results saved to:", output_dir, "\n")
