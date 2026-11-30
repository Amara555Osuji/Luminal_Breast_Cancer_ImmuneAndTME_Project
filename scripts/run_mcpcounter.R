# ============================================================
# MCP-counter Immune and Stromal Cell Abundance Estimation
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
        "results/immune_infiltration/gene_log2TPM_symbols.csv"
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
    "immune_infiltration"
)


# 3. Validate inputs and dependencies

check_file(input_file)
check_file(args$metadata)

check_packages(c("MCPcounter"))

suppressPackageStartupMessages({
    library(MCPcounter)
})

create_output_dir(output_dir)

log_message("Starting MCP-counter analysis")


# 4. Load sample metadata

metadata <- load_metadata(args$metadata)


# 5. Load gene expression matrix

expression <- as.matrix(
    read.csv(
        input_file,
        row.names = 1,
        check.names = FALSE
    )
)

storage.mode(expression) <- "numeric"


# 6. Validate expression data

stopifnot(
    nrow(expression) > 0,
    ncol(expression) == nrow(metadata),
    !anyDuplicated(colnames(expression)),
    setequal(colnames(expression), metadata$sample),
    !anyNA(expression),
    all(is.finite(expression)),
    !anyDuplicated(rownames(expression))
)

# Ensure expression columns follow metadata order

expression <- expression[
    ,
    metadata$sample,
    drop = FALSE
]

cat(
    "Expression matrix:",
    nrow(expression),
    "genes x",
    ncol(expression),
    "samples\n"
)


# 7. Run MCP-counter with human gene symbols

immune_scores <- MCPcounter.estimate(
    expression,
    featuresType = "HUGO_symbols",
    probesets = "HUGO_symbols"
)


# 8. Save immune-cell abundance scores

write.csv(
    immune_scores,
    file.path(
        output_dir,
        "MCPcounter_immune_scores.csv"
    )
)


# 9. Report completion

cat("\nMCP-counter scores:\n")
print(immune_scores)

log_message(
    "SUCCESS: MCP-counter analysis completed."
)

cat("Results saved to:", output_dir, "\n")
