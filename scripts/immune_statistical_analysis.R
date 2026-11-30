# ============================================================
# MCP-counter Statistical Analysis
# Exact Study-Stratified Permutation Testing
# Luminal Breast Cancer Immune and TME Project
# ============================================================


# Load shared pipeline utilities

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

source(file.path(
    dirname(script_path),
    "utils",
    "statistics.R"
))

project_dir <- get_project_dir()


# Define command-line parameters

args <- parse_args(list(

    input = file.path(
        project_dir,
        "results/immune_infiltration/MCPcounter_immune_scores.csv"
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

output_dir <- file.path(
    args$outdir,
    "immune_infiltration",
    "statistics"
)


# Validate input files

check_file(args$input)
check_file(args$metadata)


# Load MCP-counter scores

scores <- read.csv(
    args$input,
    row.names = 1,
    check.names = FALSE
)


# Load centralized sample metadata

metadata <- load_metadata(args$metadata)

stopifnot(
    setequal(
        unique(metadata$subtype),
        c("Luminal A", "Luminal B")
    )
)

metadata$subtype <- factor(
    metadata$subtype,
    levels = c("Luminal A", "Luminal B")
)

metadata$study <- factor(metadata$study)


# Validate and align samples

stopifnot(
    !anyDuplicated(colnames(scores)),
    setequal(colnames(scores), metadata$sample),
    nrow(scores) == 10,
    !anyNA(scores),
    all(is.finite(as.matrix(scores))),
    nlevels(metadata$study) >= 2
)

scores <- scores[
    ,
    metadata$sample,
    drop = FALSE
]

stopifnot(
    identical(
        colnames(scores),
        metadata$sample
    )
)


# Validate statistical design

design_matrix <- model.matrix(
    ~ study + subtype,
    data = metadata
)

stopifnot(
    qr(design_matrix)$rank == ncol(design_matrix),
    nrow(design_matrix) > ncol(design_matrix)
)

create_output_dir(output_dir)

log_message(
    "Starting study-stratified permutation analysis"
)

print(table(metadata$study, metadata$subtype))


# Generate exact study-stratified permutations

permutations <- generate_stratified_permutations(
    metadata = metadata,
    subtype_levels = c("Luminal A", "Luminal B"),
    max_permutations = 100000
)

cat(
    "Number of study-stratified permutations:",
    length(permutations),
    "\n"
)

# Estimate subtype effect, adjusting for study
adjusted_effect <- function(values, subtype_labels) {
    dat <- data.frame(
        score = values,
        study = metadata$study,
        subtype = subtype_labels
    )

    fit <- lm(score ~ study + subtype, data = dat)

    unname(coef(fit)["subtypeLuminal B"])
}

results <- lapply(rownames(scores), function(population) {

    values <- as.numeric(scores[population, ])

    A <- values[metadata$subtype == "Luminal A"]
    B <- values[metadata$subtype == "Luminal B"]

    observed_effect <- adjusted_effect(
        values,
        metadata$subtype
    )

    null_effects <- vapply(
        permutations,
        function(labels) adjusted_effect(values, labels),
        numeric(1)
    )

    # Exact two-sided permutation p-value
    p_value <- mean(
        abs(null_effects) >= abs(observed_effect) - 1e-10
    )

    data.frame(
        population = population,
        mean_A = mean(A),
        mean_B = mean(B),
        median_A = median(A),
        median_B = median(B),
        sd_A = sd(A),
        sd_B = sd(B),
        mean_difference_B_minus_A = mean(B) - mean(A),
        study_adjusted_difference = observed_effect,
        permutation_p = p_value
    )
})

results <- do.call(rbind, results)

results$FDR_BH <- p.adjust(
    results$permutation_p,
    method = "BH"
)

results <- results[
    order(results$permutation_p),
]

write.csv(
    results,
    file.path(output_dir, "MCPcounter_statistical_comparison.csv"),
    row.names = FALSE
)

write.csv(
    metadata,
    file.path(output_dir, "sample_metadata.csv"),
    row.names = FALSE
)

cat("\n--- Statistical results ---\n")
print(
    results[, c(
        "population",
        "mean_difference_B_minus_A",
        "study_adjusted_difference",
        "permutation_p",
        "FDR_BH"
    )],
    row.names = FALSE,
    digits = 4
)

cat("\nSUCCESS: Statistical analysis completed.\n")
