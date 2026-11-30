
# ============================================================
# Unit Tests for Shared Statistical Utilities
# ============================================================

source("scripts/utils/common.R")
source("scripts/utils/statistics.R")


# Load project metadata

metadata <- load_metadata(
    "data/metadata/analysis_samples.csv"
)


# Test 1: Generate MCP-counter permutations

mcp_permutations <- generate_stratified_permutations(
    metadata,
    subtype_levels = c("Luminal A", "Luminal B")
)

stopifnot(
    length(mcp_permutations) == 12
)

cat("PASS: MCP-counter permutation count\n")


# Test 2: Verify study-specific subtype counts

observed_counts <- table(
    metadata$study,
    factor(
        metadata$subtype,
        levels = c("Luminal A", "Luminal B")
    )
)

for (labels in mcp_permutations) {

    permuted_counts <- table(
        metadata$study,
        labels
    )

    stopifnot(
        identical(
            as.vector(observed_counts),
            as.vector(permuted_counts)
        )
    )
}

cat("PASS: Study-specific subtype counts preserved\n")


# Test 3: Verify that all assignments are unique

assignment_keys <- vapply(
    mcp_permutations,
    function(x) {
        paste(as.character(x), collapse = "|")
    },
    character(1)
)

stopifnot(
    !anyDuplicated(assignment_keys)
)

cat("PASS: All permutation assignments are unique\n")


# Test 4: Verify observed assignment is included

observed_key <- paste(
    metadata$subtype,
    collapse = "|"
)

stopifnot(
    observed_key %in% assignment_keys
)

cat("PASS: Observed assignment included\n")


# Test 5: Generate EPIC permutations

epic_metadata <- metadata

epic_metadata$subtype <- factor(
    epic_metadata$subtype,
    levels = c("Luminal A", "Luminal B"),
    labels = c("A", "B")
)

epic_permutations <- generate_stratified_permutations(
    epic_metadata,
    subtype_levels = c("A", "B")
)

stopifnot(
    length(epic_permutations) == 12
)

cat("PASS: EPIC permutation count\n")


# Test 6: Verify equivalent MCP-counter and EPIC assignments

mcp_codes <- vapply(
    mcp_permutations,
    function(x) {
        paste(as.integer(x), collapse = "|")
    },
    character(1)
)

epic_codes <- vapply(
    epic_permutations,
    function(x) {
        paste(as.integer(x), collapse = "|")
    },
    character(1)
)

stopifnot(
    setequal(mcp_codes, epic_codes)
)

cat("PASS: MCP-counter and EPIC assignments equivalent\n")


# Test 7: Verify computational safeguard

limit_test <- try(
    generate_stratified_permutations(
        metadata,
        max_permutations = 10
    ),
    silent = TRUE
)

stopifnot(
    inherits(limit_test, "try-error")
)

cat("PASS: Permutation safety limit enforced\n")


# Test 8: Verify support for additional studies

extra_study <- data.frame(
    sample = c("test_sample_A", "test_sample_B"),
    subtype = c("Luminal A", "Luminal B"),
    study = c("test_study", "test_study")
)

extended_metadata <- rbind(
    metadata[, c("sample", "subtype", "study")],
    extra_study
)

extended_permutations <- generate_stratified_permutations(
    extended_metadata
)

stopifnot(
    length(extended_permutations) == 24
)

cat("PASS: Additional study supported\n")


cat("\nSUCCESS: All statistical utility tests passed.\n")

