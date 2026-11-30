
# ============================================================
# Shared Statistical Utilities
# Luminal Breast Cancer Immune and TME Project
# ============================================================


# Generate exact study-stratified subtype permutations.
#
# Arguments:
#   metadata: sample metadata containing study and subtype
#   subtype_levels: ordered reference and comparison labels
#   max_permutations: computational safety limit
#
# Returns:
#   A list of subtype assignment factors.
#
# The number of samples assigned to each subtype
# within every study remains unchanged.


generate_stratified_permutations <- function(
    metadata,
    subtype_levels = c("Luminal A", "Luminal B"),
    max_permutations = 100000
) {

    # 1. Validate inputs

    stopifnot(
        is.data.frame(metadata),
        nrow(metadata) > 0,
        all(
            c("study", "subtype") %in% names(metadata)
        ),
        length(subtype_levels) == 2,
        !anyNA(subtype_levels),
        !anyDuplicated(subtype_levels),
        !anyNA(metadata$study),
        !anyNA(metadata$subtype),
        setequal(
            unique(as.character(metadata$subtype)),
            subtype_levels
        ),
        length(max_permutations) == 1,
        is.finite(max_permutations),
        max_permutations >= 1
    )

    reference_label <- subtype_levels[1]

    comparison_label <- subtype_levels[2]


    # 2. Identify samples belonging to each study

    study_groups <- split(
        seq_len(nrow(metadata)),
        metadata$study,
        drop = TRUE
    )


    # 3. Calculate the number of possible assignments

    assignment_counts <- vapply(
        study_groups,
        function(idx) {

            n_comparison <- sum(
                metadata$subtype[idx] ==
                    comparison_label
            )

            choose(
                length(idx),
                n_comparison
            )
        },
        numeric(1)
    )

    total_permutations <- prod(
        assignment_counts
    )


    # 4. Prevent excessive computational requirements

    if (
        !is.finite(total_permutations) ||
        total_permutations > max_permutations
    ) {

        stop(
            "Too many assignments for exact enumeration. ",
            "This module is intended for small datasets."
        )
    }


    # 5. Generate possible assignments within each study

    study_assignments <- lapply(
        study_groups,
        function(idx) {

            n_comparison <- sum(
                metadata$subtype[idx] ==
                    comparison_label
            )

            if (n_comparison == 0) {
                return(list(integer(0)))
            }

            if (n_comparison == length(idx)) {
                return(list(idx))
            }

            combn(
                idx,
                n_comparison,
                simplify = FALSE
            )
        }
    )


    # 6. Combine assignments across studies

    assignment_grid <- expand.grid(
        lapply(study_assignments, seq_along),
        KEEP.OUT.ATTRS = FALSE
    )


    # 7. Construct complete subtype assignments

    permutations <- lapply(
        seq_len(nrow(assignment_grid)),
        function(i) {

            labels <- rep(
                reference_label,
                nrow(metadata)
            )

            for (j in seq_along(study_assignments)) {

                selected <- study_assignments[[j]][[
                    assignment_grid[i, j]
                ]]

                labels[selected] <- comparison_label
            }

            factor(
                labels,
                levels = subtype_levels
            )
        }
    )


    # 8. Validate the total number of assignments

    stopifnot(
        length(permutations) == total_permutations
    )


    # 9. Return the permutation assignments

    return(permutations)
}
