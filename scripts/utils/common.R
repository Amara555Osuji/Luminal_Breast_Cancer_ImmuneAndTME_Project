
# ============================================================
# Shared Pipeline Utilities
# Luminal Breast Cancer Immune and TME Project
#
# Purpose:
# Provide reusable functions for command-line parameters,
# metadata validation, file management and pipeline logging.
# ============================================================


# ------------------------------------------------------------
# 1. Parse command-line arguments
# ------------------------------------------------------------

parse_args <- function(defaults = list()) {

    args <- commandArgs(trailingOnly = TRUE)
    options <- defaults

    # Display available parameters
    if ("--help" %in% args) {

        cat("Available parameters:\n\n")

        for (key in names(defaults)) {
            cat(
                "  --", key,
                "  (default: ", defaults[[key]], ")\n",
                sep = ""
            )
        }

        quit(save = "no", status = 0)
    }

    if (length(args) == 0) {
        return(options)
    }

    if (length(args) %% 2 != 0) {
        stop("Arguments must follow the format --name value")
    }

    for (i in seq(1, length(args), by = 2)) {

        if (!startsWith(args[i], "--")) {
            stop("Invalid argument: ", args[i])
        }

        key <- sub("^--", "", args[i])
        value <- args[i + 1]

        if (!key %in% names(defaults)) {
            stop("Unknown argument: --", key)
        }

        if (startsWith(value, "--") || !nzchar(value)) {
            stop("Missing value for argument: --", key)
        }

        options[[key]] <- value
    }

    return(options)
}


# ------------------------------------------------------------
# 2. Resolve the project directory
# ------------------------------------------------------------

get_project_dir <- function() {

    project_dir <- Sys.getenv(
        "PROJECT_DIR",
        unset = getwd()
    )

    return(normalizePath(
        project_dir,
        mustWork = TRUE
    ))
}


# ------------------------------------------------------------
# 3. Validate input files
# ------------------------------------------------------------

check_file <- function(path) {

    if (!file.exists(path) || dir.exists(path)) {
        stop("Required input file not found: ", path)
    }

    return(invisible(path))
}


# ------------------------------------------------------------
# 4. Validate input directories
# ------------------------------------------------------------

check_directory <- function(path) {

    if (!dir.exists(path)) {
        stop("Required directory not found: ", path)
    }

    return(invisible(path))
}


# ------------------------------------------------------------
# 5. Create output directories
# ------------------------------------------------------------

create_output_dir <- function(path) {

    if (!dir.exists(path)) {

        dir.create(
            path,
            recursive = TRUE,
            showWarnings = FALSE
        )
    }

    if (!dir.exists(path)) {
        stop("Could not create output directory: ", path)
    }

    return(invisible(path))
}


# ------------------------------------------------------------
# 6. Load and validate sample metadata
# ------------------------------------------------------------

load_metadata <- function(metadata_file) {

    check_file(metadata_file)

    samples <- read.csv(
        metadata_file,
        stringsAsFactors = FALSE
    )

    required_columns <- c(
        "sample",
        "subtype",
        "study"
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(samples)
    )

    if (length(missing_columns) > 0) {
        stop(
            "Missing metadata columns: ",
            paste(missing_columns, collapse = ", ")
        )
    }

    if (nrow(samples) == 0) {
        stop("Metadata contains no samples.")
    }

    for (column in required_columns) {

        samples[[column]] <- trimws(
            as.character(samples[[column]])
        )

        if (anyNA(samples[[column]]) ||
            any(samples[[column]] == "")) {
            stop(
                "Missing values in metadata column: ",
                column
            )
        }
    }

    if (anyDuplicated(samples$sample)) {
        stop("Duplicate sample identifiers detected.")
    }

    rownames(samples) <- samples$sample

    return(samples)
}


# ------------------------------------------------------------
# 7. Check required R packages
# ------------------------------------------------------------

check_packages <- function(packages) {

    available <- vapply(
        packages,
        requireNamespace,
        quietly = TRUE,
        FUN.VALUE = logical(1)
    )

    missing <- packages[!available]

    if (length(missing) > 0) {
        stop(
            "Missing R packages: ",
            paste(missing, collapse = ", ")
        )
    }

    return(invisible(TRUE))
}


# ------------------------------------------------------------
# 8. Pipeline logging
# ------------------------------------------------------------

log_message <- function(message) {

    cat(
        sprintf(
            "[%s] %s\n",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
            message
        )
    )
}
