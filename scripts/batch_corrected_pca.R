
# ============================================================
# Batch-Corrected Principal Component Analysis
# Luminal Breast Cancer Immune and TME Project
# Usage: Rscript scripts/batch_corrected_pca.R --help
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
        "results/differential_expression/vst_data.rds"
    ),

    outdir = file.path(
        project_dir,
        "results"
    )
))

input_file <- args$input

output_dir <- file.path(
    args$outdir,
    "differential_expression"
)

figure_dir <- file.path(
    args$outdir,
    "figures"
)


# 3. Validate inputs and dependencies

check_file(input_file)

check_packages(c(
    "DESeq2",
    "limma",
    "ggplot2",
    "SummarizedExperiment"
))

suppressPackageStartupMessages({
    library(DESeq2)
    library(limma)
    library(ggplot2)
})

create_output_dir(output_dir)
create_output_dir(figure_dir)

log_message("Starting batch-corrected PCA")

cat("Input file:", input_file, "\n")
cat("Output directory:", output_dir, "\n")
cat("Figure directory:", figure_dir, "\n")


# 4. Load variance-stabilized expression data

vsd <- readRDS(input_file)

metadata <- as.data.frame(
    SummarizedExperiment::colData(vsd)
)

vst_matrix <- SummarizedExperiment::assay(vsd)


# Confirm sample order

stopifnot(
    identical(
        colnames(vst_matrix),
        rownames(metadata)
    )
)


# 5. Remove study-associated variation
# Preserve subtype differences

design_matrix <- model.matrix(
    ~ subtype,
    data = metadata
)

corrected_matrix <- limma::removeBatchEffect(
    vst_matrix,
    batch = metadata$study,
    design = design_matrix
)


# 6. Select the same 500 most variable genes
# for both PCA plots

gene_variances <- apply(
    vst_matrix,
    1,
    var,
    na.rm = TRUE
)

top_genes <- names(
    sort(gene_variances, decreasing = TRUE)
)[1:500]


# 7. Function to calculate PCA and plot results

make_pca <- function(
    expression_matrix,
    genes,
    output_file,
    plot_title
) {

    pca <- prcomp(
        t(expression_matrix[genes, ]),
        scale. = FALSE
    )

    variance_explained <- 100 * (
        pca$sdev^2 / sum(pca$sdev^2)
    )

    pca_data <- data.frame(
        PC1 = pca$x[, 1],
        PC2 = pca$x[, 2],
        sample = rownames(pca$x)
    )

    pca_data <- merge(
        pca_data,
        metadata,
        by = "sample",
        sort = FALSE
    )

    p <- ggplot(
        pca_data,
        aes(
            x = PC1,
            y = PC2,
            color = subtype,
            shape = study
        )
    ) +
        geom_point(size = 4) +
        geom_text(
            aes(label = sample),
            vjust = -1,
            size = 3
        ) +
        labs(
            title = plot_title,
            x = paste0(
                "PC1 (",
                round(variance_explained[1], 1),
                "%)"
            ),
            y = paste0(
                "PC2 (",
                round(variance_explained[2], 1),
                "%)"
            ),
            color = "Subtype",
            shape = "Study"
        ) +
        theme_bw() +
        theme(
            plot.title = element_text(hjust = 0.5)
        )

    ggsave(
        output_file,
        plot = p,
        width = 8,
        height = 6,
        dpi = 300
    )

    write.csv(
        pca_data,
        sub("\\.png$", "_coordinates.csv", output_file),
        row.names = FALSE
    )

    return(pca_data)
}


# 8. Original PCA

original_pca <- make_pca(
    vst_matrix,
    top_genes,
    file.path(
        figure_dir,
        "DESeq2_PCA_uncorrected.png"
    ),
    "PCA Before Study Correction"
)


# 9. Batch-corrected PCA

corrected_pca <- make_pca(
    corrected_matrix,
    top_genes,
    file.path(
        figure_dir,
        "DESeq2_PCA_batch_corrected.png"
    ),
    "PCA After Study Correction"
)


# 10. Save corrected expression matrix

write.csv(
    corrected_matrix,
    file.path(
        output_dir,
        "VST_batch_corrected_visualization.csv"
    )
)

log_message(
    "Original and batch-corrected PCA plots generated successfully."
)
