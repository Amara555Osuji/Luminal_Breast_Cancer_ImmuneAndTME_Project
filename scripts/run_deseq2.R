
# ============================================================
# Differential Gene Expression Analysis
# Luminal Breast Cancer Immune and TME Project
# Usage: Rscript scripts/run_deseq2.R --help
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


# 2. Define configurable command-line parameters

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

    outdir = file.path(
        project_dir,
        "results"
    )
))


# 3. Resolve input and output paths

metadata_file <- args$metadata
quant_dir <- args[["quant-dir"]]
tx2gene_file <- args$tx2gene

output_dir <- file.path(
    args$outdir,
    "differential_expression"
)

figure_dir <- file.path(
    args$outdir,
    "figures"
)


# 4. Validate inputs

check_file(metadata_file)
check_file(tx2gene_file)
check_directory(quant_dir)


# 5. Check and load required packages

check_packages(c(
    "tximport",
    "DESeq2",
    "apeglm",
    "ggplot2",
    "pheatmap"
))

suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
    library(apeglm)
    library(ggplot2)
    library(pheatmap)
})


# 6. Load centralized sample metadata

samples <- load_metadata(metadata_file)

expected_subtypes <- c(
    "Luminal A",
    "Luminal B"
)

if (!setequal(
    unique(samples$subtype),
    expected_subtypes
)) {
    stop(
        "Metadata must contain Luminal A and Luminal B samples."
    )
}

samples$subtype <- factor(
    samples$subtype,
    levels = expected_subtypes
)

samples$study <- factor(
    samples$study
)

if (nlevels(samples$study) < 2) {
    stop(
        "The study-adjusted model requires at least two studies."
    )
}


# 7. Create output directories

create_output_dir(output_dir)
create_output_dir(figure_dir)


# 8. Report analysis configuration

log_message("Starting DESeq2 analysis")

cat("Metadata:", metadata_file, "\n")
cat("Quantification directory:", quant_dir, "\n")
cat("Transcript mapping:", tx2gene_file, "\n")
cat("Output directory:", output_dir, "\n")
cat("Number of samples:", nrow(samples), "\n")

print(table(samples$study, samples$subtype))

# 9. Locate the Salmon quantification files
files <- file.path(quant_dir, samples$sample, "quant.sf")
names(files) <- samples$sample

if (!all(file.exists(files))) {
    stop("One or more Salmon quant.sf files are missing.")
}

# 10. Read transcript-to-gene mapping
tx2gene <- read.delim(
    tx2gene_file,
    header = TRUE,
    stringsAsFactors = FALSE
)

tx2gene <- unique(tx2gene[, c("transcript_id", "gene_id")])

cat("Transcript-to-gene mappings:", nrow(tx2gene), "\n")

# 11. Import Salmon data
txi <- tximport(
    files,
    type = "salmon",
    tx2gene = tx2gene,
    ignoreTxVersion = FALSE
)

saveRDS(txi, file.path(output_dir, "tximport_data.rds"))

# 12. Build DESeq2 dataset
design_matrix <- model.matrix(~ study + subtype, data = samples)

if (qr(design_matrix)$rank != ncol(design_matrix)) {
    stop("Design matrix is not full rank. Check study and subtype metadata.")
}

dds <- DESeqDataSetFromTximport(
    txi,
    colData = samples,
    design = ~ study + subtype
)

# Remove genes with very low counts
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]

cat("Genes retained after filtering:", nrow(dds), "\n")

# 13. Run differential expression
dds <- DESeq(dds)

cat("DESeq2 coefficients:\n")
print(resultsNames(dds))

res <- results(
    dds,
    contrast = c("subtype", "Luminal B", "Luminal A"),
    alpha = 0.05
)

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]

write.csv(
    res_df,
    file.path(output_dir, "LuminalB_vs_LuminalA_DESeq2.csv"),
    row.names = FALSE
)

# 14. Shrink log2 fold changes
coef_name <- grep(
    "subtype.*Luminal.B.*Luminal.A",
    resultsNames(dds),
    value = TRUE
)

if (length(coef_name) == 1) {
    res_shrunk <- lfcShrink(
        dds,
        coef = coef_name,
        type = "apeglm"
    )

    shrunk_df <- as.data.frame(res_shrunk)
    shrunk_df$gene_id <- rownames(shrunk_df)
    shrunk_df <- shrunk_df[order(shrunk_df$padj), ]

    write.csv(
        shrunk_df,
        file.path(output_dir, "LuminalB_vs_LuminalA_shrunken.csv"),
        row.names = FALSE
    )
} else {
    warning("Could not identify the subtype coefficient for apeglm shrinkage.")
}

# 15. Save normalized counts
normalized_counts <- counts(dds, normalized = TRUE)

write.csv(
    normalized_counts,
    file.path(output_dir, "normalized_gene_counts.csv")
)

# 16. Variance-stabilizing transformation
vsd <- vst(dds, blind = FALSE)

saveRDS(dds, file.path(output_dir, "DESeq2_dataset.rds"))
saveRDS(vsd, file.path(output_dir, "vst_data.rds"))

# 17. PCA plot
pca_data <- plotPCA(
    vsd,
    intgroup = c("subtype", "study"),
    returnData = TRUE
)

percent_var <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(
    pca_data,
    aes(PC1, PC2, color = subtype, shape = study)
) +
    geom_point(size = 4) +
    labs(
        title = "PCA: Luminal A and Luminal B Breast Tumors",
        x = paste0("PC1: ", percent_var[1], "%"),
        y = paste0("PC2: ", percent_var[2], "%")
    ) +
    theme_bw()

ggsave(
    file.path(figure_dir, "DESeq2_PCA.png"),
    pca_plot,
    width = 8,
    height = 6,
    dpi = 300
)

# 18. Sample distance heatmap
sample_dist <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dist)

annotation <- as.data.frame(
    colData(vsd)[, c("subtype", "study")]
)

pheatmap(
    sample_dist_matrix,
    annotation_col = annotation,
    annotation_row = annotation,
    filename = file.path(figure_dir, "sample_distance_heatmap.png"),
    width = 8,
    height = 7
)

# 19. MA plot
png(
    file.path(figure_dir, "DESeq2_MA_plot.png"),
    width = 1800,
    height = 1400,
    res = 200
)

plotMA(
    res,
    ylim = c(-5, 5),
    main = "Luminal B vs Luminal A"
)

dev.off()

# 20. Volcano plot
volcano_data <- res_df[
    !is.na(res_df$padj) & !is.na(res_df$log2FoldChange),
]

volcano_data$significance <- ifelse(
    volcano_data$padj < 0.05 &
        abs(volcano_data$log2FoldChange) > 1,
    "Significant",
    "Not significant"
)

volcano_plot <- ggplot(
    volcano_data,
    aes(
        x = log2FoldChange,
        y = -log10(pmax(padj, .Machine$double.xmin)),
        color = significance
    )
) +
    geom_point(alpha = 0.65, size = 1.5) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(
        title = "Differential Expression: Luminal B vs Luminal A",
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted P-value"
    ) +
    theme_bw()

ggsave(
    file.path(figure_dir, "DESeq2_volcano_plot.png"),
    volcano_plot,
    width = 8,
    height = 6,
    dpi = 300
)

# 21. Print summary
cat("\nDESeq2 analysis completed.\n")
cat("Total genes tested:", sum(!is.na(res$padj)), "\n")
cat("Significant genes (adjusted p < 0.05):",
    sum(res$padj < 0.05, na.rm = TRUE), "\n")
cat("Results directory:", output_dir, "\n")
cat("Figures directory:", figure_dir, "\n")
