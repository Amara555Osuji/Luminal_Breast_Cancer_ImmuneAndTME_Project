# ============================================================
# MCP-counter Visualization and Descriptive Statistics
# Luminal Breast Cancer Immune and TME Project
# ============================================================

# --------------------------------------------------
# 1. Load shared pipeline utilities
# --------------------------------------------------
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


# Resolve output paths

immune_dir <- file.path(
    args$outdir,
    "immune_infiltration"
)

output_dir <- file.path(
    immune_dir,
    "figures"
)


# Validate inputs and dependencies

check_file(args$input)
check_file(args$metadata)

check_packages(c(
    "ggplot2",
    "pheatmap"
))

suppressPackageStartupMessages({
    library(ggplot2)
    library(pheatmap)
})

create_output_dir(immune_dir)
create_output_dir(output_dir)

log_message("Starting MCP-counter visualization")


# Load MCP-counter scores

scores <- as.matrix(
    read.csv(
        args$input,
        row.names = 1,
        check.names = FALSE
    )
)

storage.mode(scores) <- "numeric"


# Load centralized sample metadata

metadata <- load_metadata(args$metadata)

stopifnot(
    setequal(
        unique(metadata$subtype),
        c("Luminal A", "Luminal B")
    ),
    !anyDuplicated(colnames(scores)),
    setequal(colnames(scores), metadata$sample),
    !anyNA(scores),
    all(is.finite(scores))
)

scores <- scores[
    ,
    metadata$sample,
    drop = FALSE
]


# Calculate sample counts for plot labels

subtype_counts <- table(
    factor(
        metadata$subtype,
        levels = c("Luminal A", "Luminal B")
    )
)

sample_subtitle <- paste0(
    "MCP-counter scores (",
    subtype_counts["Luminal A"],
    " Luminal A; ",
    subtype_counts["Luminal B"],
    " Luminal B)"
)

# --------------------------------------------------
# 2. Immune infiltration heatmap
# --------------------------------------------------

# Standardize each cell population across samples.
# This highlights relative patterns, not absolute
# differences between cell populations.

row_means <- rowMeans(scores)
row_sds <- apply(scores, 1, sd)

stopifnot(all(row_sds > 0))

scaled_scores <- sweep(scores, 1, row_means, "-")
scaled_scores <- sweep(scaled_scores, 1, row_sds, "/")

annotation <- data.frame(
    Subtype = metadata$subtype,
    Study = metadata$study
)

rownames(annotation) <- metadata$sample

study_levels <- sort(unique(metadata$study))

study_colors <- setNames(
    colorRampPalette(
        c("#984EA3", "#4DAF4A")
    )(length(study_levels)),
    study_levels
)

annotation_colors <- list(
    Subtype = c(
        "Luminal A" = "#377EB8",
        "Luminal B" = "#E41A1C"
    ),
    Study = study_colors
)

pheatmap(
    scaled_scores,
    annotation_col = annotation,
    annotation_colors = annotation_colors,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    scale = "none",
    color = colorRampPalette(
        c("#2166AC", "white", "#B2182B")
    )(100),
    main = "Immune and Stromal Infiltration in Luminal Breast Tumors",
    fontsize_row = 10,
    fontsize_col = 9,
    angle_col = 45,
    border_color = NA,
    filename = file.path(
        output_dir,
        "MCPcounter_immune_heatmap.png"
    ),
    width = 11,
    height = 7
)

# --------------------------------------------------
# 3. Convert scores into long format
# --------------------------------------------------

long_data <- data.frame(
    population = rep(
        rownames(scores),
        times = ncol(scores)
    ),
    sample = rep(
        colnames(scores),
        each = nrow(scores)
    ),
    score = as.vector(scores),
    stringsAsFactors = FALSE
)

long_data <- merge(
    long_data,
    metadata,
    by = "sample",
    sort = FALSE
)

long_data$subtype <- factor(
    long_data$subtype,
    levels = c("Luminal A", "Luminal B")
)

# --------------------------------------------------
# 4. Luminal A vs Luminal B boxplots
# --------------------------------------------------

p1 <- ggplot(
    long_data,
    aes(x = subtype, y = score, fill = subtype)
) +
    geom_boxplot(
        width = 0.55,
        alpha = 0.35,
        outlier.shape = NA
    ) +
    geom_point(
        aes(shape = study),
        size = 2.5,
        position = position_jitter(
            width = 0.1,
            height = 0,
            seed = 42
        )
    ) +
    facet_wrap(
        ~ population,
        scales = "free_y",
        ncol = 3
    ) +
    scale_fill_manual(
        values = c(
            "Luminal A" = "#377EB8",
            "Luminal B" = "#E41A1C"
        )
    ) +
    labs(
        title = "Immune Abundance: Luminal A vs Luminal B",
        subtitle = sample_subtitle,
        x = "Molecular subtype",
        y = "MCP-counter abundance score",
        shape = "Study"
    ) +
    theme_bw(base_size = 11) +
    theme(
        legend.position = "bottom",
        axis.text.x = element_text(
            angle = 30,
            hjust = 1
        ),
        strip.text = element_text(face = "bold")
    )

ggsave(
    file.path(output_dir, "MCPcounter_subtype_boxplots.png"),
    p1,
    width = 13,
    height = 12,
    dpi = 300
)

# --------------------------------------------------
# 5. Study-stratified visualization
# --------------------------------------------------

p2 <- ggplot(
    long_data,
    aes(
        x = subtype,
        y = score,
        color = subtype
    )
) +
    geom_point(
        size = 2.8,
        position = position_jitter(
            width = 0.08,
            height = 0,
            seed = 42
        )
    ) +
    facet_grid(
        population ~ study,
        scales = "free_y"
    ) +
    scale_color_manual(
        values = c(
            "Luminal A" = "#377EB8",
            "Luminal B" = "#E41A1C"
        )
    ) +
    labs(
        title = "Immune Infiltration by Study and Subtype",
        subtitle = "Individual tumor samples; no statistical significance implied",
        x = "Subtype",
        y = "MCP-counter score"
    ) +
    theme_bw(base_size = 10) +
    theme(
        legend.position = "bottom",
        axis.text.x = element_text(
            angle = 35,
            hjust = 1
        ),
        strip.text.y = element_text(
            angle = 0,
            size = 8
        )
    )

ggsave(
    file.path(output_dir, "MCPcounter_study_stratified.png"),
    p2,
    width = 12,
    height = 19,
    dpi = 300
)

# --------------------------------------------------
# 6. Subtype summary table
# --------------------------------------------------

summary_table <- aggregate(
    score ~ population + subtype,
    data = long_data,
    FUN = function(x) c(
        mean = mean(x),
        median = median(x),
        sd = sd(x),
        n = length(x)
    )
)

summary_output <- data.frame(
    population = summary_table$population,
    subtype = summary_table$subtype,
    mean = summary_table$score[, "mean"],
    median = summary_table$score[, "median"],
    sd = summary_table$score[, "sd"],
    n = summary_table$score[, "n"]
)

write.csv(
    summary_output,
    file.path(
        immune_dir,
        "MCPcounter_subtype_summary.csv"
    ),
    row.names = FALSE
)

write.csv(
    long_data,
    file.path(
        immune_dir,
        "MCPcounter_scores_with_metadata.csv"
    ),
    row.names = FALSE
)

cat("\nSUCCESS: All immune infiltration visualizations generated.\n")
print(list.files(output_dir))
