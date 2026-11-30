
# ============================================================
# Improved GO Biological Process Dotplot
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
        "results/pathway_enrichment/go/GO_BP_enrichment_results.csv"
    ),

    outdir = file.path(
        project_dir,
        "results"
    )
))

figdir <- file.path(
    args$outdir,
    "pathway_enrichment",
    "figures"
)


# 3. Validate inputs and dependencies

check_file(args$input)

check_packages(c("ggplot2"))

suppressPackageStartupMessages({
    library(ggplot2)
})

create_output_dir(figdir)

log_message("Starting improved GO dotplot")


# 4. Load GO enrichment results

d <- read.csv(
    args$input,
    check.names = FALSE
)

stopifnot(
    all(
        c(
            "p.adjust",
            "GeneRatio",
            "Description",
            "Count"
        ) %in% names(d)
    ),
    is.numeric(d$p.adjust),
    is.numeric(d$Count)
)


# 5. Select significant GO terms

d <- d[
    !is.na(d$p.adjust) &
    d$p.adjust < 0.05,
]

d <- head(
    d[order(d$p.adjust), ],
    18
)

if (nrow(d) == 0) {
    log_message(
        "No significant GO terms available for plotting."
    )

    quit(save = "no", status = 0)
}


# 6. Convert gene ratios into numeric values

d$GeneRatioNumeric <- vapply(
    strsplit(d$GeneRatio, "/"),
    function(x) as.numeric(x[1]) / as.numeric(x[2]),
    numeric(1)
)

stopifnot(
    all(is.finite(d$GeneRatioNumeric)),
    all(d$GeneRatioNumeric >= 0),
    all(d$GeneRatioNumeric <= 1)
)


# 7. Format GO term descriptions

d$Description <- vapply(
    d$Description,
    function(x) paste(
        strwrap(x, width = 38),
        collapse = "\n"
    ),
    character(1)
)

d$Description <- factor(
    d$Description,
    levels = rev(d$Description)
)


# 8. Generate the improved GO dotplot

p <- ggplot(
    d,
    aes(
        x = GeneRatioNumeric,
        y = Description,
        size = Count,
        color = p.adjust
    )
) +
    geom_point() +
    scale_color_gradient(
        low = "#C0392B",
        high = "#2471A3"
    ) +
    labs(
        title = "GO Biological Process enrichment",
        subtitle = "Significant terms (FDR < 0.05)",
        x = "Gene ratio",
        y = NULL,
        color = "Adjusted p-value",
        size = "Gene count"
    ) +
    theme_bw(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        axis.text.y = element_text(size = 10),
        panel.grid.minor = element_blank()
    )


# 9. Save the figure

ggsave(
    file.path(
        figdir,
        "GO_BP_dotplot_improved.png"
    ),
    p,
    width = 12,
    height = 9,
    dpi = 300
)


# 10. Report completion

cat("GO terms plotted:", nrow(d), "\n")

log_message(
    "SUCCESS: Improved GO dotplot saved."
)

cat("Figure directory:", figdir, "\n")