# ============================================================
# EPIC Visualization and Statistical Analysis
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
        "results/immune_infiltration/EPIC/EPIC_cell_fractions.csv"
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


# Resolve input and output paths

input <- args$input

outdir <- file.path(
    args$outdir,
    "immune_infiltration",
    "EPIC"
)

figdir <- file.path(
    outdir,
    "figures"
)

statdir <- file.path(
    outdir,
    "statistics"
)


# Validate inputs and dependencies

check_file(input)
check_file(args$metadata)

check_packages(c(
    "ggplot2",
    "pheatmap"
))

suppressPackageStartupMessages({
    library(ggplot2)
    library(pheatmap)
})

create_output_dir(outdir)
create_output_dir(figdir)
create_output_dir(statdir)

log_message(
    "Starting EPIC visualization and statistical analysis"
)


# 1. Load EPIC estimates

fractions <- read.csv(
    input,
    row.names = 1,
    check.names = FALSE
)

fractions <- as.matrix(fractions)

storage.mode(fractions) <- "numeric"


# 2. Load centralized sample metadata

metadata <- load_metadata(args$metadata)

stopifnot(
    setequal(
        unique(metadata$subtype),
        c("Luminal A", "Luminal B")
    )
)


# Preserve the original EPIC subtype labels

metadata$subtype <- factor(
    metadata$subtype,
    levels = c("Luminal A", "Luminal B"),
    labels = c("A", "B")
)

metadata$study <- factor(metadata$study)


# Validate estimated cell fractions

stopifnot(
    nrow(fractions) == nrow(metadata),
    ncol(fractions) > 0,
    !anyDuplicated(rownames(fractions)),
    !anyDuplicated(colnames(fractions)),
    setequal(rownames(fractions), metadata$sample),
    !anyNA(fractions),
    all(is.finite(fractions)),
    all(fractions >= 0),
    all(abs(rowSums(fractions) - 1) < 0.001)
)


# Align sample order

fractions <- fractions[
    metadata$sample,
    ,
    drop = FALSE
]

stopifnot(
    identical(
        rownames(fractions),
        metadata$sample
    )
)


# Validate statistical design

stopifnot(
    nlevels(metadata$study) >= 2
)

design_matrix <- model.matrix(
    ~ study + subtype,
    data = metadata
)

stopifnot(
    qr(design_matrix)$rank == ncol(design_matrix),
    nrow(design_matrix) > ncol(design_matrix)
)

write.csv(
    metadata,
    file.path(statdir, "sample_metadata.csv"),
    row.names = FALSE
)

cat("Number of samples:", nrow(fractions), "\n")
cat("Cell populations:", ncol(fractions), "\n")

print(table(metadata$study, metadata$subtype))

# 3. Convert to long format
long <- data.frame(
  sample = rep(rownames(fractions), times=ncol(fractions)),
  population = rep(colnames(fractions), each=nrow(fractions)),
  fraction = as.vector(fractions)
)

long <- merge(long, metadata, by="sample", sort=FALSE)
long$percentage <- long$fraction * 100

write.csv(
  long,
  file.path(outdir, "EPIC_fractions_with_metadata.csv"),
  row.names=FALSE
)

# 4. Heatmap
# Row-wise z-scores show variation within each population.
# Exclude otherCells from immune/stromal signature heatmap.
heat <- t(fractions[, colnames(fractions) != "otherCells",
                    drop=FALSE])

annotation <- metadata[, c("subtype","study")]
rownames(annotation) <- metadata$sample

png(file.path(figdir, "EPIC_cell_fraction_heatmap.png"),
    width=1800, height=1250, res=180)

pheatmap(
  heat,
  scale="row",
  cluster_rows=TRUE,
  cluster_cols=TRUE,
  annotation_col=annotation,
  main="EPIC estimated cell fractions (row z-scores)",
  fontsize_row=10,
  fontsize_col=9,
  border_color=NA
)
dev.off()

# 5. Subtype boxplots
p1 <- ggplot(long, aes(x=subtype, y=percentage, fill=subtype)) +
  geom_boxplot(width=0.55, alpha=0.55, outlier.shape=NA) +
  geom_point(
    aes(shape=study),
    size=2.5,
    position=position_jitter(
    width=0.07,
    height=0,
    seed=42)
  ) +
  facet_wrap(~population, scales="free_y", ncol=4) +
  scale_fill_manual(values=c(A="#377EB8", B="#E78AC3")) +
  labs(
    title="EPIC estimated cell fractions by breast cancer subtype",
    x="PAM50 subtype",
    y="Estimated cell fraction (%)",
    shape="Study"
  ) +
  theme_bw(base_size=11) +
  theme(
    legend.position="bottom",
    strip.text=element_text(face="bold")
  )

ggsave(
  file.path(figdir, "EPIC_subtype_boxplots.png"),
  p1, width=15, height=8.5, dpi=300
)

# 6. Study-stratified plot
p2 <- ggplot(
  long,
  aes(x=subtype, y=percentage, color=subtype)
) +
  geom_point(
    size=2.5,
    position=position_jitter(
    width=0.08,
    height=0,
    seed=42)
  ) +
  facet_grid(population ~ study, scales="free_y") +
  scale_color_manual(values=c(A="#377EB8", B="#E78AC3")) +
  labs(
    title="EPIC estimates stratified by study",
    x="PAM50 subtype",
    y="Estimated cell fraction (%)"
  ) +
  theme_bw(base_size=10) +
  theme(
    legend.position="bottom",
    strip.text.y=element_text(angle=0)
  )

ggsave(
  file.path(figdir, "EPIC_study_stratified.png"),
  p2, width=12, height=17, dpi=300
)


# 7. Exact study-stratified permutation tests

assignments <- generate_stratified_permutations(
    metadata = metadata,
    subtype_levels = c("A", "B"),
    max_permutations = 100000
)

cat(
    "Number of study-stratified permutations:",
    length(assignments),
    "\n"
)

get_coef <- function(y, subtype) {
  fit <- lm(y ~ metadata$study + subtype)
  unname(coef(fit)["subtypeB"])
}

stats <- lapply(colnames(fractions), function(pop) {
  y <- fractions[, pop]

  a <- y[metadata$subtype == "A"]
  b <- y[metadata$subtype == "B"]

  observed <- get_coef(y, metadata$subtype)

  permuted <- vapply(
    assignments,
    function(s) get_coef(y, s),
    numeric(1)
  )

  p <- mean(abs(permuted) >= abs(observed) - 1e-12)

  data.frame(
    population=pop,
    mean_A=mean(a),
    mean_B=mean(b),
    mean_A_percent=100*mean(a),
    mean_B_percent=100*mean(b),
    median_A=median(a),
    median_B=median(b),
    sd_A=sd(a),
    sd_B=sd(b),
    mean_difference_B_minus_A=mean(b)-mean(a),
    study_adjusted_difference=observed,
    permutation_p=p
  )
})

stats <- do.call(rbind, stats)

# Adjust for testing all eight reported EPIC categories.
stats$FDR_BH <- p.adjust(stats$permutation_p, method="BH")
stats <- stats[order(stats$permutation_p), ]

write.csv(
  stats,
  file.path(statdir, "EPIC_statistical_comparison.csv"),
  row.names=FALSE
)

cat("\n=== EPIC STATISTICAL RESULTS ===\n")
print(
  stats[, c(
    "population",
    "mean_A_percent",
    "mean_B_percent",
    "permutation_p",
    "FDR_BH"
  )],
  row.names=FALSE
)

cat("\nSUCCESS: EPIC plots and statistics completed.\n")
