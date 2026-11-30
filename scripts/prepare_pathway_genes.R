# ============================================================
# Gene Preparation for Pathway Enrichment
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

project_dir <- get_project_dir()


# Define command-line parameters

args <- parse_args(list(

    input = file.path(
        project_dir,
        "results/differential_expression/LuminalB_vs_LuminalA_DESeq2.csv"
    ),

    outdir = file.path(
        project_dir,
        "results"
    )
))

input <- args$input

outdir <- file.path(
    args$outdir,
    "pathway_enrichment"
)


# Validate inputs and dependencies

check_file(input)

check_packages(c(
    "org.Hs.eg.db",
    "AnnotationDbi",
    "dplyr"
))

suppressPackageStartupMessages({
    library(org.Hs.eg.db)
    library(AnnotationDbi)
    library(dplyr)
})

create_output_dir(outdir)

log_message("Starting pathway gene preparation")


# Load original differential expression results

d <- read.csv(
    input,
    check.names = FALSE
)

stopifnot(
    nrow(d) > 0,
    all(
        c(
            "gene_id",
            "stat",
            "padj",
            "log2FoldChange"
        ) %in% names(d)
    ),
    !anyNA(d$gene_id),
    all(nzchar(d$gene_id)),
    is.numeric(d$stat),
    is.numeric(d$padj),
    is.numeric(d$log2FoldChange)
)

cat("Input file:", input, "\n")
cat("Output directory:", outdir, "\n")

# Remove Ensembl version suffix
d$ensembl <- sub("\\.[0-9]+$", "", d$gene_id)

# Map to gene symbols
mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys=unique(d$ensembl),
  columns="SYMBOL",
  keytype="ENSEMBL"
)

mapping <- mapping[!is.na(mapping$SYMBOL), ]
mapping <- mapping[!duplicated(mapping$ENSEMBL), ]

d <- left_join(d, mapping, by=c("ensembl"="ENSEMBL"))

# Keep genes with valid Wald statistics and symbols
ranked <- d %>%
  filter(!is.na(stat), is.finite(stat), !is.na(SYMBOL), SYMBOL != "") %>%
  arrange(desc(abs(stat))) %>%
  distinct(SYMBOL, .keep_all=TRUE) %>%
  arrange(desc(stat))

# Save ranked genes
write.csv(
  ranked,
  file.path(outdir, "ranked_genes_with_symbols.csv"),
  row.names=FALSE
)

# Save significant genes for ORA
significant <- ranked %>%
  filter(!is.na(padj), padj < 0.05)

write.csv(
  significant,
  file.path(outdir, "significant_genes_for_ORA.csv"),
  row.names=FALSE
)

cat("Total input genes:", nrow(d), "\n")
cat("Mapped and ranked genes:", nrow(ranked), "\n")
cat("Significant mapped genes:", nrow(significant), "\n")
cat("SUCCESS: Gene preparation completed.\n")
