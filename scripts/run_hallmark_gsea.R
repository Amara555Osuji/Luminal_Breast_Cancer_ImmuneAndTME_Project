# ============================================================
# Hallmark Gene Set Enrichment Analysis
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
        "results/pathway_enrichment/ranked_genes_with_symbols.csv"
    ),

    outdir = file.path(
        project_dir,
        "results"
    )
))


# Resolve output directories

pathway_dir <- file.path(
    args$outdir,
    "pathway_enrichment"
)

outdir <- file.path(
    pathway_dir,
    "hallmark"
)

figdir <- file.path(
    pathway_dir,
    "figures"
)


# Validate inputs and dependencies

check_file(args$input)

check_packages(c(
    "fgsea",
    "msigdbr",
    "ggplot2"
))

suppressPackageStartupMessages({
    library(fgsea)
    library(msigdbr)
    library(ggplot2)
})

create_output_dir(outdir)
create_output_dir(figdir)

log_message("Starting Hallmark GSEA")


# Load ranked DESeq2 genes

d <- read.csv(
    args$input,
    check.names = FALSE
)

stopifnot(
    nrow(d) > 0,
    all(
        c("SYMBOL", "stat") %in% colnames(d)
    ),
    !anyNA(d$SYMBOL),
    all(nzchar(d$SYMBOL)),
    !anyDuplicated(d$SYMBOL),
    is.numeric(d$stat)
)


# Construct the named ranking vector

ranks <- d$stat

names(ranks) <- d$SYMBOL

ranks <- ranks[is.finite(ranks)]

ranks <- sort(
    ranks,
    decreasing = TRUE
)

stopifnot(length(ranks) > 0)

cat("Number of ranked genes:", length(ranks), "\n")
cat("Input file:", args$input, "\n")
cat("Output directory:", outdir, "\n")

# Retrieve MSigDB Hallmark pathways
hallmark <- msigdbr(
  species="Homo sapiens",
  collection="H"
)

pathways <- split(
  hallmark$gene_symbol,
  hallmark$gs_name
)

# Run preranked GSEA
set.seed(123)

gsea <- fgseaMultilevel(
  pathways=pathways,
  stats=ranks,
  minSize=15,
  maxSize=500,
  eps=0
)

gsea <- as.data.frame(gsea)
gsea <- gsea[order(gsea$padj), ]

# Convert list columns for CSV output
gsea$leadingEdge <- vapply(
  gsea$leadingEdge,
  paste,
  collapse=";",
  FUN.VALUE=character(1)
)

write.csv(
  gsea,
  file.path(outdir, "Hallmark_GSEA_results.csv"),
  row.names=FALSE
)

cat("\n=== HALLMARK GSEA RESULTS ===\n")
print(
  head(
    gsea[, c("pathway","NES","pval","padj")],
    15
  ),
  row.names=FALSE
)

cat("\nSignificant Hallmark pathways (FDR < 0.05):",
    sum(gsea$padj < 0.05, na.rm=TRUE), "\n")

# Plot top pathways
top <- head(gsea, 20)

top$pathway <- gsub("HALLMARK_", "", top$pathway)
top$pathway <- gsub("_", " ", top$pathway)

top$pathway <- factor(
  top$pathway,
  levels=rev(top$pathway)
)

p <- ggplot(
  top,
  aes(x=NES, y=pathway, fill=NES > 0)
) +
  geom_col() +
  scale_fill_manual(
    values=c("TRUE"="#E78AC3", "FALSE"="#377EB8"),
    labels=c("FALSE"="Higher in Luminal A",
             "TRUE"="Higher in Luminal B")
  ) +
  labs(
    title="Hallmark pathway enrichment: Luminal B vs Luminal A",
    x="Normalized enrichment score (NES)",
    y="",
    fill="Enrichment direction"
  ) +
  theme_bw(base_size=11)

ggsave(
  file.path(figdir, "Hallmark_GSEA_top20.png"),
  p,
  width=11,
  height=8,
  dpi=300
)

cat("\nSUCCESS: Hallmark GSEA completed.\n")
