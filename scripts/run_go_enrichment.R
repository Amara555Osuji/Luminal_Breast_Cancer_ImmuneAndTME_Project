# ============================================================
# Gene Ontology Biological Process Enrichment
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


# Resolve output directories

pathway_dir <- file.path(
    args$outdir,
    "pathway_enrichment"
)

outdir <- file.path(
    pathway_dir,
    "go"
)

figdir <- file.path(
    pathway_dir,
    "figures"
)


# Validate inputs and dependencies

check_file(args$input)

check_packages(c(
    "clusterProfiler",
    "org.Hs.eg.db",
    "AnnotationDbi",
    "ggplot2",
    "enrichplot"
))

suppressPackageStartupMessages({
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(AnnotationDbi)
    library(ggplot2)
})

create_output_dir(outdir)
create_output_dir(figdir)

log_message("Starting GO Biological Process enrichment")


# Load original DESeq2 results to define the tested universe

d <- read.csv(
    args$input,
    check.names = FALSE
)

stopifnot(
    nrow(d) > 0,
    all(
        c("gene_id", "padj") %in% names(d)
    ),
    !anyNA(d$gene_id),
    all(nzchar(d$gene_id)),
    is.numeric(d$padj)
)

cat("Input file:", args$input, "\n")
cat("Output directory:", outdir, "\n")

d$ENSEMBL <- sub("\\.[0-9]+$", "", d$gene_id)

# Only genes with valid adjusted p-values
tested <- d[!is.na(d$padj), ]

# Significant genes
sig <- tested[tested$padj < 0.05, ]

# Map Ensembl to Entrez IDs
background <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys=unique(tested$ENSEMBL),
  column="ENTREZID",
  keytype="ENSEMBL",
  multiVals="first"
)

significant <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys=unique(sig$ENSEMBL),
  column="ENTREZID",
  keytype="ENSEMBL",
  multiVals="first"
)

background <- unique(na.omit(unname(background)))
significant <- unique(na.omit(unname(significant)))

significant <- intersect(significant, background)

cat("Tested genes with Entrez IDs:", length(background), "\n")
cat("Significant genes with Entrez IDs:", length(significant), "\n")

# GO Biological Process overrepresentation
ego <- enrichGO(
  gene=significant,
  universe=background,
  OrgDb=org.Hs.eg.db,
  keyType="ENTREZID",
  ont="BP",
  pAdjustMethod="BH",
  pvalueCutoff=1,
  qvalueCutoff=1,
  readable=TRUE
)

go_results <- as.data.frame(ego)

write.csv(
  go_results,
  file.path(outdir, "GO_BP_enrichment_results.csv"),
  row.names=FALSE
)

cat("\n=== TOP GO BIOLOGICAL PROCESSES ===\n")

if (nrow(go_results) > 0) {
  print(
    head(
      go_results[, c("ID","Description","GeneRatio","p.adjust")],
      20
    ),
    row.names=FALSE
  )

  cat("\nGO terms with FDR < 0.05:",
      sum(go_results$p.adjust < 0.05, na.rm=TRUE), "\n")

  png(
    file.path(figdir, "GO_BP_dotplot.png"),
    width=2000, height=1400, res=200
  )

  print(
  enrichplot::dotplot(
    ego,
    showCategory=20,
    title="GO Biological Process enrichment"
  )
)

  dev.off()
} else {
  cat("No GO terms returned.\n")
}

cat("\nSUCCESS: GO enrichment completed.\n")
