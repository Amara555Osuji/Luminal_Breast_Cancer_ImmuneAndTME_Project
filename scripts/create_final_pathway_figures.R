# ============================================================
# Final Immune-Related Pathway Figures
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

    gsea = file.path(
        project_dir,
        "results/pathway_enrichment/hallmark/Hallmark_GSEA_results.csv"
    ),

    ranked = file.path(
        project_dir,
        "results/pathway_enrichment/ranked_genes_with_symbols.csv"
    ),

    outdir = file.path(
        project_dir,
        "results"
    ),

    mode = "all"
))


# Validate execution mode

if (!args$mode %in% c("all", "summary", "curves")) {

    stop(
        "Invalid mode. Choose all, summary, or curves."
    )
}


# Resolve output directory

figdir <- file.path(
    args$outdir,
    "pathway_enrichment",
    "figures"
)


# Validate inputs and dependencies

check_file(args$gsea)

required_packages <- c("ggplot2")

if (args$mode %in% c("all", "curves")) {

    check_file(args$ranked)

    required_packages <- c(
        required_packages,
        "fgsea",
        "msigdbr"
    )
}

check_packages(required_packages)

suppressPackageStartupMessages({

    library(ggplot2)

    if (args$mode %in% c("all", "curves")) {

        library(fgsea)
        library(msigdbr)
    }
})

create_output_dir(figdir)

log_message("Starting final pathway figures")

cat("Execution mode:", args$mode, "\n")
cat("Figure directory:", figdir, "\n")


# Load Hallmark GSEA results

gsea <- read.csv(
    args$gsea,
    check.names = FALSE
)

stopifnot(
    nrow(gsea) > 0,
    all(
        c("pathway", "NES", "padj") %in% names(gsea)
    ),
    !anyNA(gsea$pathway),
    !anyDuplicated(gsea$pathway),
    is.numeric(gsea$NES),
    is.numeric(gsea$padj)
)

# -------------------------------
# Figure 1: Immune Hallmark GSEA
# -------------------------------

if (args$mode %in% c("all", "summary")) {

immune_names <- c(
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_COMPLEMENT",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_ALLOGRAFT_REJECTION"
)

immune <- gsea[gsea$pathway %in% immune_names, ]

stopifnot(
    nrow(immune) == length(immune_names),
    setequal(immune$pathway, immune_names),
    all(is.finite(immune$NES)),
    all(is.finite(immune$padj)),
    all(immune$padj >= 0),
    all(immune$padj <= 1)
)

immune$label <- gsub("HALLMARK_", "", immune$pathway)
immune$label <- gsub("_", " ", immune$label)

immune$direction <- ifelse(
  immune$NES > 0,
  "Luminal B",
  "Luminal A"
)

immune$significant <- ifelse(
  immune$padj < 0.05,
  "FDR < 0.05",
  "Not significant"
)

immune$label <- factor(
  immune$label,
  levels=immune$label[order(immune$NES)]
)

p <- ggplot(
  immune,
  aes(x=NES, y=label, fill=direction, alpha=significant)
) +
  geom_col(width=0.7) +
  geom_vline(xintercept=0, color="grey30") +
  scale_fill_manual(values=c(
    "Luminal A"="#377EB8",
    "Luminal B"="#E78AC3"
  )) +
  scale_alpha_manual(values=c(
    "FDR < 0.05"=1,
    "Not significant"=0.4
  )) +
  labs(
    title="Immune-related Hallmark pathway enrichment",
    subtitle="Luminal B versus Luminal A",
    x="Normalized enrichment score (NES)",
    y=NULL,
    fill="Enrichment direction",
    alpha="Significance"
  ) +
  theme_bw(base_size=12) +
  theme(
    plot.title=element_text(face="bold"),
    panel.grid.major.y=element_blank()
  )

ggsave(
  file.path(figdir, "Hallmark_immune_pathways.png"),
  p, width=11, height=6.5, dpi=300
)
cat("Created: Hallmark_immune_pathways.png\n")

}

# ---------------------------------
# Figure 2: GSEA enrichment curves
# ---------------------------------

if (args$mode %in% c("all", "curves")) {

d <- read.csv(
    args$ranked,
    check.names = FALSE
)

stopifnot(
    nrow(d) > 0,
    all(c("SYMBOL", "stat") %in% names(d)),
    !anyNA(d$SYMBOL),
    all(nzchar(d$SYMBOL)),
    !anyDuplicated(d$SYMBOL),
    is.numeric(d$stat)
)

ranks <- d$stat
names(ranks) <- d$SYMBOL
ranks <- sort(ranks[is.finite(ranks)], decreasing=TRUE)

hallmark <- msigdbr(
  species="Homo sapiens",
  collection="H"
)

pathways <- split(
  hallmark$gene_symbol,
  hallmark$gs_name
)

selected <- c(
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_COMPLEMENT"
)

stopifnot(
    all(selected %in% names(pathways)),
    all(selected %in% gsea$pathway),
    length(ranks) > 0
)

for (name in selected) {

  row <- gsea[gsea$pathway == name, ]

  if (nrow(row) != 1) next

  title <- paste0(
    gsub("_", " ", gsub("HALLMARK_", "", name)),
    "\nNES = ", round(row$NES, 2),
    " | FDR = ", signif(row$padj, 3)
  )

  p <- plotEnrichment(
    pathways[[name]],
    ranks
  ) +
    labs(title=title) +
    theme_bw(base_size=12)

  filename <- paste0(name, "_enrichment.png")

  ggsave(
    file.path(figdir, filename),
    p,
    width=9,
    height=5.5,
    dpi=300
  )

  cat("Created:", filename, "\n")
}

}

log_message(
    "SUCCESS: Requested final pathway figures generated."
)

cat("Figure directory:", figdir, "\n")