
# Comparative Analysis of Immune Infiltration in Luminal A and Luminal B Breast Cancer Using RNA Sequencing

![R](https://img.shields.io/badge/R-4.4-276DC3)
![Nextflow](https://img.shields.io/badge/Nextflow-Workflow-23AA62)
![nf-core](https://img.shields.io/badge/nf--core-rnaseq-24B064)
![Slurm](https://img.shields.io/badge/HPC-Slurm-blue)
![Tests](https://img.shields.io/badge/Statistical%20Tests-8%2F8%20Passed-brightgreen)

Amarachukwu Iyke-Osuji  
Georgetown University  
BINF5240  
29/11/2026


---

## Table of Contents

- [Abstract](#abstract)
- [Scientific Background](#scientific-background)
- [Research Question and Hypothesis](#research-question-and-hypothesis)
- [Project Objectives](#project-objectives)
- [Pipeline](#pipeline)
- [Dataset and Sample Selection](#dataset-and-sample-selection)
- [Computational Workflow](#computational-workflow)
- [Methodology](#methodology)
- [Repository Structure](#repository-structure)
- [Software Architecture](#software-architecture)
- [Software Requirements](#software-requirements)
- [Installation and Configuration](#installation-and-configuration)
- [Running the Pipeline](#running-the-pipeline)
- [HPC Execution](#hpc-execution)
- [Results](#results)
- [Integrated Biological Interpretation](#integrated-biological-interpretation)
- [Limitations](#limitations)
- [Conclusion](#conclusion)
- [Future Directions](#future-directions)
- [Data Resources](#public-data-resources)
- [References](#references)
- [Acknowledgments](#acknowledgments)
- [Author](#author)


---

## Abstract

Luminal A and Luminal B breast cancers exhibit distinct molecular characteristics, however, differences in their tumor immune microenvironment may provide additional insight into their biological heterogeneity. This study looks into immune infiltration and associated transcriptional characteristics between Luminal A and Luminal B breast cancer using publicly available bulk RNA sequencing data. Six samples, containing three Luminal A and three Luminal B tumors from two independent studies, were processed using the nf-core/rnaseq pipeline. Differential gene expression analysis was performed using DESeq2 while accounting for study-associated variation. Immune and stromal cellular representation was estimated using MCP-counter and EPIC, followed by study-stratified permutation testing. Functional enrichment was evaluated through Hallmark Gene Set Enrichment Analysis and Gene Ontology Biological Process overrepresentation analysis.

Differential expression analysis identified 413 statistically significant genes at a false discovery rate (FDR) below 0.05. Both cellular estimation methods indicated higher mean CD8 T cell and B cell representation in Luminal B and higher fibroblast and endothelial cell representation in Luminal A. However, no cellular population comparisons reached statistical significance. Hallmark enrichment analysis identified 28 significant gene sets, with Luminal B exhibiting enrichment of proliferation-associated and interferon-responsive signatures, while Luminal A exhibited enrichment of inflammatory, complement-associated, and epithelial-mesenchymal transition-associated signatures. Gene Ontology analysis identified 18 significantly enriched biological processes, including vascular development and extracellular matrix organization.

These findings suggest that immune-associated differences between luminal breast cancer subtypes may involve distinct transcriptional activities and stromal characteristics rather than cellular abundance alone.


## Scientific Background

Advances in gene expression profiling have enabled the classification of breast cancer into distinct intrinsic molecular subtypes, including Luminal A, Luminal B, HER2-enriched, and basal-like breast cancer. Luminal A and Luminal B breast cancers are the two major intrinsic molecular subtypes that generally exhibit estrogen receptor-associated gene expression. Despite their shared luminal characteristics, the two differ in their transcriptional profiles, proliferative activity, and clinical behavior. Luminal A breast cancer is generally associated with lower proliferative activity and more favorable clinical outcomes, while Luminal B breast cancer typically exhibits increased expression of proliferation-associated genes and less favorable outcomes. However, differences between the luminal subtypes may extend beyond tumor-intrinsic molecular characteristics since increasing evidence suggests that interactions between malignant cells and their surrounding cellular environment contribute to breast cancer heterogeneity, disease progression, and therapeutic responses.

The tumor microenvironment is a complex biological system comprising malignant cells, immune cells, fibroblasts, endothelial cells, extracellular matrix components, and signaling molecules. Immune populations, including T lymphocytes, B lymphocytes, natural killer cells, macrophages, dendritic cells, and neutrophils, contribute to the regulation of tumor-associated immune responses.

Bulk RNA sequencing acquires transcriptional activities from multiple cellular populations within a tissue sample, providing information about both malignant cells and their surrounding microenvironment. However, because bulk transcriptomic data represent combined gene expression across heterogeneous cellular populations, the abundance and transcriptional activity of individual cell types cannot be directly distinguished. Computational cellular estimation approaches have been developed to address this limitation by utilizing population-specific gene expression signatures and reference expression profiles. Methods such as MCP-counter and EPIC enable the estimation of immune and stromal cellular representation from bulk transcriptomic data.


---

## Research Question and Hypothesis

### Research Question

How do immune cell infiltration patterns within the tumor microenvironment differ between Luminal A and Luminal B breast cancer subtypes?

### Hypothesis

The study hypothesizes that Luminal A and Luminal B breast cancer exhibit differences in estimated immune cellular infiltration and immune-associated transcriptional activities, reflecting their distinct molecular characteristics and tumor microenvironment interactions.

---

## Project Objectives

1. Acquire and process publicly available RNA sequencing data from Luminal A and Luminal B breast cancer samples using a reproducible computational workflow.
2. Characterize global transcriptional variation and identify molecular subtype-associated differentially expressed genes while accounting for study-associated variation.
3. Estimate and compare immune and stromal cellular representation using complementary computational approaches, specifically MCP-counter and EPIC.
4. Evaluate the statistical evidence supporting differences in estimated cellular populations between the molecular subtypes.
5. Identify immune-associated and broader biological transcriptional programs through functional pathway enrichment analysis.
6. Integrate differential gene expression, cellular estimation, and functional enrichment findings to characterize potential differences in tumor microenvironment composition and immune-associated transcriptional regulation.

---

## Pipeline

Pipeline: nf-core/rnaseq v3.26.0
Workflow: STAR–Salmon (star_salmon)
Reference genome: Human GRCh38
Gene annotation: GENCODE v50

Raw FASTQ files > FastQC (sequencing quality assessment) > Read Preprocessing (Adapter and quality trimming) > STAR (Splice aware alignment to GRCh38 ref genome) > Salmon (Transcript level expression quantification) > MultiQC (Overall quality and processing reports) > Quantified expression data/quant.sf (estimates counts and TPM values) > tximport (transcript - gene expression) > DESeq2 (differential expression and PCA) > MCP-counter & EPIC (Immune and stromal estimation) > Integrated analysis (Hallmark GSEA, GO enrichment, biological interpretation)

The nf-core/rnaseq STAR–Salmon workflow was selected because it provides a standardized, reproducible, and scalable approach to RNA-seq processing, generating expression estimates suitable for downstream differential expression, immune infiltration, and functional enrichment analyses.

## Dataset and Sample Selection

RNA sequencing data were obtained from the National Center
for Biotechnology Information Gene Expression Omnibus (GEO)
and Sequence Read Archive (SRA).

The dataset consists of six samples representing two independent
BioProjects, with three Luminal A and three Luminal B samples.


### Original GEO Studies

The six RNA sequencing samples were selected from two publicly
available Gene Expression Omnibus (GEO) Series datasets:

| GEO Series | BioProject | Luminal A | Luminal B | Total samples selected |
|---|---|---:|---:|---:|
| [GSE267444](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267444) | PRJNA1111520 | 1 | 1 | 2 |
| [GSE345865](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE345865) | PRJNA1522262 | 2 | 2 | 4 |

The original GEO Series records provide information about
the study design, sample characteristics, experimental
protocols, and associated sequencing data.


### Sample Metadata

| GEO accession | SRA run accession | Subtype | BioProject |
|---|---|---|---|
| GSM8266838 | SRR29022839 | Luminal A | PRJNA1111520 |
| GSM8266836 | SRR29022841 | Luminal B | PRJNA1111520 |
| GSM10018203 | SRR40470979 | Luminal A | PRJNA1522262 |
| GSM10018205 | SRR40470977 | Luminal B | PRJNA1522262 |
| GSM10018207 | SRR40470975 | Luminal B | PRJNA1522262 |
| GSM10018209 | SRR40470970 | Luminal A | PRJNA1522262 |

### Study Distribution

| Study | Luminal A | Luminal B | Total |
|---|---:|---:|---:|
| PRJNA1111520 | 1 | 1 | 2 |
| PRJNA1522262 | 2 | 2 | 4 |
| Total | 3 | 3 | 6 |



### Sample Characteristics

- Organism: Homo sapiens
- Sequencing strategy: RNA-seq
- Library layout: Paired-end
- Sequencing platform: Illumina NovaSeq 6000
- Reference genome: GRCh38
- Reference annotation: GENCODE release 50

### Metadata Documentation

The centralized analytical metadata file is:

`data/metadata/analysis_samples.csv`

This file contains the sample identifier, breast cancer subtype,
and study identifier used by the analytical modules.

Original GEO records, SRA records, accession lists, sequencing
samplesheets, and transcript-to-gene mapping information are
also under `data/metadata/`.


---

## Computational Workflow

```mermaid
flowchart TD
    A["Public GEO and SRA accessions"] --> B["nf-core/fetchngs"]
    B --> C["Paired-end FASTQ files"]
    C --> D["FastQC and MultiQC"]
    C --> E["nf-core/rnaseq"]
    F["GRCh38 and GENCODE v50"] --> E
    E --> G["STAR alignment and Salmon quantification"]
    G --> H["tximport and DESeq2"]
    G --> I["Gene-level TPM preparation"]
    H --> J["PCA and differential expression"]
    H --> K["Gene identifier mapping"]
    I --> L["MCP-counter"]
    I --> M["EPIC"]
    L --> N["Study-stratified permutation testing"]
    M --> N
    K --> O["Hallmark GSEA"]
    H --> P["GO biological process enrichment"]
    J --> Q["Integrated biological interpretation"]
    N --> Q
    O --> Q
    P --> Q
```

This workflow combines established nf-core pipelines with
custom R and Bash analytical modules.

---

## Methodology

### 1. Data Acquisition

Public sequencing accessions were retrieved from GEO and SRA.

The nf-core/fetchngs pipeline (version 1.13.0) was used to
download sequencing data and generate RNA-seq-compatible
samplesheet information.

FASTQ files were obtained using the FTP download method.

The accession list is available at:

`data/metadata/sra_run_ids.csv`

Raw sequencing files are excluded from version control because
of their size and availability through public repositories.

### 2. Sequencing Quality Control

FastQC was used to evaluate raw sequencing quality, including
base quality distributions, sequence composition, adapter
content, and sequence duplication.

MultiQC was used to aggregate quality control outputs into
consolidated reports.

Quality control outputs were reviewed before downstream
analysis.

All six selected samples were retained in the final analysis.

### 3. RNA-seq Alignment and Quantification

RNA sequencing data were processed using nf-core/rnaseq
version 3.26.0.

The workflow used the `star_salmon` alignment and
quantification configuration.

STAR was used for reference genome alignment, while Salmon
was used for transcript abundance estimation using
transcriptome alignments.

Reference resources consisted of:

- GRCh38 primary assembly genome sequence
- GENCODE release 50 primary assembly annotation

The resulting Salmon `quant.sf` files were used for downstream
gene expression and immune infiltration analyses.

### 4. Transcript-to-Gene Mapping

Transcript identifiers and gene identifiers were extracted
from the GENCODE GTF annotation.

The mapping was retained in:

`data/metadata/tx2gene_gencode_v50.tsv`

The mapping allows transcript-level Salmon quantifications
to be summarized at the gene level using tximport.

### 5. Differential Gene Expression

Transcript abundance estimates were imported into R using
tximport and summarized at the gene level.

DESeq2 was used for differential expression analysis.

Genes were retained when they had at least 10 counts in
at least two samples.

The statistical design incorporated study membership:

```r
design = ~ study + subtype
```

The primary contrast was:

```r
contrast = c("subtype", "Luminal B", "Luminal A")
```

Positive log2 fold changes indicate higher expression in
Luminal B relative to Luminal A.

Negative log2 fold changes indicate higher expression in
Luminal A relative to Luminal B.

Statistical significance was defined using the
Benjamini-Hochberg adjusted p-value threshold of 0.05.

The apeglm method was used for log2 fold-change shrinkage.

### 6. Principal Component Analysis

Variance-stabilized expression values were used to investigate
sample-level expression patterns.

Principal component analysis was performed before and after
study-associated variation was removed using limma.

The batch-corrected PCA used the 500 most variable genes,
with subtype included in the design to preserve the
biological contrast of interest.

Study correction was performed for visualization purposes.

Differential expression testing used the original count-based
DESeq2 model with study included as a covariate, rather than
the batch-corrected expression matrix.

### 7. Gene Expression Preparation for Immune Deconvolution

Salmon transcript abundance estimates were summarized into
gene-level transcripts per million (TPM).

Ensembl gene identifiers were mapped to gene symbols using
the GENCODE annotation.

Expression values associated with duplicate gene symbols
were aggregated.

Two expression matrices were generated:

- Linear gene-level TPM
- Log2-transformed gene-level TPM, using log2(TPM + 1)

These matrices were used as inputs for EPIC and MCP-counter,
respectively.

### 8. MCP-counter Immune Deconvolution

MCP-counter estimates the abundance of immune and stromal
populations using population-specific transcriptional
markers.

The analysis included ten populations:

- T cells
- CD8 T cells
- Cytotoxic lymphocytes
- NK cells
- B lineage
- Monocytic lineage
- Myeloid dendritic cells
- Neutrophils
- Endothelial cells
- Fibroblasts

MCP-counter produces population-specific abundance scores,
not absolute cell fractions or percentages.

Scores were compared between samples within the same
population.

### 9. EPIC Immune Deconvolution

EPIC was used as a complementary approach to estimate
cellular fractions from bulk gene expression profiles.

The tumor reference profile (`TRef`) was used with linear
gene-level TPM values.

Estimated populations included:

- B cells
- CD4 T cells
- CD8 T cells
- NK cells
- Macrophages
- Endothelial cells
- Cancer-associated fibroblasts
- Other cells

The `otherCells` category represents cellular components
not explicitly modeled by the reference profiles and should
not be interpreted as a direct measure of tumor purity.

### 10. Statistical Analysis of Immune Infiltration

Subtype-associated differences were evaluated using
study-adjusted linear models.

For each population, the estimated subtype effect was
obtained from a model of the form:

```r
score ~ study + subtype
```

Exact permutation testing was performed by rearranging
subtype assignments within each study while preserving
the original subtype counts.

The total number of possible assignments was:

```text
C(2,1) × C(4,2) = 2 × 6 = 12
```

Two-sided permutation p-values were calculated using the
absolute magnitude of the observed and permuted subtype
effects.

Benjamini-Hochberg correction was applied separately to
the MCP-counter and EPIC population-level tests.

### 11. Hallmark Gene Set Enrichment Analysis

Differential expression results were mapped from Ensembl
identifiers to gene symbols.

Genes were ranked using the DESeq2 Wald statistic.

Duplicate gene symbols were resolved by retaining the
entry with the largest absolute ranking statistic.

Hallmark gene sets were obtained through msigdbr.

Gene set enrichment analysis was performed using fgsea
with gene set sizes between 15 and 500 genes.

Positive normalized enrichment scores (NES) indicate
enrichment toward Luminal B.

Negative NES values indicate enrichment toward Luminal A.

### 12. Gene Ontology Enrichment

Gene Ontology biological process enrichment was performed
using clusterProfiler.

Significant differentially expressed genes were mapped
to Entrez gene identifiers.

Genes with valid adjusted p-values were used to define
the background universe before identifier mapping.

Enrichment was evaluated using multiple testing correction.

Because the significant gene list included genes from both
directions of differential expression, the GO analysis was
not subtype-directional.

---

## Repository Structure

```text
Luminal_Breast_Cancer_ImmuneAndTME_Project/
|
|-- README.md
|-- .gitignore
|-- run_pipeline.sh
|
|-- config/
|   `-- nextflow.config
|
|-- environments/
|   |-- nextflow.yml
|   |-- rnaseq_analysis.yml
|   `-- pathway_analysis.yml
|
|-- data/
|   `-- metadata/
|       |-- analysis_samples.csv
|       |-- geo_records/
|       |-- sra_records/
|       |-- nfcore_samplesheet.csv
|       |-- sra_run_ids.csv
|       `-- tx2gene_gencode_v50.tsv
|
|-- scripts/
|   |-- fetch_data.sh
|   |-- run_rnaseq.sh
|   |-- run_deseq2.R
|   |-- batch_corrected_pca.R
|   |-- prepare_immune_tpm.R
|   |-- run_mcpcounter.R
|   |-- plot_immune_infiltration.R
|   |-- immune_statistical_analysis.R
|   |-- run_epic.R
|   |-- plot_and_analyze_epic.R
|   |-- prepare_pathway_genes.R
|   |-- run_hallmark_gsea.R
|   |-- run_go_enrichment.R
|   |-- improve_go_dotplot.R
|   |-- create_final_pathway_figures.R
|   |
|   |-- utils/
|   |   |-- common.R
|   |   `-- statistics.R
|   |
|   `-- hpc/
|       |-- common.sh
|       `-- 14 individual Slurm job scripts
|
|-- tests/
|   `-- test_statistics.R
|
`-- results/
    |-- qc/
    |-- rnaseq/
    |-- differential_expression/
    |-- immune_infiltration/
    |   `-- EPIC/
    |-- pathway_enrichment/
    `-- figures/
        |-- DESeq2/
        |-- MCPcounter/
        |-- EPIC/
        `-- Pathway_Enrichment/
```



---

## Software Architecture

The computational workflow is organized using modular
programming principles.

### Analytical Modules

Each R script performs a defined analytical task and can
be executed independently.

| Script | Function |
|---|---|
| `run_deseq2.R` | Differential gene expression |
| `batch_corrected_pca.R` | Study-corrected PCA |
| `prepare_immune_tpm.R` | Gene-level expression preparation |
| `run_mcpcounter.R` | MCP-counter deconvolution |
| `plot_immune_infiltration.R` | MCP-counter visualization |
| `immune_statistical_analysis.R` | MCP-counter permutation testing |
| `run_epic.R` | EPIC deconvolution |
| `plot_and_analyze_epic.R` | EPIC visualization and statistics |
| `prepare_pathway_genes.R` | Gene mapping and ranking |
| `run_hallmark_gsea.R` | Hallmark pathway enrichment |
| `run_go_enrichment.R` | GO biological process enrichment |
| `improve_go_dotplot.R` | GO enrichment visualization |
| `create_final_pathway_figures.R` | Final pathway figures |

### Shared Utilities

`common.R` provides reusable functions for:

- Command-line argument parsing
- Project directory resolution
- Input file validation
- Output directory creation
- Metadata validation
- Package availability checks
- Logging

`statistics.R` provides a shared function for generating
study-stratified permutation assignments.

The shared statistical implementation reduces code
duplication between MCP-counter and EPIC.

`common.sh` provides shared HPC environment initialization
and software environment activation.

### Centralized Controller

`run_pipeline.sh` coordinates the execution of the
individual analytical modules.

It supports stage selection, configurable input files,
custom output directories, software environment selection,
dry-run execution, and statistical unit testing.


---

## Software Requirements

### Core Software

| Software | Version or configuration |
|---|---|
| R | 4.4 series |
| Bash | Shell scripting |
| Nextflow | 25.04.8 documented environment |
| Java | OpenJDK 17 |
| nf-core/fetchngs | 1.13.0 |
| nf-core/rnaseq | 3.26.0 |
| SingularityPRO | 4.1.2 |
| MultiQC | 1.35 |
| Slurm | HPC job scheduling |



### R Packages

| Package | Purpose |
|---|---|
| tximport | Transcript-to-gene summarization |
| DESeq2 | Differential expression |
| apeglm | Fold-change shrinkage |
| limma | Study-associated expression correction |
| SummarizedExperiment | Expression data structures |
| MCPcounter | Immune and stromal abundance estimation |
| EPIC | Cell fraction estimation |
| fgsea | Gene set enrichment |
| msigdbr | Hallmark gene sets |
| clusterProfiler | Functional enrichment |
| org.Hs.eg.db | Human gene annotation |
| AnnotationDbi | Identifier mapping |
| enrichplot | Enrichment visualization |
| ggplot2 | Statistical visualization |
| pheatmap | Heatmap visualization |
| dplyr | Data manipulation |

MCPcounter version 1.1.0 and EPIC version 1.1.7 were
used in the original analytical environment.

---

## Installation and Configuration

### 1. Clone the Repository

```bash
git clone https://github.com/Amara555Osuji/Luminal_Breast_Cancer_ImmuneAndTME_Project.git

cd Luminal_Breast_Cancer_ImmuneAndTME_Project
```

### 2. Configure Software Environments

The `environments/` directory contains proposed Conda
environment specifications for sequencing workflows,
RNA-seq and immune analysis, and pathway enrichment.

Example environment creation commands:

```bash
conda env create -f environments/nextflow.yml

conda env create -f environments/rnaseq_analysis.yml

conda env create -f environments/pathway_analysis.yml
```


Some R packages may require installation from Bioconductor,
CRAN, or their original GitHub repositories if the
corresponding Conda packages are unavailable.


### 3. Obtain Reference Files

Create the reference directory:

```bash
mkdir -p references
```

Download the following reference resources from
[GENCODE](https://www.gencodegenes.org/human/release_50.html):

```text
references/
|-- GRCh38.primary_assembly.genome.fa.gz
`-- gencode.v50.primary_assembly.annotation.gtf.gz
```

The transcript-to-gene mapping is included in the
repository.

If a different reference annotation is used, regenerate
the transcript mapping to match that annotation.

### 4. Configure Sequencing Data

Raw sequencing data can be downloaded using the fetchngs
stage.

The expected FASTQ directory is:

```text
data/raw/fetchngs/fastq/
```

Review the RNA-seq samplesheet before running the pipeline:

```text
data/metadata/nfcore_samplesheet.csv
```

Ensure that the FASTQ paths match the downloaded files.

### 5. Configure Nextflow

The Nextflow configuration is located at:

```text
config/nextflow.config
```

The configuration supports local and HPC execution
profiles.

The HPC profile must be adapted to the user's scheduler,
allocation, storage configuration, and container runtime.

---

## Running the Pipeline

All commands should be executed from the repository root.

### Display Available Options

```bash
bash run_pipeline.sh --help
```



### Preview the Workflow

```bash
bash run_pipeline.sh \
    --stage full \
    --outdir reproduced_results \
    --dry-run
```

Dry-run mode displays the commands without executing
the scientific analyses.

### Download Sequencing Data

Activate the Nextflow environment:

```bash
conda activate nextflow_env
```

Then run:

```bash
bash run_pipeline.sh --stage fetch
```

### Standalone Quality Control

For local execution with FastQC already installed:

```bash
LOAD_EXPANSE_MODULES=false \
bash run_pipeline.sh --stage qc
```

The standalone QC stage runs FastQC. MultiQC aggregation
can be performed separately:

```bash
multiqc results/qc/fastqc \
    -o results/qc/multiqc
```

### RNA-seq Processing

```bash
bash run_pipeline.sh \
    --stage rnaseq \
    --profile hpc,singularity
```

This stage requires FASTQ files, the samplesheet,
reference files, Nextflow, and a supported container
runtime.

### Differential Expression and PCA

Activate the RNA-seq analysis environment:

```bash
conda activate rnaseq_analysis
```

Run:

```bash
bash run_pipeline.sh \
    --stage de \
    --quant-dir results/rnaseq/star_salmon \
    --outdir reproduced_results
```

### Immune Infiltration Analysis

```bash
bash run_pipeline.sh \
    --stage immune \
    --quant-dir results/rnaseq/star_salmon \
    --outdir reproduced_results
```

### Reproduce MCP-counter Statistics Using Archived Results

This example uses the existing immune abundance scores
without downloading sequencing data or repeating
deconvolution.

```bash
TEST_OUTDIR="$(mktemp -d)"

mkdir -p "$TEST_OUTDIR/immune_infiltration"

cp results/immune_infiltration/MCPcounter_immune_scores.csv \
    "$TEST_OUTDIR/immune_infiltration/"

bash run_pipeline.sh \
    --stage immune-statistics \
    --outdir "$TEST_OUTDIR"
```

### Pathway Enrichment

Activate the pathway analysis environment:

```bash
conda activate pathway_analysis
```

If differential expression results have already been
generated in `reproduced_results/`, run:

```bash
bash run_pipeline.sh \
    --stage pathway \
    --outdir reproduced_results
```

### Generate Final Pathway Figures

```bash
bash run_pipeline.sh \
    --stage figures \
    --outdir reproduced_results
```

### Execute All Downstream Analyses

After configuring the required R environments and
obtaining Salmon quantifications:

```bash
bash run_pipeline.sh \
    --stage all \
    --outdir reproduced_results
```

The controller supports the `RNASEQ_ENV` and
`PATHWAY_ENV` environment variables for activating
separate micromamba environments.

### Execute the Full Processing Workflow

```bash
bash run_pipeline.sh \
    --stage full \
    --outdir reproduced_results
```

This command requires the sequencing and analytical
software environments to be correctly configured.

Full execution of the refactored workflow has not yet
been independently validated.

### Run Individual Analytical Modules

Each R module can be executed separately.

For example:

```bash
Rscript scripts/immune_statistical_analysis.R --help
```

```bash
Rscript scripts/immune_statistical_analysis.R \
    --input results/immune_infiltration/MCPcounter_immune_scores.csv \
    --metadata data/metadata/analysis_samples.csv \
    --outdir reproduced_results
```

Using a separate output directory is recommended to
preserve the original research outputs.

Some controller stages expect intermediate input files
to exist in the selected output directory. Individual
R modules allow those inputs to be specified explicitly.

---

## HPC Execution

The original research workflow was executed on the
San Diego Supercomputer Center Expanse system through
ACCESS-CI.

The repository retains 14 individual Slurm submission
scripts, allowing researchers to execute analytical
tasks independently.

### HPC Configuration

Before submitting jobs, configure the appropriate
project allocation and software environment paths.

```bash
export HPC_ACCOUNT="YOUR_ALLOCATION"

export PROJECT_DIR="$PWD"

export RNASEQ_ENV="/path/to/rnaseq_analysis"

export PATHWAY_ENV="/path/to/pathway_analysis"

export NEXTFLOW_ENV="/path/to/nextflow_env"

export MICROMAMBA_EXE="/path/to/micromamba"

export NXF_CLUSTER_OPTIONS="--account=$HPC_ACCOUNT --constraint=lustre"

mkdir -p logs
```

Replace the example paths with valid paths on the
target HPC system.

The default Slurm partition, Lustre constraint, and
software module names reflect the original Expanse
environment and may require modification on other systems.


Example submission:

```bash
sbatch --account="$HPC_ACCOUNT" \
    scripts/hpc/run_deseq2.slurm
```

Example with custom analytical arguments:

```bash
sbatch --account="$HPC_ACCOUNT" \
    scripts/hpc/run_immune_statistics.slurm \
    --metadata data/metadata/analysis_samples.csv \
    --outdir reproduced_results
```

Jobs must be executed in the appropriate dependency order.

For example, transcript quantification must precede
differential expression and TPM preparation, and
deconvolution must precede immune statistical analysis.

The original resource allocations were preserved during
refactoring. The revised submission scripts have passed
syntax validation but have not been resubmitted to Expanse.

---

## Results

### 1. Sequencing Quality Control

Raw sequencing quality was evaluated using FastQC and
MultiQC.

Additional RNA-seq processing quality metrics were
generated by nf-core/rnaseq.

Archived quality control reports, when included in the
public repository, are available at:

- [Raw sequencing MultiQC report](results/qc/multiqc/multiqc_report.html)
- [RNA-seq MultiQC report](results/rnaseq/multiqc/star_salmon/multiqc_report.html)

These HTML reports can be downloaded and opened in a
web browser.

### 2. Principal Component Analysis

Initial PCA demonstrated substantial study-associated
variation.

The first two principal components explained 81.7%
of the variance before study correction.

| Component | Before correction | After correction |
|---|---:|---:|
| PC1 | 67.7% | 46.3% |
| PC2 | 14.0% | 26.0% |
| Combined | 81.7% | 72.3% |

#### Uncorrected PCA

![Uncorrected PCA](results/figures/DESeq2/DESeq2_PCA_uncorrected.png)

#### Study-Corrected PCA

![Study-corrected PCA](results/figures/DESeq2/DESeq2_PCA_batch_corrected.png)

Study correction reduced the dominant study-associated
separation.

However, the corrected PCA did not demonstrate clear
and complete separation between Luminal A and Luminal B.

### 3. Differential Gene Expression

| Metric | Number of genes |
|---|---:|
| Genes represented in DESeq2 results | 22,827 |
| Genes with valid adjusted p-values | 19,286 |
| Genes with missing adjusted p-values | 3,541 |
| Significant at FDR < 0.05 | 413 |
| Significant at FDR < 0.10 | 673 |

The 413 genes significant at FDR < 0.05 are included
within the 673 genes significant at FDR < 0.10.

#### Volcano Plot

![Differential expression volcano plot](results/figures/DESeq2/DESeq2_volcano_plot.png)

#### MA Plot

![DESeq2 MA plot](results/figures/DESeq2/DESeq2_MA_plot.png)

The results demonstrate subtype-associated transcriptional
differences after accounting for study membership.

Complete results:

[DESeq2 differential expression table](results/differential_expression/LuminalB_vs_LuminalA_DESeq2.csv)

### 4. MCP-counter Immune Infiltration

MCP-counter identified descriptive differences in immune
and stromal abundance scores.

| Population | Luminal A mean | Luminal B mean |
|---|---:|---:|
| T cells | 2.053 | 2.585 |
| CD8 T cells | 1.721 | 2.811 |
| Cytotoxic lymphocytes | 1.724 | 2.178 |
| NK cells | 0.924 | 0.887 |
| B lineage | 2.433 | 3.028 |
| Monocytic lineage | 4.636 | 4.325 |
| Myeloid dendritic cells | 2.206 | 1.844 |
| Neutrophils | 3.092 | 2.371 |
| Endothelial cells | 3.915 | 2.826 |
| Fibroblasts | 8.339 | 7.908 |

These values are population-specific abundance scores,
not percentages.

Luminal B exhibited higher mean scores for T cells,
CD8 T cells, cytotoxic lymphocytes, and B lineage.

Luminal A exhibited higher mean scores for several
myeloid and stromal populations.

#### MCP-counter Heatmap

![MCP-counter heatmap](results/figures/MCPcounter/MCPcounter_immune_heatmap.png)

#### Subtype Comparisons

![MCP-counter subtype comparisons](results/figures/MCPcounter/MCPcounter_subtype_boxplots.png)

#### Study-Stratified Comparisons

![MCP-counter study comparisons](results/figures/MCPcounter/MCPcounter_study_stratified.png)

Some populations, including T cells and CD8 T cells,
exhibited different subtype-associated directions across
the two studies.

### 5. EPIC Cell Fraction Estimation

EPIC provided complementary estimates of cellular
composition.

| Population | Luminal A mean (%) | Luminal B mean (%) |
|---|---:|---:|
| B cells | 0.465 | 0.878 |
| CD4 T cells | 7.754 | 6.332 |
| CD8 T cells | 1.407 | 2.177 |
| NK cells | 0.001 | 0.012 |
| Macrophages | 1.703 | 1.266 |
| Endothelial cells | 9.916 | 3.595 |
| Cancer-associated fibroblasts | 25.395 | 14.677 |
| Other cells | 53.359 | 71.064 |

Luminal A exhibited higher estimated endothelial and
cancer-associated fibroblast fractions.

Luminal B exhibited higher estimated CD8 T-cell and
B-cell fractions.

#### EPIC Heatmap

![EPIC cell fraction heatmap](results/figures/EPIC/EPIC_cell_fraction_heatmap.png)

#### EPIC Subtype Comparisons

![EPIC subtype comparisons](results/figures/EPIC/EPIC_subtype_boxplots.png)

#### Study-Stratified EPIC Comparisons

![EPIC study comparisons](results/figures/EPIC/EPIC_study_stratified.png)

### 6. Immune Infiltration Statistical Testing

Neither MCP-counter nor EPIC identified statistically
significant subtype-associated differences after
multiple testing correction.

| Method | Populations tested | Significant at FDR < 0.05 |
|---|---:|---:|
| MCP-counter | 10 | 0 |
| EPIC | 8 | 0 |

The smallest observed MCP-counter permutation p-value
was 0.1667.

With only 12 possible study-stratified assignments,
the exact two-sided permutation procedure has a
minimum attainable p-value of 2/12, or approximately
0.1667, for the symmetric test used here.

Consequently, the study design cannot achieve a
conventional significance threshold of 0.05 using
this permutation procedure.

The absence of statistically significant results
therefore does not establish equivalence between
the subtypes or demonstrate an absence of biological
differences.

Complete statistical results:

- [MCP-counter statistical comparisons](results/immune_infiltration/statistics/MCPcounter_statistical_comparison.csv)
- [EPIC statistical comparisons](results/immune_infiltration/EPIC/statistics/EPIC_statistical_comparison.csv)

### 7. Cross-Method Comparison

| Population | MCP-counter direction | EPIC direction |
|---|---|---|
| CD8 T cells | Higher in Luminal B | Higher in Luminal B |
| B lineage / B cells | Higher in Luminal B | Higher in Luminal B |
| Endothelial cells | Higher in Luminal A | Higher in Luminal A |
| Fibroblasts / CAFs | Higher in Luminal A | Higher in Luminal A |
| Monocytic lineage / macrophages | Higher in Luminal A | Higher in Luminal A |
| NK cells | Higher in Luminal A | Higher in Luminal B |

Several broadly comparable populations demonstrated
consistent descriptive directions across the two
methods.

However, MCP-counter and EPIC use different reference
signatures and produce different types of estimates.

Monocytic lineage and macrophages, as well as fibroblasts
and cancer-associated fibroblasts, are related but not
identical population definitions.

Agreement between the methods provides complementary
computational evidence, not independent experimental
validation.

### 8. Hallmark Gene Set Enrichment

Hallmark GSEA identified 28 significantly enriched
pathways among 50 evaluated gene sets.

| Metric | Number |
|---|---:|
| Ranked gene symbols | 19,338 |
| Hallmark gene sets evaluated | 50 |
| Significant pathways | 28 |
| Enriched toward Luminal A | 13 |
| Enriched toward Luminal B | 15 |

Luminal B demonstrated enrichment of proliferation-related
programs, including E2F targets, MYC targets, and the
G2M checkpoint.

Luminal A demonstrated enrichment of epithelial-mesenchymal
transition and several inflammatory-associated programs.

#### Top Hallmark Pathways

![Hallmark GSEA results](results/figures/Pathway_Enrichment/Hallmark_GSEA_top20.png)

#### Selected Immune-Associated Hallmark Pathways

| Pathway | NES | Adjusted p-value | Direction |
|---|---:|---:|---|
| TNFA signaling via NFKB | -2.293 | 6.36e-12 | Luminal A |
| Inflammatory response | -1.784 | 1.32e-05 | Luminal A |
| IL2 STAT5 signaling | -1.614 | 7.84e-04 | Luminal A |
| Complement | -1.447 | 0.0117 | Luminal A |
| Interferon alpha response | 1.851 | 8.37e-05 | Luminal B |
| Interferon gamma response | 1.572 | 4.16e-04 | Luminal B |
| IL6 JAK STAT3 signaling | -1.371 | 0.0678 | Not significant |
| Allograft rejection | 0.982 | 0.6027 | Not significant |

![Immune-associated Hallmark pathways](results/figures/Pathway_Enrichment/Hallmark_immune_pathways.png)

#### Representative Enrichment Curves

**TNFA signaling via NFKB**

![TNFA NFKB enrichment](results/figures/Pathway_Enrichment/HALLMARK_TNFA_SIGNALING_VIA_NFKB_enrichment.png)

**Interferon gamma response**

![Interferon gamma enrichment](results/figures/Pathway_Enrichment/HALLMARK_INTERFERON_GAMMA_RESPONSE_enrichment.png)

Pathway enrichment reflects coordinated transcriptional
patterns and does not directly establish cellular
abundance or experimentally confirmed pathway activity.

Complete results:

[Hallmark GSEA results](results/pathway_enrichment/hallmark/Hallmark_GSEA_results.csv)

### 9. Gene Ontology Biological Process Enrichment

GO enrichment identified 18 significant biological
process terms.

Representative enriched processes included:

| Biological process | Adjusted p-value |
|---|---:|
| Vascular process in circulatory system | 0.00293 |
| Vascular transport | 0.01834 |
| Transport across blood-brain barrier | 0.01834 |
| Mesenchyme development | 0.02720 |
| Cell junction assembly | 0.02796 |
| Sprouting angiogenesis | 0.03841 |
| Extracellular matrix organization | 0.04467 |

![GO biological process enrichment](results/figures/Pathway_Enrichment/GO_BP_dotplot.png)

The enriched terms suggest that transcriptional
differences involve vascular, extracellular matrix,
and tissue organization processes.

Because the GO analysis combined genes from both
directions of differential expression, these terms
cannot be assigned directly to one breast cancer
subtype.

Enrichment of a blood-brain barrier-related term
does not establish the presence of brain metastasis.

Complete results:

[GO biological process enrichment results](results/pathway_enrichment/go/GO_BP_enrichment_results.csv)

---

## Integrated Biological Interpretation

The combined analytical results suggest that Luminal A
and Luminal B breast cancers may differ in both
microenvironment-associated cellular representation
and transcriptional activities.

Luminal A exhibited higher mean estimated stromal representation, including endothelial cells and fibroblast-associated populations, together with enrichment of inflammatory, complement-associated, and epithelial–mesenchymal transition-associated transcriptional programs.

Luminal B exhibited higher estimated CD8 T-cell and
B-cell representation, together with enrichment of
interferon-associated and proliferation-related
transcriptional programs.

These observations indicate that immune-associated
differences cannot be adequately summarized by
classifying one subtype as uniformly more immune
infiltrated than the other. 


---

## Limitations

### Small Sample Size

The analysis included only six samples, with three
samples representing each breast cancer subtype. This limits statistical power and generalizability.

### Study Heterogeneity

The samples originated from two independent studies. Although study membership was incorporated into
statistical models, residual differences in sample
collection, sequencing preparation, and clinical
characteristics may remain.

### Limited Permutation Resolution

Only 12 study-stratified subtype assignments were
possible. The exact two-sided permutation procedure therefore
could not attain a p-value below 0.05.


---

## Conclusion

This project investigated immune infiltration and
transcriptional differences between Luminal A and
Luminal B breast cancer using bulk RNA sequencing. The findings showed distinct molecular and immune-associated transcriptional profiles between the analyzed subtypes. Luminal B exhibited enrichment of proliferation-associated and interferon-responsive transcriptional programs, alongside higher mean estimated CD8 T cell and B cell representation. Luminal A exhibited enrichment of inflammatory, complement-associated, and epithelial–mesenchymal transition-associated signatures, alongside higher mean fibroblast, endothelial cell, and selected myeloid population estimates.

Although directional agreement between MCP-counter and EPIC supported several descriptive cellular patterns, none of the immune or stromal cellular population comparisons reached statistical significance. The study also did not establish definitive differences in immune infiltration between the molecular subtypes. Nevertheless, the findings suggest that immune-associated differences in luminal breast cancer may involve transcriptional regulation and broader tumor microenvironment characteristics rather than cellular abundance alone.


The findings support further investigation of
subtype-associated tumor microenvironment differences
using larger, clinically characterized cohorts.

The project also demonstrates the integration of
established bioinformatics pipelines with modular
scientific programming, statistical validation,
and HPC-based computational analysis.

---

## Future Directions

Future investigations could:

- Expand the sample size using larger breast cancer cohorts.
- Include additional independent validation datasets.
- Incorporate clinical and molecular covariates.
- Investigate relationships between immune infiltration
  and treatment response.
- Compare additional immune deconvolution methods.
- Validate cellular estimates using single-cell or
  spatial transcriptomic data.
- Evaluate associations with patient survival.

---


### Public Data Resources

- [Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/)
- [Sequence Read Archive](https://www.ncbi.nlm.nih.gov/sra)
- [European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/home)
- [GENCODE Human Release 50](https://www.gencodegenes.org/human/release_50.html)

Sample accession information and selected analytical
results are included in this repository.

Raw sequencing data and large intermediate files
must be obtained or regenerated separately.

---

## References


### Original RNA Sequencing Datasets

- National Center for Biotechnology Information (NCBI).
  Gene Expression Omnibus (GEO). Series GSE267444.
  BioProject PRJNA1111516.
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267444

- National Center for Biotechnology Information (NCBI).
  Gene Expression Omnibus (GEO). Series GSE345865.
  BioProject PRJNA1522262.
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE345865

### Breast Cancer and Tumor Microenvironment

1. Perou CM, et al. Molecular portraits of human breast
   tumours. Nature. 2000;406:747-752.
   https://doi.org/10.1038/35021093

2. Sørlie T, et al. Gene expression patterns of breast
   carcinomas distinguish tumor subclasses with clinical
   implications. Proceedings of the National Academy of
   Sciences. 2001;98:10869-10874.
   https://doi.org/10.1073/pnas.191367098

3. Hanahan D. Hallmarks of Cancer: New Dimensions.
   Cancer Discovery. 2022;12:31-46.
   https://doi.org/10.1158/2159-8290.CD-21-1059

### Computational Pipelines and RNA Sequencing

4. Di Tommaso P, et al. Nextflow enables reproducible
   computational workflows. Nature Biotechnology.
   2017;35:316-319.
   https://doi.org/10.1038/nbt.3820

5. Ewels PA, et al. The nf-core framework for
   community-curated bioinformatics pipelines.
   Nature Biotechnology. 2020;38:276-278.
   https://doi.org/10.1038/s41587-020-0439-x

6. Ewels P, Magnusson M, Lundin S, Käller M.
   MultiQC: summarize analysis results for multiple
   tools and samples in a single report.
   Bioinformatics. 2016;32:3047-3048.
   https://doi.org/10.1093/bioinformatics/btw354

7. Dobin A, et al. STAR: ultrafast universal RNA-seq
   aligner. Bioinformatics. 2013;29:15-21.
   https://doi.org/10.1093/bioinformatics/bts635

8. Patro R, Duggal G, Love MI, Irizarry RA,
   Kingsford C. Salmon provides fast and bias-aware
   quantification of transcript expression.
   Nature Methods. 2017;14:417-419.
   https://doi.org/10.1038/nmeth.4197

9. Soneson C, Love MI, Robinson MD. Differential
   analyses for RNA-seq: transcript-level estimates
   improve gene-level inferences.
   F1000Research. 2015;4:1521.
   https://doi.org/10.12688/f1000research.7563.2

### Differential Expression and Statistical Analysis

10. Love MI, Huber W, Anders S. Moderated estimation
    of fold change and dispersion for RNA-seq data
    with DESeq2. Genome Biology. 2014;15:550.
    https://doi.org/10.1186/s13059-014-0550-8

11. Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior
    distributions for sequence count data: removing
    the noise and preserving large differences.
    Bioinformatics. 2019;35:2084-2092.
    https://doi.org/10.1093/bioinformatics/bty895

12. Ritchie ME, et al. limma powers differential
    expression analyses for RNA-sequencing and
    microarray studies. Nucleic Acids Research.
    2015;43:e47.
    https://doi.org/10.1093/nar/gkv007

13. Benjamini Y, Hochberg Y. Controlling the false
    discovery rate: a practical and powerful approach
    to multiple testing. Journal of the Royal
    Statistical Society: Series B. 1995;57:289-300.
    https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

### Immune Deconvolution

14. Becht E, et al. Estimating the population
    abundance of tissue-infiltrating immune and
    stromal cell populations using gene expression.
    Genome Biology. 2016;17:218.
    https://doi.org/10.1186/s13059-016-1070-5

15. Racle J, de Jonge K, Baumgaertner P, Speiser DE,
    Gfeller D. Simultaneous enumeration of cancer
    and immune cell types from bulk tumor gene
    expression data. eLife. 2017;6:e26476.
    https://doi.org/10.7554/eLife.26476

### Functional Enrichment

16. Subramanian A, et al. Gene set enrichment
    analysis: a knowledge-based approach for
    interpreting genome-wide expression profiles.
    Proceedings of the National Academy of Sciences.
    2005;102:15545-15550.
    https://doi.org/10.1073/pnas.0506580102

17. Liberzon A, et al. The Molecular Signatures
    Database Hallmark Gene Set Collection.
    Cell Systems. 2015;1:417-425.
    https://doi.org/10.1016/j.cels.2015.12.004

18. Korotkevich G, et al. Fast gene set enrichment
    analysis. bioRxiv. 2021.
    https://doi.org/10.1101/060012

19. Wu T, et al. clusterProfiler 4.0: A universal
    enrichment tool for interpreting omics data.
    The Innovation. 2021;2:100141.
    https://doi.org/10.1016/j.xinn.2021.100141

### Software Documentation

- [nf-core/fetchngs](https://nf-co.re/fetchngs/1.13.0/)
- [nf-core/rnaseq](https://nf-co.re/rnaseq/3.26.0/)
- [Nextflow](https://www.nextflow.io/)
- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [MultiQC](https://multiqc.info/)
- [MCP-counter](https://github.com/ebecht/MCPcounter)
- [EPIC](https://github.com/GfellerLab/EPIC)
- [Bioconductor](https://bioconductor.org/)
- [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/)
- [GENCODE](https://www.gencodegenes.org/)
- [ACCESS-CI](https://access-ci.org/)
- [SDSC Expanse](https://www.sdsc.edu/systems/expanse/)

---

## Acknowledgments

This project was completed as part of academic
bioinformatics coursework at Georgetown University.

The author acknowledges the investigators who made
their sequencing data publicly available through
NCBI GEO and SRA, the developers of the open-source
bioinformatics software used in this investigation,
and the computational resources provided through
ACCESS-CI and SDSC Expanse.

---

## Author

**Amarachukwu Iyke-Osuji**

Georgetown University

Research interests: Bioinformatics, computational
biology, genomics, and cancer biology.

GitHub: [Amara555Osuji](https://github.com/Amara555Osuji)
