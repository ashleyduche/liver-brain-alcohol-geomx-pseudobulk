suppressPackageStartupMessages({
  library(edgeR)
  library(DESeq2)
  library(ComplexHeatmap)
  library(readxl)
  library(yaml)
  library(tidyverse)   # loaded last so dplyr verbs are not masked by Bioconductor
})

set.seed(1)

cfg <- read_yaml("config.yml")

# Create the output folders
for (d in c("processed", "qc", "pseudobulk_counts", "dge_tables", "deg_lists", "comparison", "deseq2_check")) {
  dir.create(file.path(cfg$paths$results_dir, d), recursive = TRUE, showWarnings = FALSE)
}
