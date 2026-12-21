#!/usr/bin/env Rscript

# ============================================================
# TASK 2: ChIP-seq peak characterisation and figure generation
# Genome: hg38
#
# Inputs (relative to project directory):
#   data/factor1-chipseq.hg38.bam
#   data/factor2-chipseq.hg38.bam
#   data/input.hg38.bam
#   results/task2/peaks/factor1_peaks.narrowPeak
#   results/task2/peaks/factor2_peaks.narrowPeak
#
# Outputs:
#   results/task2/figures/*.png
#   results/task2/tables/*.tsv and *.csv
#
# IMPORTANT:
# Factor 1 and Factor 2 are treated as two different ChIP samples/
# factors, NOT biological replicates. Their overlap is therefore
# reported as cross-sample peak overlap, not replicate reproducibility.
# ============================================================

options(stringsAsFactors = FALSE)
set.seed(123)

# ---------------------------- 1. Settings ----------------------------

project_dir <- getwd()

files <- list(
  factor1_bam = file.path(project_dir, "~/Desktop/task combined /task2/factor1-chipseq.hg38.bam"),
  factor2_bam = file.path(project_dir, "~/Desktop/task combined /task2/factor2-chipseq.hg38.bam"),
  input_bam   = file.path(project_dir, "~/Desktop/task combined /task2/input.hg38.bam"),
  factor1_peak = file.path(project_dir, "~/Desktop/task combined /task2/results/peaks/factor1_peaks.narrowPeak"),
  factor2_peak = file.path(project_dir, "~/Desktop/task combined /task2/results/peaks/factor2_peaks.narrowPeak")
)

out_fig <- file.path(project_dir, "~/Desktop/task combined /task2/results/peaks/figures")
out_tab <- file.path(project_dir, "~/Desktop/task combined /task2/results/peaks/tables")
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

missing_files <- names(files)[!file.exists(unlist(files))]
if (length(missing_files) > 0) {
  stop(
    "These expected files are missing:\n",
    paste0(names(files)[missing_files %in% names(files)], ": ",
           unlist(files)[missing_files], collapse = "\n"),
    "\nRun this script from the project directory and check the paths in section 1."
  )
}

# ----------------------- 2. Install/load packages --------------------

cran_pkgs <- c("ggplot2", "dplyr", "readr", "tidyr", "scales")
bioc_pkgs <- c(
  "GenomicRanges", "GenomicAlignments", "Rsamtools",
  "rtracklayer", "ChIPseeker", "TxDb.Hsapiens.UCSC.hg38.knownGene",
  "org.Hs.eg.db", "GenomeInfoDb", "BiocGenerics"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(scales)
  library(GenomicRanges)
  library(GenomicAlignments)
  library(Rsamtools)
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(GenomeInfoDb)
})

theme_set(theme_bw(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold"),
                  legend.position = "bottom"))
