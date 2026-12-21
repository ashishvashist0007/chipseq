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
  factor1_bam = file.path(project_dir, "data/factor1-chipseq.hg38.bam"),
  factor2_bam = file.path(project_dir, "data/factor2-chipseq.hg38.bam"),
  # Optional: used when viewing tracks in IGV, not required for these figures.
  input_bam   = file.path(project_dir, "data/input.hg38.bam"),
  factor1_peak = file.path(project_dir, "results/task2/peaks/factor1_peaks.narrowPeak"),
  factor2_peak = file.path(project_dir, "results/task2/peaks/factor2_peaks.narrowPeak")
)

out_fig <- file.path(project_dir, "results/task2/figures")
out_tab <- file.path(project_dir, "results/task2/tables")
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

required_file_names <- c(
  "factor1_bam", "factor2_bam", "factor1_peak", "factor2_peak"
)
required_paths <- unlist(files[required_file_names])
missing_paths <- required_paths[!file.exists(required_paths)]

if (length(missing_paths) > 0) {
  stop(
    "Required input files are missing:\n",
    paste(missing_paths, collapse = "\n"),
    "\nCheck the paths in section 1 and run the script from your project directory."
  )
}

if (!file.exists(files$input_bam)) {
  message(
    "Optional input BAM not found: ", files$input_bam,
    "\nThis script does not require the input BAM for the listed figures."
  )
}

# ----------------------- 2. Install/load packages --------------------

cran_pkgs <- c("ggplot2", "dplyr", "readr", "tidyr", "scales")
bioc_pkgs <- c(
  "GenomicRanges", "GenomicAlignments", "Rsamtools", "SummarizedExperiment",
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

# R 4.6.1 may display a harmless warning if a package was built under
# R 4.6.2. Your ChIPseeker and hg38 annotation packages have loaded
# successfully, so this script suppresses that build-version warning.
suppressWarnings(suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(scales)
  library(GenomicRanges)
  library(IRanges)
  library(GenomicAlignments)
  library(SummarizedExperiment)
  library(Rsamtools)
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(GenomeInfoDb)
}))

theme_set(theme_bw(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold"),
                  legend.position = "bottom"))

# ------------------------- 3. Read narrowPeak ------------------------

read_narrowpeak <- function(path, sample_name) {
  x <- read_tsv(
    path, col_names = FALSE, comment = "#",
    show_col_types = FALSE, progress = FALSE
  )
  if (ncol(x) < 10) {
    stop("Expected a 10-column MACS narrowPeak file: ", path)
  }
  x <- x[, 1:10]
  colnames(x) <- c(
    "chrom", "start", "end", "name", "score",
    "strand", "signalValue", "pValue", "qValue", "peak"
  )

  x <- x %>%
    dplyr::mutate(
      chrom = as.character(chrom),
      start = as.integer(start),
      end = as.integer(end),
      width = end - start,
      sample = sample_name,
      signalValue = suppressWarnings(as.numeric(signalValue)),
      pValue = suppressWarnings(as.numeric(pValue)),
      qValue = suppressWarnings(as.numeric(qValue))
    ) %>%
    dplyr::filter(!is.na(start), !is.na(end), end > start)

  # MACS narrowPeak qValue and pValue columns are already -log10 values.
  x
}

peak1 <- read_narrowpeak(files$factor1_peak, "Factor 1")
peak2 <- read_narrowpeak(files$factor2_peak, "Factor 2")
peak_df <- bind_rows(peak1, peak2)

if (nrow(peak_df) == 0) stop("No valid peaks found in the narrowPeak files.")

write_tsv(peak_df, file.path(out_tab, "combined_peak_metrics.tsv"))

# Convert narrowPeak 0-based starts to GRanges 1-based coordinates.
to_granges <- function(x) {
  GRanges(
    seqnames = x$chrom,
    ranges = IRanges(start = x$start + 1L, end = x$end),
    peak_name = x$name,
    signalValue = x$signalValue,
    qValue = x$qValue
  )
}
gr1 <- to_granges(peak1)
gr2 <- to_granges(peak2)

# ----------------------- 4. Peak count summary ------------------------

peak_counts <- peak_df %>%
  dplyr::count(sample, name = "number_of_peaks")
write_csv(peak_counts, file.path(out_tab, "peak_counts.csv"))

p_count <- ggplot(peak_counts, aes(sample, number_of_peaks)) +
  geom_col(width = 0.65, fill = "steelblue") +
  geom_text(aes(label = comma(number_of_peaks)), vjust = -0.4) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Number of MACS3-called peaks",
       x = NULL, y = "Number of peaks")
ggsave(file.path(out_fig, "01_peak_counts.png"), p_count,
       width = 7, height = 5, dpi = 300)

# ------------------ 5. Chromosome-wise peak distribution -------------

chrom_counts <- peak_df %>%
  dplyr::mutate(chrom = factor(chrom, levels = unique(c(
    paste0("chr", 1:22), "chrX", "chrY", "chrM",
    sort(setdiff(unique(chrom), c(paste0("chr", 1:22), "chrX", "chrY", "chrM")))
  )))) %>%
  dplyr::count(sample, chrom, name = "number_of_peaks")

write_tsv(chrom_counts, file.path(out_tab, "chromosome_peak_counts.tsv"))

p_chrom <- ggplot(chrom_counts,
                  aes(x = chrom, y = number_of_peaks, fill = sample)) +
  geom_col(position = "dodge") +
  scale_y_continuous(labels = comma) +
  labs(title = "Chromosome-wise distribution of ChIP-seq peaks",
       x = "Chromosome", y = "Number of peaks", fill = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_fig, "02_chromosome_peak_distribution.png"),
       p_chrom, width = 11, height = 6, dpi = 300)

# ------------------------- 6. Peak widths -----------------------------

p_width <- ggplot(peak_df, aes(x = width, fill = sample, colour = sample)) +
  geom_density(alpha = 0.18, linewidth = 0.7, na.rm = TRUE) +
  scale_x_continuous(labels = comma) +
  labs(title = "Distribution of ChIP-seq peak widths",
       x = "Peak width (bp)", y = "Density", fill = NULL, colour = NULL)
ggsave(file.path(out_fig, "03_peak_width_distribution.png"),
       p_width, width = 8, height = 5, dpi = 300)

# Also save descriptive statistics for widths.
width_stats <- peak_df %>%
  dplyr::group_by(sample) %>%
  dplyr::summarise(
    n_peaks = n(),
    mean_width = mean(width, na.rm = TRUE),
    median_width = median(width, na.rm = TRUE),
    min_width = min(width, na.rm = TRUE),
    max_width = max(width, na.rm = TRUE),
    .groups = "drop"
  )
write_csv(width_stats, file.path(out_tab, "peak_width_statistics.csv"))

# ------------------ 7. Fold-enrichment and q-value -------------------
# In MACS narrowPeak: signalValue is the signal/enrichment value;
# qValue is -log10(q-value), not the raw q-value.

p_signal <- ggplot(peak_df, aes(x = signalValue, fill = sample)) +
  geom_density(alpha = 0.35, na.rm = TRUE) +
  labs(title = "MACS3 peak signal-value distribution",
       x = "MACS3 signalValue", y = "Density", fill = NULL)
ggsave(file.path(out_fig, "04_signal_value_distribution.png"),
       p_signal, width = 8, height = 5, dpi = 300)

p_q <- ggplot(peak_df, aes(x = qValue, fill = sample)) +
  geom_density(alpha = 0.35, na.rm = TRUE) +
  labs(title = "MACS3 peak significance distribution",
       x = expression(-log[10](q-value)), y = "Density", fill = NULL)
ggsave(file.path(out_fig, "05_qvalue_distribution.png"),
       p_q, width = 8, height = 5, dpi = 300)

# -------------------- 8. Genomic annotation + TSS --------------------

txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

message("Annotating Factor 1 peaks...")
anno1 <- annotatePeak(
  gr1, TxDb = txdb, tssRegion = c(-3000, 3000),
  annoDb = "org.Hs.eg.db", verbose = FALSE
)
message("Annotating Factor 2 peaks...")
anno2 <- annotatePeak(
  gr2, TxDb = txdb, tssRegion = c(-3000, 3000),
  annoDb = "org.Hs.eg.db", verbose = FALSE
)

anno_df <- bind_rows(
  as.data.frame(anno1) %>% dplyr::mutate(sample = "Factor 1"),
  as.data.frame(anno2) %>% dplyr::mutate(sample = "Factor 2")
)
write_tsv(as_tibble(anno_df), file.path(out_tab, "peak_genomic_annotation.tsv"))

annotation_counts <- anno_df %>%
  dplyr::mutate(annotation_group = sub(" .*", "", as.character(annotation))) %>%
  dplyr::count(sample, annotation_group, name = "number_of_peaks") %>%
  dplyr::group_by(sample) %>%
  dplyr::mutate(percent = 100 * number_of_peaks / sum(number_of_peaks)) %>%
  dplyr::ungroup()
write_tsv(annotation_counts,
          file.path(out_tab, "genomic_annotation_summary.tsv"))

p_anno <- ggplot(annotation_counts,
                 aes(x = reorder(annotation_group, percent),
                     y = percent, fill = sample)) +
  geom_col(position = "dodge") +
  coord_flip() +
  labs(title = "Genomic annotation of ChIP-seq peaks",
       x = "Genomic feature", y = "Peaks (%)", fill = NULL)
ggsave(file.path(out_fig, "06_genomic_annotation.png"),
       p_anno, width = 9, height = 6, dpi = 300)

# TSS distance distribution (annotatePeak reports distanceToTSS in bp).
tss_df <- anno_df %>%
  dplyr::filter(!is.na(distanceToTSS)) %>%
  dplyr::mutate(distance_kb = distanceToTSS / 1000)

p_tss <- ggplot(tss_df, aes(x = distance_kb, colour = sample, fill = sample)) +
  geom_density(alpha = 0.15, linewidth = 0.7) +
  coord_cartesian(xlim = c(-50, 50)) +
  labs(title = "Peak distance from the nearest transcription start site",
       x = "Distance to TSS (kb; shown from -50 to +50 kb)",
       y = "Density", fill = NULL, colour = NULL)
ggsave(file.path(out_fig, "07_tss_distance_distribution.png"),
       p_tss, width = 8, height = 5, dpi = 300)

# ------------------------- 9. Cross-factor overlap -------------------
# This is NOT a replicate reproducibility test unless Factor 1 and
# Factor 2 are confirmed biological replicates of the same TF.

hits12 <- findOverlaps(gr1, gr2, ignore.strand = TRUE)
n_shared1 <- length(unique(queryHits(hits12)))
n_shared2 <- length(unique(subjectHits(hits12)))
overlap_summary <- tibble(
  category = c("Factor 1 peaks overlapping Factor 2",
               "Factor 1 peaks not overlapping Factor 2",
               "Factor 2 peaks overlapping Factor 1",
               "Factor 2 peaks not overlapping Factor 1"),
  number_of_peaks = c(
    n_shared1, length(gr1) - n_shared1,
    n_shared2, length(gr2) - n_shared2
  )
)
write_csv(overlap_summary, file.path(out_tab, "cross_factor_peak_overlap.csv"))

overlap_plot_df <- tibble(
  sample = c("Factor 1", "Factor 1", "Factor 2", "Factor 2"),
  overlap_status = c("Overlapping", "Not overlapping",
                     "Overlapping", "Not overlapping"),
  number_of_peaks = c(n_shared1, length(gr1) - n_shared1,
                      n_shared2, length(gr2) - n_shared2)
)

p_overlap <- ggplot(overlap_plot_df,
                    aes(x = sample, y = number_of_peaks, fill = overlap_status)) +
  geom_col() +
  scale_y_continuous(labels = comma) +
  labs(title = "Overlap of peak regions between Factor 1 and Factor 2",
       subtitle = "Cross-factor comparison; not biological replicate reproducibility",
       x = NULL, y = "Number of peaks", fill = NULL)
ggsave(file.path(out_fig, "08_cross_factor_peak_overlap.png"),
       p_overlap, width = 8, height = 5, dpi = 300)

# -------------------------- 10. FRiP scores --------------------------
# FRiP = mapped reads/fragments overlapping called peaks / total mapped
# reads/fragments. Reads are counted at the alignment level for
# single-end data and as fragments for paired-end data.

get_frip <- function(bam, peak_gr, sample_name) {
  message("Calculating FRiP for ", sample_name, "...")
  if (!file.exists(paste0(bam, ".bai")) &&
      !file.exists(sub("\\.bam$", ".bai", bam))) {
    message("Index not found for ", bam, "; attempting to create BAM index...")
    indexBam(bam)
  }

  paired_records <- countBam(
    bam,
    param = ScanBamParam(flag = scanBamFlag(
      isPaired = TRUE,
      isUnmappedQuery = FALSE,
      isSecondaryAlignment = FALSE,
      isSupplementaryAlignment = FALSE
    ))
  )$records
  is_paired <- paired_records > 0

  # Merge overlapping/adjacent peak intervals so a read or fragment
  # cannot be counted more than once because two peaks overlap.
  peak_union <- reduce(peak_gr, ignore.strand = TRUE)

  bam_file <- BamFile(bam, yieldSize = 1000000)
  se <- summarizeOverlaps(
    features = peak_union,
    reads = bam_file,
    mode = "Union",
    singleEnd = !is_paired,
    fragments = is_paired,
    ignore.strand = TRUE,
    inter.feature = FALSE
  )
  reads_in_peaks <- sum(assay(se), na.rm = TRUE)

  if (is_paired) {
    # Count mapped first mates: one record per mapped read pair/fragment.
    denominator <- countBam(
      bam,
      param = ScanBamParam(flag = scanBamFlag(
        isPaired = TRUE,
        isFirstMateRead = TRUE,
        isUnmappedQuery = FALSE,
        isSecondaryAlignment = FALSE,
        isSupplementaryAlignment = FALSE
      ))
    )$records
  } else {
    denominator <- countBam(
      bam,
      param = ScanBamParam(flag = scanBamFlag(
        isUnmappedQuery = FALSE,
        isSecondaryAlignment = FALSE,
        isSupplementaryAlignment = FALSE
      ))
    )$records
  }
  tibble(
    sample = sample_name,
    paired_end = is_paired,
    reads_or_fragments_in_peaks = as.numeric(reads_in_peaks),
    total_mapped_reads_or_fragments = as.numeric(denominator),
    FRiP = ifelse(denominator > 0, reads_in_peaks / denominator, NA_real_)
  )
}

frip_df <- bind_rows(
  get_frip(files$factor1_bam, gr1, "Factor 1"),
  get_frip(files$factor2_bam, gr2, "Factor 2")
)
write_csv(frip_df, file.path(out_tab, "frip_scores.csv"))

p_frip <- ggplot(frip_df, aes(x = sample, y = FRiP)) +
  geom_col(width = 0.6, fill = "darkseagreen4") +
  geom_text(aes(label = percent(FRiP, accuracy = 0.1)), vjust = -0.4) +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Fraction of mapped reads/fragments in peaks (FRiP)",
       x = NULL, y = "FRiP")
ggsave(file.path(out_fig, "09_frip_comparison.png"),
       p_frip, width = 7, height = 5, dpi = 300)

# ------------------- 11. IGV representative regions ------------------
# Export the 20 strongest peaks per sample by MACS3 signalValue.
# Load these BED files in IGV alongside BAM, input BAM, and gene tracks.
for (nm in c("Factor 1", "Factor 2")) {
  top <- peak_df %>%
    dplyr::filter(sample == nm) %>%
    dplyr::arrange(desc(signalValue)) %>%
    dplyr::slice_head(n = 20) %>%
    dplyr::transmute(chrom, start, end, name, signalValue, qValue)
  write_tsv(
    top,
    file.path(out_tab, paste0(gsub(" ", "", nm), "_top20_IGV_regions.bed")),
    col_names = FALSE
  )
}
# Also export a labelled table with column names.
top_regions <- peak_df %>%
  dplyr::group_by(sample) %>%
  dplyr::arrange(desc(signalValue), .by_group = TRUE) %>%
  dplyr::slice_head(n = 20) %>%
  dplyr::ungroup() %>%
  dplyr::select(sample, chrom, start, end, name, signalValue, qValue)
write_tsv(top_regions, file.path(out_tab, "top20_IGV_regions.tsv"))

# ----------------------- 12. Combined summary ------------------------

summary_df <- peak_df %>%
  dplyr::group_by(sample) %>%
  dplyr::summarise(
    peak_count = n(),
    median_width_bp = median(width, na.rm = TRUE),
    median_signalValue = median(signalValue, na.rm = TRUE),
    median_minus_log10_qvalue = median(qValue, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(frip_df %>% dplyr::select(sample, FRiP), by = "sample")

write_csv(summary_df, file.path(out_tab, "task2_summary.csv"))

message("\nTASK 2 FIGURE GENERATION COMPLETE")
message("Figures: ", out_fig)
message("Tables:  ", out_tab)
message("FRiP denominator: mapped reads for single-end data or mapped first-mate records for paired-end data.")
message("Input BAM is optional for these plots; use it in IGV as the control track if available.")
message("Factor 1 vs Factor 2 overlap is cross-factor overlap, not replicate reproducibility.")
