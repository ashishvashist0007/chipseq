# ============================================================
# TASK 1: GENOME-WIDE ChIP-seq COVERAGE VISUALISATION (faster)
# karyoploteR + BigWig CPM tracks, genome build hg38
#
# Same outputs as before:
#   figures/task1/factor1_karyoplot.png
#   figures/task1/factor2_karyoplot.png
#   figures/task1/factor_comparison_karyoplot.png
#   figures/task1/coverage_signal_summary.csv
#
# Why the original was slow: import(..., format = "BigWig") turned
# every bigWig interval into a GRanges row (tens of millions per file),
# and the files were then read again for each plot.
# This version reads each file once as run-length coverage and uses
# that for the shared Y-axis maximum and the summary table.
# ============================================================

suppressPackageStartupMessages({
  library(karyoploteR)
  library(rtracklayer)
  library(S4Vectors)
})

# ------------------------------------------------------------
# 1. Input and output
# ------------------------------------------------------------

factor1_bw <- "~/Desktop/task combined /script/results/task1/factor1-chipseq.hg38_CPM.bw"
factor2_bw <- "~/Desktop/task combined /script/results/task1/factor2-chipseq.hg38_CPM.bw"
output_dir <- "figures/task1"
standard_chr <- paste0("chr", c(1:22, "X", "Y"))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(factor1_bw)) stop("Factor 1 BigWig file not found: ", factor1_bw)
if (!file.exists(factor2_bw)) stop("Factor 2 BigWig file not found: ", factor2_bw)

started <- Sys.time()
log_step <- function(msg) cat(format(Sys.time(), "%H:%M:%S"), msg, "\n")

# ------------------------------------------------------------
# 2. Read each BigWig once as run-length coverage
# ------------------------------------------------------------

read_coverage <- function(path) {
  cov <- import(path, format = "BigWig", as = "RleList")
  cov[intersect(names(cov), standard_chr)]
}

# Summary per file: maximum value, mean of non-zero values, number of non-zero runs
summarise_coverage <- function(cov) {
  if (length(cov) == 0) stop("No standard chromosomes found in this BigWig.")
  per_chr <- lapply(cov, function(r) {
    v <- runValue(r)
    v <- v[!is.na(v) & v != 0]
    c(max = if (length(v)) max(v) else -Inf,
      sum = sum(v),
      n   = length(v))
  })
  m <- do.call(rbind, per_chr)
  if (sum(m[, "n"]) == 0) stop("BigWig has no non-zero signal on standard chromosomes.")
  c(Maximum    = max(m[, "max"]),
    Mean_nonzero = sum(m[, "sum"]) / sum(m[, "n"]),
    Intervals  = sum(m[, "n"]))
}

log_step("Reading factor 1 BigWig...")
cov1 <- read_coverage(factor1_bw)
log_step("Reading factor 2 BigWig...")
cov2 <- read_coverage(factor2_bw)

sum1 <- summarise_coverage(cov1)
sum2 <- summarise_coverage(cov2)
rm(cov1, cov2)
invisible(gc())

# Shared Y-axis maximum, so both tracks use the same scale
common_max <- max(sum1["Maximum"], sum2["Maximum"])
if (!is.finite(common_max) || common_max <= 0) {
  stop("Could not calculate a valid positive coverage maximum.")
}
cat("Common Y-axis maximum:", common_max, "\n")

# ------------------------------------------------------------
# 3. Factor 1 genome-wide coverage
# ------------------------------------------------------------

log_step("Generating factor 1 plot...")
png(
  filename = file.path(output_dir, "factor1_karyoplot.png"),
  width = 3000, height = 1500, res = 200
)
kp <- plotKaryotype(genome = "hg38", main = "Factor 1 ChIP-seq Coverage (CPM)")
kp <- kpPlotBigWig(
  kp, data = factor1_bw,
  ymin = 0, ymax = common_max,
  r0 = 0, r1 = 1,
  col = "#3182BD", border = NA
)
dev.off()

# ------------------------------------------------------------
# 4. Factor 2 genome-wide coverage
# ------------------------------------------------------------

log_step("Generating factor 2 plot...")
png(
  filename = file.path(output_dir, "factor2_karyoplot.png"),
  width = 3000, height = 1500, res = 200
)
kp <- plotKaryotype(genome = "hg38", main = "Factor 2 ChIP-seq Coverage (CPM)")
kp <- kpPlotBigWig(
  kp, data = factor2_bw,
  ymin = 0, ymax = common_max,
  r0 = 0, r1 = 1,
  col = "#E6550D", border = NA
)
dev.off()

# ------------------------------------------------------------
# 5. Comparative genome-wide coverage (factor 1 above, factor 2 below)
# ------------------------------------------------------------

log_step("Generating comparison plot...")
png(
  filename = file.path(output_dir, "factor_comparison_karyoplot.png"),
  width = 3000, height = 1800, res = 200
)
kp <- plotKaryotype(genome = "hg38", main = "Genome-wide ChIP-seq Coverage Comparison")
kp <- kpPlotBigWig(
  kp, data = factor1_bw,
  ymin = 0, ymax = common_max,
  r0 = 0.55, r1 = 1,
  col = "#3182BD", border = NA
)
kp <- kpPlotBigWig(
  kp, data = factor2_bw,
  ymin = 0, ymax = common_max,
  r0 = 0, r1 = 0.45,
  col = "#E6550D", border = NA
)
dev.off()

# ------------------------------------------------------------
# 6. Signal summary
# ------------------------------------------------------------

signal_summary <- data.frame(
  Factor = c("Factor 1", "Factor 2"),
  Maximum_CPM = unname(c(sum1["Maximum"], sum2["Maximum"])),
  Mean_CPM_nonzero = unname(c(sum1["Mean_nonzero"], sum2["Mean_nonzero"])),
  Number_of_signal_intervals = unname(c(sum1["Intervals"], sum2["Intervals"]))
)

write.csv(
  signal_summary,
  file.path(output_dir, "coverage_signal_summary.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Finish
# ------------------------------------------------------------

elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
cat("\n====================================\n")
cat("TASK 1 KARYOPLOTER ANALYSIS FINISHED\n")
cat("====================================\n")
cat(sprintf("Elapsed: %.1f min\n", elapsed))
cat("Output directory:", output_dir, "\n")
cat("Common Y-axis maximum:", common_max, "\n")
print(signal_summary)