
#!/bin/bash

set -euo pipefail

# ============================================================
# TASK 1: ChIP-seq coverage analysis
# Samples: Factor 1 and Factor 2
# Reference: Human hg38
# ============================================================

# Directories
DATA="/Users/ashishsharma/Desktop/task combined /data"
OUT="results/task1"
FIG="figures/task1"

mkdir -p "$OUT" "$FIG"

THREADS=4

# Input BAM files
BAM1="$DATA/factor1-chipseq.hg38.bam"
BAM2="$DATA/factor2-chipseq.hg38.bam"

BAMS=("$BAM1" "$BAM2")

# ------------------------------------------------------------
# 1. Check software availability
# ------------------------------------------------------------

echo "Checking required software..."

for tool in samtools bamCoverage plotCoverage multiBamSummary plotCorrelation; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "ERROR: $tool is not installed."
        exit 1
    fi
done

# Check input files
for BAM in "${BAMS[@]}"; do
    if [[ ! -f "$BAM" ]]; then
        echo "ERROR: Missing BAM file: $BAM"
        exit 1
    fi
done

# Record software versions
{
    echo "Task 1 software versions"
    date
    samtools --version | head -n 1
    bamCoverage --version 2>&1 | head -n 1
} > "$OUT/software_versions.txt"

# ------------------------------------------------------------
# 2. BAM integrity and indexing
# ------------------------------------------------------------

for BAM in "${BAMS[@]}"; do

    SAMPLE=$(basename "$BAM" .bam)

    echo "Checking $SAMPLE"

    # Check BAM integrity
    samtools quickcheck -v "$BAM"

    # Generate index if not present
    if [[ ! -f "${BAM}.bai" && ! -f "${BAM%.bam}.bai" ]]; then
        samtools index -@ "$THREADS" "$BAM"
    fi

    # Mapping QC
    samtools flagstat -@ "$THREADS" "$BAM" \
        > "$OUT/${SAMPLE}_flagstat.txt"

    # Chromosome-level read statistics
    samtools idxstats "$BAM" \
        > "$OUT/${SAMPLE}_idxstats.txt"

    # Detailed sequencing statistics
    samtools stats "$BAM" \
        > "$OUT/${SAMPLE}_stats.txt"

done

# ------------------------------------------------------------
# 3. Generate normalised BigWig coverage
# ------------------------------------------------------------

for BAM in "${BAMS[@]}"; do

    SAMPLE=$(basename "$BAM" .bam)

    echo "Generating coverage for $SAMPLE"

    bamCoverage \
        -b "$BAM" \
        -o "$OUT/${SAMPLE}_CPM.bw" \
        --normalizeUsing CPM \
        --binSize 25 \
        -p "$THREADS"

done

# ------------------------------------------------------------
# 4. Generate coverage distribution plot
# ------------------------------------------------------------

plotCoverage \
    -b "${BAMS[@]}" \
    --labels Factor1 Factor2 \
    --plotTitle "ChIP-seq coverage distribution" \
    --plotFile "$FIG/coverage_distribution.png" \
    --outRawCounts "$OUT/coverage_distribution.txt" \
    -p "$THREADS"

# ------------------------------------------------------------
# 5. Genome-wide coverage comparison
# ------------------------------------------------------------

multiBamSummary bins \
    -b "${BAMS[@]}" \
    --labels Factor1 Factor2 \
    --binSize 10000 \
    --numberOfProcessors "$THREADS" \
    -o "$OUT/factor_comparison.npz" \
    --outRawCounts "$OUT/factor_comparison_counts.tab"

# ------------------------------------------------------------
# 6. Spearman correlation
# ------------------------------------------------------------

plotCorrelation \
    -in "$OUT/factor_comparison.npz" \
    --corMethod spearman \
    --whatToPlot heatmap \
    --plotNumbers \
    --plotTitle "Factor 1 vs Factor 2: Spearman correlation" \
    -o "$FIG/factor_spearman_heatmap.png"

# ------------------------------------------------------------
# 7. Pearson correlation
# ------------------------------------------------------------

plotCorrelation \
    -in "$OUT/factor_comparison.npz" \
    --corMethod pearson \
    --whatToPlot heatmap \
    --plotNumbers \
    --plotTitle "Factor 1 vs Factor 2: Pearson correlation" \
    -o "$FIG/factor_pearson_heatmap.png"

# ------------------------------------------------------------
# 8. Calculate mean, median and maximum BigWig signal
# ------------------------------------------------------------

if command -v bigWigInfo >/dev/null 2>&1; then

    for SAMPLE in factor1-chipseq.hg38 factor2-chipseq.hg38; do

        bigWigInfo "$OUT/${SAMPLE}_CPM.bw" \
            > "$OUT/${SAMPLE}_bigwig_statistics.txt"

    done

else
    echo "bigWigInfo unavailable; skipping BigWig summary."
fi

# ------------------------------------------------------------
# 9. Generate combined QC summary CSV
# ------------------------------------------------------------

python3 - "$OUT" "${BAMS[@]}" <<'PY'

import sys
import os
import re
import csv

out = sys.argv[1]
bams = sys.argv[2:]

summary = []

for bam in bams:

    sample = os.path.basename(bam).replace(".bam", "")
    flagstat = os.path.join(out, sample + "_flagstat.txt")

    values = {
        "sample": sample,
        "total_reads": 0,
        "mapped_reads": 0,
        "mapping_percentage": 0,
        "primary_mapped_reads": 0,
        "properly_paired_reads": 0
    }

    with open(flagstat) as f:

        for line in f:

            # Total reads
            if "in total" in line:
                values["total_reads"] = int(line.split()[0])

            # Primary mapped reads
            elif "primary mapped" in line:
                values["primary_mapped_reads"] = int(line.split()[0])

            # Properly paired reads
            elif "properly paired" in line:
                values["properly_paired_reads"] = int(line.split()[0])

            # Overall mapped reads
            elif re.search(r'\d+ \+ \d+ mapped \(', line):
                match = re.search(
                    r'(\d+) \+ \d+ mapped \(([\d.]+)%', line
                )

                if match:
                    values["mapped_reads"] = int(match.group(1))
                    values["mapping_percentage"] = float(match.group(2))

    summary.append(values)

output = os.path.join(out, "task1_QC_summary.csv")

with open(output, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=summary[0].keys()
    )

    writer.writeheader()
    writer.writerows(summary)

print("\nTASK 1 QC SUMMARY")
for row in summary:
    print(row)

print("\nSaved:", output)

PY

echo "======================================================"
echo "TASK 1 COMPLETED SUCCESSFULLY"
echo "======================================================"
echo "QC results: $OUT"
echo "Figures:    $FIG"
echo "BigWig:     $OUT"
