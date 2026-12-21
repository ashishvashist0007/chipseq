#!/bin/bash
set -euo pipefail

DATA="data"
OUT="results/task1"
FIG="figures/task1"
THREADS=4

# Input BAMs (factor2 filename is an assumption; change it if yours differs)
BAMS=("$DATA/factor1-chipseq.hg38.bam" "$DATA/factor2-chipseq.hg38.bam")
NAMES=("factor1" "factor2")

mkdir -p "$OUT" "$FIG"

for bam in "${BAMS[@]}"; do
    [ -f "$bam" ] || { echo "ERROR: missing input $bam" >&2; exit 1; }
done

for i in "${!BAMS[@]}"; do
    bam="${BAMS[$i]}"
    name="${NAMES[$i]}"
    echo "== Processing $name ($bam)"

    # 1. Integrity check and index
    samtools quickcheck -v "$bam"
    samtools index "$bam"

    # 2. Mapping statistics
    samtools flagstat "$bam" > "$OUT/${name}_flagstat.txt"
    samtools idxstats "$bam" > "$OUT/${name}_idxstats.txt"

    # 3. Normalized BigWig coverage
    bamCoverage \
        -b "$bam" \
        -o "$OUT/${name}_coverage_CPM.bw" \
        --normalizeUsing CPM \
        --binSize 25 \
        -p "$THREADS"

    # 4. Coverage distribution
    plotCoverage \
        -b "$bam" \
        -o "$FIG/${name}_coverage_distribution.png" \
        --plotTitle "$name ChIP-seq coverage distribution" \
        --numberOfSamples 100000 \
        -p "$THREADS"
done

# 5. Comparison of the two factors
multiBamSummary bins \
    -b "${BAMS[@]}" \
    -o "$OUT/factor1_factor2_counts.npz" \
    --outRawCounts "$OUT/factor1_factor2_counts.tab" \
    -p "$THREADS"

plotCorrelation \
    -in "$OUT/factor1_factor2_counts.npz" \
    --corMethod spearman \
    --whatToPlot heatmap \
    --plotNumbers \
    -o "$FIG/factor1_vs_factor2_spearman_heatmap.png"

echo "Task 1 completed."