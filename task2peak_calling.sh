
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# TASK 2: ChIP-seq peak calling and quality assessment
# Genome: hg38
# Treatment: Factor 1 and Factor 2
# Control: Input
# ============================================================

THREADS=4
QVALUE=0.01

FACTOR1="/Users/ashishsharma/Desktop/task_combined/task2/factor1-chipseq.hg38.bam"
FACTOR2="/Users/ashishsharma/Desktop/task_combined/task2/factor2-chipseq.hg38.bam"
INPUT="/Users/ashishsharma/Desktop/task_combined/task2/input.hg38.bam"

OUT="/Users/ashishsharma/Desktop/task_combined/task2/rerun_task2"
QC="$OUT/qc"
PEAKS="$OUT/peaks"
FRIP="$OUT/frip"
LOG="$OUT/logs"

mkdir -p "$QC" "$PEAKS" "$FRIP" "$LOG"

# ---------- Check dependencies ----------

for tool in samtools macs3 bedtools awk python3; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "ERROR: $tool is not installed."
        exit 1
    }
done

echo "MACS3 version:"
macs3 --version

echo "Samtools version:"
samtools --version | head -n 1

# ---------- Check input files ----------

for BAM in "$FACTOR1" "$FACTOR2" "$INPUT"; do
    if [[ ! -s "$BAM" ]]; then
        echo "ERROR: BAM file missing or empty: $BAM"
        exit 1
    fi

    echo "Checking $BAM"
    samtools quickcheck -v "$BAM"

    if [[ ! -s "${BAM}.bai" && ! -s "${BAM%.bam}.bai" ]]; then
        echo "Creating BAM index..."
        samtools index -@ "$THREADS" "$BAM"
    fi

    PREFIX=$(basename "$BAM" .bam)

    samtools flagstat "$BAM" \
        > "$QC/${PREFIX}_flagstat.txt"

    samtools stats "$BAM" \
        > "$QC/${PREFIX}_stats.txt"

    samtools idxstats "$BAM" \
        > "$QC/${PREFIX}_idxstats.txt"
done

# ---------- Detect sequencing layout ----------

detect_format() {
    local BAM="$1"
    local PAIRED

    PAIRED=$(samtools view -c -f 1 -F 4 "$BAM")

    if [[ "$PAIRED" -gt 0 ]]; then
        echo "BAMPE"
    else
        echo "BAM"
    fi
}

FORMAT1=$(detect_format "$FACTOR1")
FORMAT2=$(detect_format "$FACTOR2")
FORMAT_INPUT=$(detect_format "$INPUT")

echo "Factor 1 format: $FORMAT1"
echo "Factor 2 format: $FORMAT2"
echo "Input format: $FORMAT_INPUT"

if [[ "$FORMAT1" != "$FORMAT2" || "$FORMAT1" != "$FORMAT_INPUT" ]]; then
    echo "ERROR: BAM files have inconsistent paired-end/single-end flags."
    exit 1
fi

FORMAT="$FORMAT1"
echo "Using MACS3 format: $FORMAT"

# ---------- Peak calling ----------

call_peaks() {
    local CHIP="$1"
    local NAME="$2"

    echo "======================================"
    echo "Calling peaks for $NAME"
    echo "======================================"

    macs3 callpeak \
        -t "$CHIP" \
        -c "$INPUT" \
        -f "$FORMAT" \
        -g hs \
        -n "$NAME" \
        --outdir "$PEAKS" \
        -q "$QVALUE" \
        --call-summits \
        -B \
        --SPMR \
        2>&1 | tee "$LOG/${NAME}_macs3.log"
}

call_peaks "$FACTOR1" "factor1"
call_peaks "$FACTOR2" "factor2"

# ---------- Peak statistics and FRiP ----------

for NAME in factor1 factor2; do

    if [[ "$NAME" == "factor1" ]]; then
        BAM="$FACTOR1"
    else
        BAM="$FACTOR2"
    fi

    PEAK="$PEAKS/${NAME}_peaks.narrowPeak"

    if [[ ! -s "$PEAK" ]]; then
        echo "ERROR: Peak file not found: $PEAK"
        exit 1
    fi

    echo "Calculating peak statistics for $NAME"

    wc -l < "$PEAK" > "$QC/${NAME}_peak_count.txt"

    awk 'BEGIN{OFS="\t"}
    {
        width=$3-$2
        print width,$7,$9
    }' "$PEAK" > "$QC/${NAME}_peak_metrics.tsv"

    # Filter: exclude unmapped, secondary, QC-fail,
    # duplicate and supplementary alignments.
    samtools view -bh -F 3844 "$BAM" \
        > "$FRIP/${NAME}_filtered.bam"

    TOTAL=$(samtools view -c "$FRIP/${NAME}_filtered.bam")

    IN_PEAKS=$(bedtools intersect \
        -abam "$FRIP/${NAME}_filtered.bam" \
        -b "$PEAK" \
        -u | samtools view -c -)

    if [[ "$TOTAL" -gt 0 ]]; then
        FRIP_SCORE=$(awk -v a="$IN_PEAKS" -v b="$TOTAL" \
            'BEGIN{printf "%.6f",a/b}')
    else
        FRIP_SCORE="NA"
    fi

    {
        echo "Sample: $NAME"
        echo "Total filtered mapped reads: $TOTAL"
        echo "Reads overlapping peaks: $IN_PEAKS"
        echo "Read-level FRiP: $FRIP_SCORE"
    } > "$FRIP/${NAME}_FRiP.txt"

    rm -f "$FRIP/${NAME}_filtered.bam"

done

# ---------- Combined summary CSV ----------

python3 - "$PEAKS" "$QC" "$FRIP" "$OUT" <<'PYTHON'
import os
import sys
import csv
import statistics

peaks_dir, qc_dir, frip_dir, out_dir = sys.argv[1:]

rows = []

for name in ["factor1", "factor2"]:
    metrics_file = os.path.join(qc_dir, f"{name}_peak_metrics.tsv")
    frip_file = os.path.join(frip_dir, f"{name}_FRiP.txt")

    widths, signals, qvalues = [], [], []

    with open(metrics_file) as f:
        for line in f:
            fields = line.rstrip().split("\t")
            widths.append(float(fields[0]))
            signals.append(float(fields[1]))
            qvalues.append(float(fields[2]))

    with open(frip_file) as f:
        frip_lines = f.read().splitlines()

    frip = frip_lines[-1].split(": ", 1)[1]

    rows.append({
        "Sample": name,
        "Number_of_peaks": len(widths),
        "Median_peak_width_bp": round(statistics.median(widths), 2)
            if widths else "NA",
        "Mean_peak_width_bp": round(statistics.mean(widths), 2)
            if widths else "NA",
        "Mean_signal_value": round(statistics.mean(signals), 3)
            if signals else "NA",
        "Median_qvalue_score": round(statistics.median(qvalues), 3)
            if qvalues else "NA",
        "Read_level_FRiP": frip
    })

output = os.path.join(out_dir, "task2_summary.csv")

with open(output, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)

print(f"Summary written to {output}")
PYTHON

echo "======================================"
echo "TASK 2 COMPLETED"
echo "Results directory: $OUT"
echo "======================================"
