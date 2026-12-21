#!/usr/bin/env bash
# task3_homer_motif_analysis.sh
#
# HOMER known and de novo motif enrichment for a transcription factor
# ChIP-seq peak file (BED, hg38).
#
# Usage, from the project root:
#   ./task3_homer_motif_analysis.sh [peaks.bed]
#
# Optional environment variables:
#   GENOME=hg38          HOMER genome to use
#   THREADS=4            CPU threads for HOMER
#   MOTIF_SIZE=200       sequence window in bp, centred on each peak
#   FILTER_CANONICAL=1   keep only chr1-22, chrX, chrY, chrM (0 keeps all contigs)
#   PREPARSED_DIR=       writable directory for HOMER preparsed files (optional)
#   OUTDIR=results/task3 output directory
#
# Dependencies are checked by install_dependencies.sh in the same directory.

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

INPUT="${1:-data/klm1_factor_chip.hg38.bed}"
OUTDIR="${OUTDIR:-results/task3}"
GENOME="${GENOME:-hg38}"
THREADS="${THREADS:-4}"
MOTIF_SIZE="${MOTIF_SIZE:-200}"
FILTER_CANONICAL="${FILTER_CANONICAL:-1}"
PREPARSED_DIR="${PREPARSED_DIR:-}"
TOP_N=20

# Count records in a file, or on stdin when no file is given
count() { awk 'END { print NR }' "${1:-/dev/stdin}"; }

die() { echo "ERROR: $*" >&2; exit 1; }

mkdir -p "$OUTDIR"/{qc,bed,motifs,logs}
LOG="$OUTDIR/logs/task3.log"
exec > >(tee -a "$LOG") 2>&1
trap 'echo "ERROR: unexpected failure at line $LINENO (exit $?). See $LOG" >&2' ERR

echo "=========================================="
echo "TASK 3: TF MOTIF ANALYSIS"
echo "=========================================="
date
echo "Input:  $INPUT"
echo "Genome: $GENOME | window: ${MOTIF_SIZE} bp | threads: $THREADS"

# ---------- 0. Dependencies ----------
echo
echo "Step 0: Checking dependencies"
if ! bash "$SCRIPT_DIR/install_dependencies.sh" --check; then
    die "required dependencies are missing (see the report above). Install them with: bash $SCRIPT_DIR/install_dependencies.sh --install"
fi

# ---------- 1. Inspect input ----------
echo
echo "Step 1: Inspecting input"
[[ -s "$INPUT" ]] || die "input BED missing or empty: $INPUT"
cp "$INPUT" "$OUTDIR/bed/original.bed"
echo "Total lines: $(count "$INPUT")"
echo "First five lines:"
head -n 5 "$INPUT"

# ---------- 2. Validate intervals ----------
echo
echo "Step 2: Validating intervals (tab-delimited, chr/start/end, end > start)"
: > "$OUTDIR/bed/rejected_lines.txt"
awk -v OFS='\t' -v REJ="$OUTDIR/bed/rejected_lines.txt" '
    BEGIN { FS = "\t" }
    { sub(/\r$/, "") }                       # tolerate Windows line endings
    /^(#|track|browser)/ { next }            # header and comment lines
    /^[[:space:]]*$/ { next }                # blank lines
    NF >= 3 && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 + 0 > $2 + 0 { print; next }
    { print > REJ }
' "$INPUT" > "$OUTDIR/bed/valid_unsorted.bed"

N_VALID=$(count "$OUTDIR/bed/valid_unsorted.bed")
N_REJECTED=$(count "$OUTDIR/bed/rejected_lines.txt")
echo "Valid intervals:  $N_VALID"
echo "Rejected lines:   $N_REJECTED (see bed/rejected_lines.txt)"
[[ "$N_VALID" -gt 0 ]] || die "no valid intervals. Check the file is tab-delimited with chr, start and end columns."

# ---------- 3. Chromosome names and filtering ----------
echo
echo "Step 3: Checking chromosome names"
N_UCSC=$(awk -F'\t' '$1 ~ /^chr/ { n++ } END { print n + 0 }' "$OUTDIR/bed/valid_unsorted.bed")
[[ "$N_UCSC" -gt 0 ]] || die "no chr-prefixed chromosomes found. HOMER hg38 needs UCSC names such as chr1. Rename them (for example 1 -> chr1) and rerun."
if [[ "$N_UCSC" -lt "$N_VALID" ]]; then
    echo "WARNING: $((N_VALID - N_UCSC)) intervals are on chromosome names without a 'chr' prefix."
fi

if [[ "$FILTER_CANONICAL" == "1" ]]; then
    awk -F'\t' -v OFS='\t' '$1 ~ /^chr([0-9]+|X|Y|M)$/' \
        "$OUTDIR/bed/valid_unsorted.bed" > "$OUTDIR/bed/canonical.bed"
else
    cp "$OUTDIR/bed/valid_unsorted.bed" "$OUTDIR/bed/canonical.bed"
fi

N_KEEP=$(count "$OUTDIR/bed/canonical.bed")
echo "Intervals kept after chromosome filter: $N_KEEP (FILTER_CANONICAL=$FILTER_CANONICAL)"
[[ "$N_KEEP" -gt 0 ]] || die "no intervals left after chromosome filtering."
cut -f1 "$OUTDIR/bed/canonical.bed" | sort | uniq -c > "$OUTDIR/qc/chromosome_counts.txt"

# ---------- 4. Sort and check duplicates ----------
echo
echo "Step 4: Sorting and checking duplicates"
REGIONS="$OUTDIR/bed/regions_sorted.bed"
LC_ALL=C sort -t $'\t' -k1,1 -k2,2n -k3,3n "$OUTDIR/bed/canonical.bed" > "$REGIONS"

N_DUP=$(cut -f1-3 "$REGIONS" | uniq -d | count)
if [[ "$N_DUP" -gt 0 ]]; then
    echo "WARNING: $N_DUP coordinate set(s) appear more than once. They are kept; check whether that is expected."
fi

# ---------- 5. Region statistics ----------
echo
echo "Step 5: Region statistics"
awk -F'\t' -v OFS='\t' '
    BEGIN { min = 1e15; max = 0 }
    { w = $3 - $2; sum += w; n++; if (w < min) min = w; if (w > max) max = w }
    END {
        print "Metric", "Value"
        print "Number_of_regions", n
        print "Mean_width_bp", sum / n
        print "Minimum_width_bp", min
        print "Maximum_width_bp", max
    }' "$REGIONS" | tee "$OUTDIR/qc/region_statistics.tsv"

# ---------- 6. HOMER ----------
echo
echo "Step 6: HOMER known and de novo motif enrichment"
HOMER_OUT="$OUTDIR/motifs/homer_results"
HOMER_ARGS=("$REGIONS" "$GENOME" "$HOMER_OUT" -size "$MOTIF_SIZE" -mask -p "$THREADS")
if [[ -n "$PREPARSED_DIR" ]]; then
    mkdir -p "$PREPARSED_DIR"
    HOMER_ARGS+=(-preparsedDir "$PREPARSED_DIR")
fi

if ! findMotifsGenome.pl "${HOMER_ARGS[@]}" > "$OUTDIR/logs/homer.log" 2>&1; then
    echo "--- last 20 lines of logs/homer.log ---" >&2
    tail -n 20 "$OUTDIR/logs/homer.log" >&2
    die "findMotifsGenome.pl failed. Full log: $OUTDIR/logs/homer.log"
fi

# ---------- 7. Extract results ----------
echo
echo "Step 7: Extracting results"
KNOWN="$HOMER_OUT/knownResults.txt"
[[ -s "$KNOWN" ]] || die "knownResults.txt was not produced. See $OUTDIR/logs/homer.log"
cp "$KNOWN" "$OUTDIR/qc/known_motifs_all.tsv"
head -n $((TOP_N + 1)) "$KNOWN" | cut -f1-9 > "$OUTDIR/qc/known_motifs_top${TOP_N}.tsv"

echo "Top known motifs (name, P-value, q-value, % targets, % background):"
awk -F'\t' -v OFS='\t' 'NR <= 6 { print $1, $3, $5, $7, $9 }' "$OUTDIR/qc/known_motifs_top${TOP_N}.tsv"

DENOVO="$HOMER_OUT/homerMotifs.all.motifs"
if [[ -s "$DENOVO" ]]; then
    cp "$DENOVO" "$OUTDIR/qc/denovo_motifs.motifs"
    N_DENOVO=$(awk '/^>/ { n++ } END { print n + 0 }' "$DENOVO")
    echo "De novo motifs found: $N_DENOVO"
else
    echo "WARNING: homerMotifs.all.motifs was not produced; no de novo motifs to summarize."
fi

# ---------- Final report ----------
echo
echo "=========================================="
echo "TASK 3 COMPLETED"
echo "=========================================="
echo "Input:          $INPUT"
echo "Regions used:   $(count "$REGIONS")"
echo "Output:         $OUTDIR"
echo "HOMER reports:  $HOMER_OUT/knownResults.html"
echo "                $HOMER_OUT/homerResults.html"
echo "Summary tables: $OUTDIR/qc/"
echo "=========================================="