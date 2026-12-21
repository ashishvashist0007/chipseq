
#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Task 3: MEME-ChIP motif analysis
# Input: ChIP-seq BED regions, hg38
# ============================================================

# -------- User-configurable paths --------
BED="/Users/ashishsharma/Desktop/task combined /data/klm1_factor_chip.hg38.bed"
GENOME="/Users/ashishsharma/Desktop/task combined /data/hg38.fa"

OUT="results/task3"
SEQ_DIR="${OUT}/sequences"
PEAK_WIDTH=500
THREADS=4

# Optional: MEME-format motif database, e.g. JASPAR.
# Leave empty if you do not have one.
MOTIF_DB=""

# -------- Check required programs --------
for tool in bedtools samtools meme-chip; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "ERROR: $tool is not installed or not in PATH."
        exit 1
    fi
done

[[ -f "$BED" ]] || { echo "ERROR: BED file not found: $BED"; exit 1; }
[[ -f "$GENOME" ]] || { echo "ERROR: Genome FASTA not found: $GENOME"; exit 1; }

mkdir -p "$OUT" "$SEQ_DIR"

# Avoid silently overwriting previous results
if [[ -d "${OUT}/memechip" ]]; then
    echo "ERROR: ${OUT}/memechip already exists."
    echo "Rename or remove it before rerunning this analysis."
    exit 1
fi

echo "MEME-ChIP version:"
meme-chip -version

echo "Preparing reference genome index..."
if [[ ! -f "${GENOME}.fai" ]]; then
    samtools faidx "$GENOME"
fi

# -------- Step 1: Validate BED --------
echo "Step 1: Validating BED intervals..."

awk 'BEGIN {FS=OFS="\t"}
     $0 !~ /^#/ && NF >= 3 &&
     $2 ~ /^[0-9]+$/ &&
     $3 ~ /^[0-9]+$/ &&
     $2 >= 0 && $3 > $2 {
         print $1,$2,$3
     }' "$BED" |
sort -k1,1 -k2,2n \
> "${SEQ_DIR}/valid_regions.bed"

if [[ ! -s "${SEQ_DIR}/valid_regions.bed" ]]; then
    echo "ERROR: No valid BED intervals found."
    exit 1
fi

echo "Valid intervals:"
wc -l < "${SEQ_DIR}/valid_regions.bed"

# -------- Step 2: Generate fixed-width regions --------
echo "Step 2: Creating ${PEAK_WIDTH}-bp peak-centred regions..."

awk -v W="$PEAK_WIDTH" 'BEGIN {FS=OFS="\t"}
{
    centre = int(($2+$3)/2)
    start = centre-int(W/2)
    end = start+W

    if (start < 0) next

    print $1,start,end
}' "${SEQ_DIR}/valid_regions.bed" \
> "${SEQ_DIR}/centred_regions.unsorted.bed"

# Remove intervals extending beyond chromosome boundaries
awk 'BEGIN {FS=OFS="\t"}
     NR==FNR {chrlen[$1]=$2; next}
     ($1 in chrlen) && $2 >= 0 && $3 <= chrlen[$1] && $3 > $2 {
         print $1,$2,$3
     }' "${GENOME}.fai" \
        "${SEQ_DIR}/centred_regions.unsorted.bed" |
sort -k1,1 -k2,2n \
> "${SEQ_DIR}/centred_regions.bed"

if [[ ! -s "${SEQ_DIR}/centred_regions.bed" ]]; then
    echo "ERROR: No valid centred regions remain."
    exit 1
fi

echo "Regions retained:"
wc -l < "${SEQ_DIR}/centred_regions.bed"

# -------- Step 3: Extract DNA sequences --------
echo "Step 3: Extracting hg38 DNA sequences..."

bedtools getfasta \
    -fi "$GENOME" \
    -bed "${SEQ_DIR}/centred_regions.bed" \
    -fo "${SEQ_DIR}/klm1_peak_sequences.fa" \
    -name

if [[ ! -s "${SEQ_DIR}/klm1_peak_sequences.fa" ]]; then
    echo "ERROR: FASTA extraction failed."
    exit 1
fi

# -------- Step 4: Basic FASTA QC --------
echo "Step 4: Checking extracted sequences..."

python3 - "${SEQ_DIR}/klm1_peak_sequences.fa" <<'PY'
import sys

fasta = sys.argv[1]
lengths = []
n_count = 0
total = 0
seq = []

with open(fasta) as handle:
    for line in handle:
        line = line.strip()
        if line.startswith(">"):
            if seq:
                s = "".join(seq).upper()
                lengths.append(len(s))
                n_count += s.count("N")
                total += len(s)
            seq = []
        elif line:
            seq.append(line)

if seq:
    s = "".join(seq).upper()
    lengths.append(len(s))
    n_count += s.count("N")
    total += len(s)

if not lengths:
    sys.exit("ERROR: No sequences found.")

print("Number of sequences:", len(lengths))
print("Minimum sequence length:", min(lengths))
print("Maximum sequence length:", max(lengths))
print("Total bases:", total)
print("N bases (%):", round(100*n_count/total, 2) if total else 0)

if any(x != 500 for x in lengths):
    sys.exit("ERROR: Not all sequences are 500 bp.")
PY

# -------- Step 5: Run MEME-ChIP --------
echo "Step 5: Running MEME-ChIP..."

CMD=(
    meme-chip
    -oc "${OUT}/memechip"
    -dna
    -minw 6
    -maxw 20
    -meme-mod zoops
    -meme-nmotifs 5
    -meme-p "$THREADS"
    -ccut 500
)

if [[ -n "$MOTIF_DB" ]]; then
    [[ -f "$MOTIF_DB" ]] || {
        echo "ERROR: Motif database not found: $MOTIF_DB"
        exit 1
    }
    CMD+=(-db "$MOTIF_DB")
fi

CMD+=("${SEQ_DIR}/klm1_peak_sequences.fa")

"${CMD[@]}" 2>&1 | tee "${OUT}/memechip.log"

echo ""
echo "MEME-ChIP analysis completed."
echo "Main report: ${OUT}/memechip/meme-chip.html"
echo "Summary:     ${OUT}/memechip/summary.tsv"



