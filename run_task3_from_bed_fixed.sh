#!/usr/bin/env bash
# ============================================================
# TASK 3: BED -> hg38 peak sequences -> MEME-ChIP motif analysis
#
# Usage:
#   bash run_task3_from_bed.sh [hg38.fa] [output_directory]
#
# Examples:
#   # Use an existing hg38 reference FASTA:
#   bash run_task3_from_bed.sh /path/to/hg38.fa results/task3
#
#   # Download hg38 reference automatically (requires ~3 GB disk):
#   bash run_task3_from_bed.sh "" results/task3
#
# Requirements in the active environment:
#   meme-chip, bedtools, curl, gzip
#
# Install if needed:
#   conda install -c conda-forge -c bioconda meme bedtools
# ============================================================

set -Eeuo pipefail

BED_URL="https://jclab.cruk.cam.ac.uk/share/Task/klm1_factor_chip.hg38.bed"
BED="${BED_FILE:-klm1_factor_chip.hg38.bed}"
GENOME="${1:-}"
OUTDIR="${2:-results/task3}"
MEME_OUT="$OUTDIR/meme-chip"
FASTA="$OUTDIR/klm1_peak_sequences_500bp.fa"
JASPAR="$OUTDIR/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt"
JASPAR_URL="https://jaspar.genereg.net/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt"

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

for exe in curl bedtools meme-chip gzip; do
  command -v "$exe" >/dev/null 2>&1 || die "'$exe' not found in PATH. Activate the environment and install missing tools."
done

mkdir -p "$OUTDIR"

# Resolve output and input paths to absolute paths.
OUTDIR="$(cd "$OUTDIR" && pwd)"
if [[ "$BED" != /* ]]; then BED="$PWD/$BED"; fi
if [[ -n "$GENOME" && "$GENOME" != /* ]]; then GENOME="$PWD/$GENOME"; fi
MEME_OUT="$OUTDIR/meme-chip"
FASTA="$OUTDIR/klm1_peak_sequences_500bp.fa"
JASPAR="$OUTDIR/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt"

# ---- 1. Download the BED file ----
if [[ ! -s "$BED" ]]; then
  log "Downloading assessment BED file..."
  curl -fL --retry 3 "$BED_URL" -o "$BED" || die "Could not download BED file from $BED_URL"
fi
[[ -s "$BED" ]] || die "BED file is missing or empty: $BED"
log "BED file: $BED"

# ---- 2. Validate BED coordinates ----
BED_VALID="$OUTDIR/klm1_factor_chip.hg38.valid.bed"
awk 'BEGIN{FS=OFS="\t"}
  /^#/ || /^track/ || /^browser/ || NF<3 {next}
  $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $2>=0 && $3>$2 {
    print $1,$2,$3
  }' "$BED" > "$BED_VALID"

N=$(wc -l < "$BED_VALID" | tr -d ' ')
[[ "$N" -gt 0 ]] || die "No valid BED intervals found. Check the BED file format."
log "Valid BED intervals: $N"

# ---- 3. Obtain hg38 reference FASTA ----
if [[ -z "$GENOME" ]]; then
  GENOME="$OUTDIR/hg38.fa"
fi

if [[ ! -s "$GENOME" ]]; then
  GENOME_GZ="${GENOME}.gz"
  log "hg38 FASTA not found. Downloading the UCSC hg38 reference (~1 GB compressed; several GB uncompressed)..."
  log "Ensure you have sufficient disk space."
  curl -fL --retry 3 "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" -o "$GENOME_GZ" \
    || die "Could not download hg38 FASTA."
  log "Decompressing hg38 FASTA..."
  gzip -dc "$GENOME_GZ" > "$GENOME" || die "Could not decompress hg38 FASTA."
  rm -f "$GENOME_GZ"
fi
[[ -s "$GENOME" ]] || die "Genome FASTA not found: $GENOME"

# bedtools getfasta uses the FASTA index when available; create it with samtools if possible.
if [[ ! -s "${GENOME}.fai" ]]; then
  if command -v samtools >/dev/null 2>&1; then
    log "Indexing hg38 FASTA with samtools..."
    samtools faidx "$GENOME"
  else
    log "No samtools found; bedtools will attempt to read the FASTA directly."
  fi
fi

# ---- 4. Extract 500-bp peak-centred sequences ----
# The supplied BED file contains intervals of varying lengths. We centre a
# 500-bp window on each interval midpoint, clipping negative starts at zero.
CENTRED_BED="$OUTDIR/klm1_peak_centred_500bp.bed"
awk 'BEGIN{FS=OFS="\t"}
{
  mid=int(($2+$3)/2)
  start=mid-250
  if(start<0) start=0
  end=start+500
  print $1,start,end,"peak_"NR
}' "$BED_VALID" > "$CENTRED_BED"

log "Extracting 500-bp hg38 sequences with bedtools..."
bedtools getfasta \
  -fi "$GENOME" \
  -bed "$CENTRED_BED" \
  -fo "$FASTA" \
  -name \
  || die "bedtools getfasta failed. Check chromosome naming in BED and hg38 FASTA."

[[ -s "$FASTA" ]] || die "Sequence FASTA was not generated."
NSEQ=$(grep -c '^>' "$FASTA" || true)
[[ "$NSEQ" -gt 0 ]] || die "No sequences extracted. BED chromosome names may not match the FASTA (e.g. chr1 vs 1)."
log "Sequences extracted: $NSEQ"
log "FASTA: $FASTA"

# Confirm sequence lengths; report rather than silently proceeding if chromosome ends truncate windows.
awk '
  /^>/ {if (n>0) {count++; if (len!=500) short++}; len=0; n=1; next}
  {gsub(/[[:space:]]/,""); len+=length($0)}
  END {if(n>0){count++; if(len!=500) short++}; printf "Sequences: %d; not exactly 500 bp: %d\n",count,short}
' "$FASTA"

# ---- 5. Download JASPAR motif database ----
if [[ ! -s "$JASPAR" ]]; then
  log "Downloading JASPAR 2024 vertebrate motif database..."
  curl -fL --retry 3 "$JASPAR_URL" -o "$JASPAR" \
    || die "Could not download JASPAR database."
fi
grep -q '^MEME version' "$JASPAR" || die "JASPAR file is not in MEME format: $JASPAR"

# ---- 6. Run MEME-ChIP ----
[[ ! -e "$MEME_OUT" ]] || die "MEME-ChIP output already exists: $MEME_OUT. Rename/remove it or use another output directory."

log "Running MEME-ChIP on $NSEQ sequences. This can take considerable time."
meme-chip \
  -oc "$MEME_OUT" \
  -db "$JASPAR" \
  -meme-mod zoops \
  -minw 6 \
  -maxw 20 \
  -meme-nmotifs 5 \
  -centrimo-score 5 \
  -centrimo-ethresh 10 \
  "$FASTA" 2>&1 | tee "$OUTDIR/meme-chip.run.log"

# ---- 7. Check main outputs ----
[[ -s "$MEME_OUT/meme-chip.html" ]] || die "MEME-ChIP report not found. Inspect $OUTDIR/meme-chip.run.log"
[[ -s "$MEME_OUT/combined.meme" ]] || die "combined.meme not found. Inspect the run log."

log "Task 3 sequence extraction and MEME-ChIP analysis completed."
log "Open report: $MEME_OUT/meme-chip.html"
log "Discovered motifs: $MEME_OUT/combined.meme"
log "Run log: $OUTDIR/meme-chip.run.log"
