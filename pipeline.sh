#!/bin/bash
# =============================================================================
# pipeline.sh
# split -> Trimmomatic -> Bowtie2 (host removal) -> keep unaligned reads
#       -> FASTA -> seqtk (length filter) -> BLASTn -> Python analysis
#
# Usage:   ./pipeline.sh [sample_name]
# Settings are read from config.sh (use CONFIG_FILE=/path/to/config.sh to change).
# =============================================================================

set -euo pipefail

source ./config.sh 


# ---- helpers ----------------------------------------------------------------
format_time() {
    local total_seconds=$1
    printf "%dh %dm %ds" $((total_seconds / 3600)) $(((total_seconds % 3600) / 60)) $((total_seconds % 60))
}
start_step() { STEP_LABEL="$1"; STEP_START=$(date +%s); echo " --- ${STEP_LABEL}: START --- "; }
end_step()   { echo " --- ${STEP_LABEL}: FINISHED (duration: $(format_time $(( $(date +%s) - STEP_START )))) --- "; echo ""; }
chunk_start() { CHUNK_START=$(date +%s); echo "     ${STEP_LABEL}: $1 ..."; }
chunk_end()   { echo "     ${STEP_LABEL}: $1 done ($(format_time $(( $(date +%s) - CHUNK_START ))))"; }

# ---- sanity checks ----------------------------------------------------------
if [[ ! -f "$RAW" ]]; then
    echo "ERROR: raw file not found (it must be a file, not a directory): $RAW" >&2
    exit 1
fi
if (( LINES_PER_SPLITTED % 4 != 0 )); then
    echo "ERROR: LINES_PER_SPLITTED must be a multiple of 4 (FASTQ). Got: $LINES_PER_SPLITTED" >&2
    exit 1
fi


cd "$PARDIR" 
mkdir -p \
"$SPLITTED" \
"$TRIMMED" \
"$HOSTALIGNED" \
"$HOSTFILTERED" \
"$BLASTED" \
"$RESUME" \
"$VIRALREADS"

if (( ${#("$SPLITTED/${NSAMPLE}_splitted_"*)[@]} > 0 )); then
    echo "ERROR: chunks of ${NSAMPLE} already exist in $SPLITTED. Remove them (and old outputs) before re-running." >&2
    exit 1
fi

PIPELINE_START=$(date +%s)
echo "=== PIPELINE START: $(date '+%H:%M:%S') ==="
echo ""

STEP_START=$(date +%s)
echo "=========================================="
echo "SAMPLE: ${NSAMPLE}"
####### SPLIT #######
####### 1. SPLIT #######
start_step "1. SPLIT"
if [[ "$RAW" == *.gz ]]; then
    zcat "$RAW" | split -l "$LINES_PER_SPLITTED" -d -a 4 - "$SPLITTED/${NSAMPLE}_splitted_"
else
    split -l "$LINES_PER_SPLITTED" -d -a 4 "$RAW" "$SPLITTED/${NSAMPLE}_splitted_"
fi
end_step

# List of chunks, built once: every following step uses the same base names
CHUNKS=("$SPLITTED/${NSAMPLE}_splitted_"*)
if (( ${#CHUNKS[@]} == 0 )); then
    echo "ERROR: split produced no chunks" >&2
    exit 1
fi
echo "Chunks: ${#CHUNKS[@]}"
echo ""

####### 2. TRIMMOMATIC #######
start_step "2. TRIMMOMATIC"
for chunk in "${CHUNKS[@]}"; do
    base=$(basename "$chunk")
    chunk_start "$base"
    java -jar "$TM_PATH" SE \
        -threads "$NTHREADS" \
        "$PH" \
        "$chunk" \
        "$TRIMMED/${base}_trimmed.fastq" \
        ILLUMINACLIP:"$ADAPT":"$ILLUMINACLIP" \
        LEADING:"$LD" \
        TRAILING:"$TR" \
        SLIDINGWINDOW:"$SLW" \
        MINLEN:"$MINLEN"
    chunk_end "$base"
done
end_step

####### 3. BOWTIE2 (alignment to host) #######
start_step "3. BOWTIE2"
for chunk in "${CHUNKS[@]}"; do
    base=$(basename "$chunk")
    chunk_start "$base"
    bowtie2 -p "$NTHREADS" \
        -x "$REF" \
        --score-min "$SCOREMIN" \
        --rfg "$RFG" \
        --ignore-quals \
        --mp "$MP" \
        -U "$TRIMMED/${base}_trimmed.fastq" \
        -S "$HOSTALIGNED/${base}.sam"
    chunk_end "$base"
done
end_step


####### 4. AWK (keep header + unaligned reads) #######
start_step "4. AWK"
for chunk in "${CHUNKS[@]}"; do
    base=$(basename "$chunk")
    chunk_start "$base"
    awk '/^@/ || $3 == "*"' "$HOSTALIGNED/${base}.sam" > "$HOSTFILTERED/${base}.sam"
    chunk_end "$base"
done
end_step

####### 5. SAMTOOLS (SAM -> FASTA) #######
start_step "5. SAMTOOLS"
for chunk in "${CHUNKS[@]}"; do
    base=$(basename "$chunk")
    chunk_start "$base"
    samtools fasta "$HOSTFILTERED/${base}.sam" > "$HOSTFILTERED/${base}.fasta"
    chunk_end "$base"
done
end_step

####### 6. SEQTK (length filter) #######
start_step "6. SEQTK"
for chunk in "${CHUNKS[@]}"; do
    base=$(basename "$chunk")
    chunk_start "$base"
    seqtk seq -L "$LENGTH_SEQTK" "$HOSTFILTERED/${base}.fasta" > "$HOSTFILTERED/${base}_Long.fasta"
    chunk_end "$base"
done
end_step

####### 7. BLASTN #######
start_step "7. BLASTN"
for chunk in "${CHUNKS[@]}"; do
    base=$(basename "$chunk")
    query="$HOSTFILTERED/${base}_Long.fasta"
    chunk_start "$base"
    if [[ ! -s "$query" ]]; then
        echo "     WARNING: no reads left after filtering in ${base}, BLAST skipped"
        continue
    fi
    blastn -evalue "$EVALUE" \
        -num_threads "$NTHREADS" \
        -outfmt "$OUTFMTOU" \
        -num_alignments "$NUM_ALIGNMENTS" \
        -query "$query" \
        -db "$DATABASE" \
        -out "$BLASTED/${base}.xml"
    chunk_end "$base"
done
end_step


####### 8. PYTHON #######
start_step "8. PYTHON ANALYSIS"
python3 "$PATH_PYTHON_FILE" "$BLASTED" "$RESUME" "$VIRALREADS" "$SPLITTED" "$NCPUS_PYTHON"
end_step

echo "=== PIPELINE FINISHED: $(date '+%H:%M:%S') - total time: $(format_time $(( $(date +%s) - PIPELINE_START ))) ==="