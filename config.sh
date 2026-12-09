#!/bin/bash
# shellcheck disable=SC2034   # variables are used by pipeline.sh, which sources this file
# =============================================================================
# config.sh - configuration for pipeline.sh
#
# This file is SOURCED by pipeline.sh (do not run it directly).
# Every parameter written as ${VAR:-default} can be overridden from the
# environment, e.g.:   MINLEN=50 ./pipeline.sh sample_02
# =============================================================================

# ---- General ----------------------------------------------------------------
# threads for the tools (SLURM variable is ..._PER_TASK, singular)
if [[ -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
    NTHREADS="$SLURM_CPUS_PER_TASK"
else
    NTHREADS="$(nproc)"
fi     

NCPUS_PYTHON="${NCPUS_PYTHON:-$NTHREADS}"   # CPUs for the Python analysis step
NSAMPLE="${NSAMPLE:-sample_01}"             # sample name (can also be the 1st argument of pipeline.sh)

# ---- Paths (edit these) -----------------------------------------------------
REF="/path/to/bowtie2_index_prefix"         # host genome: Bowtie2 index prefix
DATABASE="/path/to/blast_database"          # BLAST nucleotide database
PARDIR="/path/to/working_directory"         # parental directory
PATH_PYTHON_FILE="/path/to/file_python"     # python file path 
TM_PATH="/path/to/trimmomatic.jar"          # Trimmomatic jar
ADAPT="/path/to/adapters_file.fa"           # adapters file

SAMPLEDIR="$PARDIR/$NSAMPLE"
RAW="$SAMPLEDIR/${NSAMPLE}.fastq.gz"        # input reads: a FILE (.fastq or .fastq.gz), NOT a directory
SPLITTED="$SAMPLEDIR/01_splitted"
TRIMMED="$SAMPLEDIR/02_trimmed"
HOSTALIGNED="$SAMPLEDIR/03_host_aligned"
HOSTFILTERED="$SAMPLEDIR/04_host_filtered"
BLASTED="$SAMPLEDIR/05_blasted"
RESUME="$SAMPLEDIR/06_resume"
VIRALREADS="$SAMPLEDIR/06_viral_reads"

# ---- split ------------------------------------------------------------------
# Must be a multiple of 4 (one FASTQ read = 4 lines). 20,000,000 lines = 5M reads per chunk.
LINES_PER_SPLITTED="${LINES_PER_SPLITTED:-20000000}"

# ---- Trimmomatic ------------------------------------------------------------
PH="${PH:--phred33}"                        # quality encoding (-phred33 or -phred64)
ILLUMINACLIP="${ILLUMINACLIP:-2:30:10}"     # seed mismatches:palindrome threshold:simple threshold
LD="${LD:-3}"                               # LEADING: minimum quality
TR="${TR:-3}"                               # TRAILING: minimum quality
SLW="${SLW:-4:15}"                          # SLIDINGWINDOW: window size:quality
MINLEN="${MINLEN:-36}"                      # MINLEN: minimum read length after trimming

# ---- Bowtie2 (host removal) -------------------------------------------------
SCOREMIN="${SCOREMIN:-L,-0.9,-0.8}"
RFG="${RFG:-3,1}"
MP="${MP:-2,2}"

# ---- seqtk ------------------------------------------------------------------
LENGTH_SEQTK="${LENGTH_SEQTK:-100}"         # discard reads shorter than this before BLAST

# ---- blastn -----------------------------------------------------------------
EVALUE="${EVALUE:-0.00001}"
OUTFMTOU="${OUTFMTOU:-5}"                   # 5 = XML
NUM_ALIGNMENTS="${NUM_ALIGNMENTS:-1}"