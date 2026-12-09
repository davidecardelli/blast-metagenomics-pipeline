#!/usr/bin/env bash
# Example configuration for pipeline.sh. Copy to config.sh and edit paths.
# This file is sourced by pipeline.sh; do not run it directly.

# Number of tool threads: SLURM_CPUS_PER_TASK on SLURM, otherwise all CPUs
# reported by nproc. Edit this block to set a fixed local/HPC thread count.
if [[ -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
    NTHREADS="$SLURM_CPUS_PER_TASK"
else
    NTHREADS="$(nproc)"
fi
NCPUS_PYTHON="${NCPUS_PYTHON:-$NTHREADS}"
NSAMPLE="${NSAMPLE:-sample_01}"

# Paths: replace these placeholders with paths available on your system.
REF="/path/to/bowtie2_index_prefix"
DATABASE="/path/to/blast_database"
PARDIR="/path/to/working_directory"
PATH_PYTHON_FILE="/path/to/blast-metagenomics-pipeline/main.py"
TM_PATH="/path/to/trimmomatic.jar"
ADAPT="/path/to/TruSeq3-SE.fa"

SAMPLEDIR="$PARDIR/$NSAMPLE"
RAW="$SAMPLEDIR/${NSAMPLE}.fastq.gz"
SPLITTED="$SAMPLEDIR/01_splitted"
TRIMMED="$SAMPLEDIR/02_trimmed"
HOSTALIGNED="$SAMPLEDIR/03_host_aligned"
HOSTFILTERED="$SAMPLEDIR/04_host_filtered"
BLASTED="$SAMPLEDIR/05_blasted"
RESUME="$SAMPLEDIR/06_resume"
VIRALREADS="$SAMPLEDIR/06_viral_reads"

# FASTQ records occupy four lines; this value must be divisible by 4.
LINES_PER_SPLITTED="${LINES_PER_SPLITTED:-20000000}"

# Trimmomatic (single-end)
PH="${PH:--phred33}"
ILLUMINACLIP="${ILLUMINACLIP:-2:30:10}"
LD="${LD:-3}"
TR="${TR:-3}"
SLW="${SLW:-4:15}"
MINLEN="${MINLEN:-36}"

# Bowtie2 host alignment
SCOREMIN="${SCOREMIN:-L,-0.9,-0.8}"
RFG="${RFG:-3,1}"
MP="${MP:-2,2}"

# Minimum sequence length passed to BLASTN
LENGTH_SEQTK="${LENGTH_SEQTK:-100}"

# BLASTN
EVALUE="${EVALUE:-0.00001}"
OUTFMTOU="${OUTFMTOU:-5}"
NUM_ALIGNMENTS="${NUM_ALIGNMENTS:-1}"
