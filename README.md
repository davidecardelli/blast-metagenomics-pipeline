# BLAST Metagenomics Pipeline

A shell and Python pipeline for clinical metagenomic read processing, host-read removal, BLAST nucleotide classification, and viral read extraction. Developed and validated for the identification of viral pathogens in cerebrospinal fluid (CSF) samples from patients with suspected meningoencephalitis, the pipeline processes FASTQ samples through chunking, quality trimming, Bowtie2 host filtering, length filtering, BLASTn, taxonomy mapping, and parallel XML analysis.

## Overview

The pipeline performs the following steps:

1. Splits a compressed or uncompressed FASTQ file into chunks.
2. Trims reads with Trimmomatic.
3. Maps reads to a host genome with Bowtie2.
4. Keeps host-unmapped reads using SAMTools/AWK.
5. Removes reads shorter than a configured length with seqtk.
6. Searches remaining reads against a BLAST nucleotide database.
7. Parses BLAST XML output in parallel with Python.
8. Maps accessions to viral and bacterial taxonomy data.
9. Writes sample summaries and per-taxon viral FASTA/ID files.

## Requirements

### Command-line tools

- Bash
- Java
- Trimmomatic
- Bowtie2
- SAMtools
- seqtk
- NCBI BLAST+ (`blastn`)
- Python 3

### Python standard library modules

The Python analysis code uses only the Python standard library:

- `glob`
- `multiprocessing`
- `xml.etree.ElementTree`
- `os`
- `sys`

### Reference data

Prepare the following:

- Bowtie2 host-genome index (e.g., GRCh38/hg38 human reference genome)
- NCBI BLAST nucleotide database (e.g., nt or viral RefSeq/RVDB)
- Viral and bacterial accession-to-taxid mapping files (derived from official NCBI Taxonomy dumps, e.g., nucl_gb.accession2taxid.gz)
- Viral and bacterial taxid-name/lineage mapping files (derived from NCBI Taxonomy new_taxdump.tar.gz)
- Trimmomatic adapter FASTA (e.g., TruSeq3-SE.fa)
- Trimmomatic JAR

## Project Structure

```text
.
├── pipeline.sh          # Main shell pipeline
├── config.sh            # Shell pipeline configuration
├── main.py              # Python analysis entry point
├── config.py            # Python taxonomy and output configuration
├── blast_parser.py      # BLAST XML parsing and read classification
├── taxonomy.py          # NCBI taxonomy dictionary construction
├── merge_results.py     # Merge results from parallel XML workers
├── outputs.py           # Generate summary and viral sequence files
└── parallel.py          # Multiprocessing worker helper
```

## Installation

Clone the repository and make the shell scripts executable:

```bash
git clone https://github.com/davidecardelli/blast-metagenomics-pipeline.git
cd blast-metagenomics-pipeline
chmod +x pipeline.sh
```

Install the required command-line tools using your operating system package manager or HPC software environment. Ensure `bowtie2`, `samtools`, `seqtk`, `blastn`, `java`, and `python3` are available in `PATH`.

## Configuration

### Shell pipeline: `config.sh`

Edit `config.sh` and replace all `/path/to/...` values:

| Variable | Description |
|---|---|
| `REF` | Bowtie2 host-genome index prefix |
| `DATABASE` | BLAST nucleotide database |
| `PARDIR` | Parent working directory |
| `PATH_PYTHON_FILE` | Path to `main.py` |
| `TM_PATH` | Path to the Trimmomatic JAR |
| `ADAPT` | Path to the Trimmomatic adapter FASTA |

The default input layout is:

```text
PARDIR/
└── SAMPLE_NAME/
    └── SAMPLE_NAME.fastq.gz
```

For example, the default sample `sample_01` reads from:

```text
<PARDIR>/sample_01/sample_01.fastq.gz
```

Many parameters can be overridden through environment variables:

```bash
NTHREADS=8 LENGTH_SEQTK=100 EVALUE=0.00001 ./pipeline.sh sample_01
```

Main configurable parameters include:

| Parameter | Default | Description |
|---|---:|---|
| `LINES_PER_SPLITTED` | `20000000` | FASTQ lines per chunk; must be divisible by 4 |
| `PH` | `-phred33` | FASTQ quality encoding |
| `ILLUMINACLIP` | `2:30:10` | Trimmomatic clip settings |
| `LD` | `3` | Leading quality threshold |
| `TR` | `3` | Trailing quality threshold |
| `SLW` | `4:15` | Sliding-window settings |
| `MINLEN` | `36` | Minimum read length after trimming |
| `SCOREMIN` | `L,-0.9,-0.8` | Bowtie2 score threshold |
| `LENGTH_SEQTK` | `100` | Minimum length before BLAST |
| `EVALUE` | `0.00001` | BLAST E-value threshold |
| `NUM_ALIGNMENTS` | `1` | Number of BLAST alignments retained |

### Python analysis: `config.py`

Edit `config.py` and set:

```python
VIRAL_ACC2TAXID_PATH = "/path/to/viral-accession-taxid-file"
VIRAL_TAXID_NAMES_PATH = "/path/to/viral-fullnamelineage-file"
BACTERIAL_ACC2TAXID_PATH = "/path/to/bacterial-accession-taxid-file"
BACTERIAL_TAXID_NAMES_PATH = "/path/to/bacterial-fullnamelineage-file"

BLAST_XML_DIR = "/path/to/blast_xml_dir"
SUMMARY_DIR = "/path/to/summary_dir"
VIRAL_READS_DIR = "/path/to/viral_reads_dir"

SAMPLE_NAME = "sample_00"
NUM_PROCESS = 8
```

The taxonomy files are currently expected to use pipe-separated records. Accession mappings and lineage files should contain one or more pipe-separated fields, with accession and taxid information linked to taxon names and lineages.

> [!NOTE]
> The sample names and taxonomy placeholders must be updated before running the pipeline. No external taxonomy data or reference databases are included in this repository.

## Running the Pipeline

### Full shell workflow

From the repository directory:

```bash
./pipeline.sh sample_01
```

The optional argument sets `NSAMPLE`, while the default is `sample_01`. You can also set it with an environment variable:

```bash
NSAMPLE=sample_02 ./pipeline.sh
```

For example, a SLURM environment may provide `SLURM_CPUS_PER_TASK`; `pipeline.sh` uses this value for tool threads and defaults `NCPUS_PYTHON` to the same value.

### Python analysis only

If BLAST XML files have already been generated:

```bash
python3 main.py /path/to/blast/xml/files
```

Without a command-line argument, `main.py` reads `BLAST_XML_DIR` from `config.py`.

## Pipeline Outputs

Shell processing creates the following directories under:

```text
PARDIR/<sample>/
```

| Directory | Content |
|---|---|
| `01_splitted` | FASTQ chunks |
| `02_trimmed` | Trimmomatic output |
| `03_host_aligned` | Bowtie2 SAM files |
| `04_host_filtered` | Unmapped SAM/FASTA and length-filtered FASTA |
| `05_blasted` | BLAST XML results |
| `06_resume` | Generated Python analysis summaries |
| `06_viral_reads` | Viral FASTA and read-ID files |

Python output filenames use `SAMPLE_NAME` as the prefix:

- `<sample>_summary.csv`
- `<sample>_query_ids.txt`
- `<sample>_viral_accession_summary.csv`
- `<sample>_bacterial_accession_summary.csv`
- `<sample>_unclassified_accession_summary.csv`
- `<sample>_viral_taxon_summary.csv`
- `<sample>_viral_lineage_summary.csv`
- `<sample>_bacterial_taxon_summary.csv`
- `<sample>_bacterial_lineage_summary.csv`

For each detected viral taxon, the analysis also writes:

- `<taxon>.fasta`: read IDs and query sequences
- `<taxon>.txt`: corresponding read IDs

Taxon and file names replace spaces and `/` characters with underscores.

## BLAST Hit Filtering

BLAST XML records are classified using these conditions:

- Only the primary BLAST hit (`Hit_num == 1`) is considered.
- The HSP alignment length must be at least 50% of the query read length.
- Accessions are matched against viral and bacterial taxonomy mappings.
- Unmatched accessions are reported as unclassified/unknown.
- Viral and bacterial counts are written separately by accession, taxon, and lineage label.

## Safety and Re-run Behavior

`pipeline.sh` stops if split chunks for the sample already exist. Remove old sample output directories or chunks before restarting the pipeline.

The full pipeline uses `set -euo pipefail`, so missing files or command failures stop execution.

## Limitations

- `pipeline.sh` is configured for single-end FASTQ input.
- Host filtering relies on Bowtie2 alignment and the configured host index.
- The output summary files use pipe, space, or tab-separated text rather than fully standardized CSV formatting.
- The taxonomy implementation treats the second lineage element as a lineage label/family depending on the supplied file; this behavior is described in `taxonomy.py`.
- The parallel worker helper returns task results and traceback information conceptually, but `main.py` does not currently validate or report worker success/failure tuples separately.

## License

No license is currently specified in the repository. Add a `LICENSE` file if you intend to distribute the project or accept contributions under a specific license.
