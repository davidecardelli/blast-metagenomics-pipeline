#!/usr/bin/python

# --- NCBI taxonomy files (accession -> taxid mapping and lineage/taxon names) ---
# Replace these placeholder paths with the actual files on your machine or cluster.
VIRAL_ACC2TAXID_PATH = "/path/to/ID_e_taxonomy_da_NCBI_soloViruses_2019.txt"
VIRAL_TAXID_NAMES_PATH = "/path/to/fullnamelineage_onlyVIRUS.dmp"
BACTERIAL_ACC2TAXID_PATH = "/path/to/ID_e_taxonomy_da_NCBI_soloBacteria_2019.txt"
BACTERIAL_TAXID_NAMES_PATH = "/path/to/fullnamelineage_onlyBacteria.dmp"

# --- Input and output directories ---
# BLAST_XML_DIR: folder containing input BLAST .xml files
# SUMMARY_DIR: folder where summary tables and read ID lists are written
# VIRAL_READS_DIR: folder where per-taxon viral FASTA and read ID files are written
BLAST_XML_DIR = "/path/to/blast_xml_dir"
SUMMARY_DIR = "/path/to/summary_dir"
VIRAL_READS_DIR = "/path/to/viral_reads_dir"

# --- Run parameters ---
# SAMPLE_NAME: prefix used in generated output filenames
SAMPLE_NAME = "sample_00"
# NUM_PROCESS: number of worker processes (check available RAM before increasing)
NUM_PROCESS = 8