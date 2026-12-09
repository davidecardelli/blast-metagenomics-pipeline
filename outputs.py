#!/usr/bin/python
"""
Writes sample summary tables, read ID lists, accession and taxon/lineage CSV summaries, 
and per-taxon viral FASTA and read-ID files.
"""
import os 



def write_outputs(summary_dir, 
                  viral_reads_dir, 
                  sample_name, 
                  total_query_def_list, 
                  total_filtered_read_count, 
                  total_no_hit_read_count, 
                  total_total_hit_count, 
                  total_bacterial_read_count, 
                  total_viral_read_count, 
                  total_unclassified_read_count,  
                  total_viral_accession_counts, 
                  total_bacterial_accession_counts, 
                  total_other_accession_counts, 
                  total_viral_taxa_counts, 
                  total_bacterial_taxa_counts, 
                  total_viral_family_counts, 
                  total_bacterial_family_counts, 
                  total_viral_taxa_sequences
               ):
    """
    Ensures output directories exist and writes all summary reports plus per-taxon 
    viral .fasta and .txt files for the given sample."""
    print("Writing outputs...")
    report_prefix = os.path.join(summary_dir, sample_name)
    query_ids_path = f"{report_prefix}_query_ids.txt"
    viral_accession_summary_path = f"{report_prefix}_viral_accession_summary.csv"
    bacterial_accession_summary_path = f"{report_prefix}_bacterial_accession_summary.csv"
    unclassified_accession_summary_path = f"{report_prefix}_unclassified_accession_summary.csv"
    viral_taxon_summary_path = f"{report_prefix}_viral_taxon_summary.csv"
    viral_lineage_summary_path = f"{report_prefix}_viral_lineage_summary.csv"
    bacterial_taxon_summary_path = f"{report_prefix}_bacterial_taxon_summary.csv"
    bacterial_lineage_summary_path = f"{report_prefix}_bacterial_lineage_summary.csv"
    sample_summary_path = f"{report_prefix}_summary.csv"



    os.makedirs(viral_reads_dir, exist_ok=True)
    os.makedirs(summary_dir, exist_ok=True)

    num_reads = len(total_query_def_list)
    with open(sample_summary_path, "w") as f:
        f.write(f"SampleNumb, numreads, filtered_read_count, no_hit_read_count, total_hit_count, bacterial_read_count, viral_read_count, unclassified_read_count\n{sample_name}, {num_reads}, {total_filtered_read_count}, {total_no_hit_read_count}, {total_total_hit_count}, {total_bacterial_read_count}, {total_viral_read_count}, {total_unclassified_read_count}\n") 

    with open(query_ids_path, "w") as f:
        for query in total_query_def_list:
            f.write(f"{query}\n")
    
    with open(viral_accession_summary_path, "w") as f:
        for acc,seqs in sorted(total_viral_accession_counts.items(), key=lambda x: len(x[1]), reverse=True):
            f.write(f"{len(seqs)}|Viral|{acc}\n")

    with open(bacterial_accession_summary_path, "w") as f:
        for acc,seqs in sorted(total_bacterial_accession_counts.items(), key=lambda x: len(x[1]), reverse=True):
            f.write(f"{len(seqs)}|Bacterial|{acc}\n")

    with open(unclassified_accession_summary_path, "w") as f:
        for acc,seqs in sorted(total_other_accession_counts.items(), key=lambda x: len(x[1]), reverse=True):
            f.write(f"{len(seqs)}|Unknown|{acc}\n")
    
    with open(viral_taxon_summary_path, "w") as f: 
        for viral_taxon_name, seqs in sorted(total_viral_taxa_counts.items(), key=lambda x: len(x[1]), reverse=True):
            f.write(f"{viral_taxon_name}    {len(seqs)}\n" ) 

    with open(bacterial_taxon_summary_path, "w") as f: 
        for bacterial_taxon_name, seqs in sorted(total_bacterial_taxa_counts.items(), key=lambda x: len(x[1]), reverse=True):
            f.write(f"{bacterial_taxon_name}    {len(seqs)}\n" )       

    with open(viral_lineage_summary_path, "w") as f: 
        for viral_family_name, seqs in sorted(total_viral_family_counts.items(), key=lambda x: len(x[1]), reverse=True):
            f.write(f"{viral_family_name}    {len(seqs)}\n")
        
    with open(bacterial_lineage_summary_path, "w") as f: 
        for bacterial_family_name, seqs in sorted(total_bacterial_family_counts.items(), key=lambda x: len(x[1]), reverse=True):
            f.write(f"{bacterial_family_name}    {len(seqs)}\n")
    print("Summary files written", flush=True)
    for name, seqs in total_viral_taxa_sequences.items():
        viral_fasta_path = os.path.join(viral_reads_dir, f"{name}.fasta")
        viral_read_ids_path = os.path.join(viral_reads_dir, f"{name}.txt")

        with open(viral_fasta_path, "w") as f:
            for read_id, read_sequence in seqs:
                f.write(f">{read_id}\n{read_sequence}\n")

        with open(viral_read_ids_path, "w") as f:
            for read_id, read_sequence in seqs:
                f.write(f"{read_id}\n")
    print("--- OUTPUT FILES GENERATED ---")

