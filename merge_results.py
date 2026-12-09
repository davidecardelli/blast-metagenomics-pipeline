"""
Aggregates per-file result tuples returned by analyze_blast_xml into combined sample-level counts, 
read IDs, and viral sequence collections.
"""

def merge_results(results_list):
    """Sums read and hit counters, concatenates read IDs, and merges accession, taxon, family,
    and viral sequence dictionaries across all processed XML files."""
    print("Merging results", flush=True)
    total_filtered_read_count = 0
    total_no_hit_read_count = 0
    total_total_hit_count = 0
    total_bacterial_read_count = 0
    total_viral_read_count = 0
    total_unclassified_read_count = 0 
    total_query_def_list = []
    total_viral_accession_counts = {}
    total_bacterial_accession_counts = {}
    total_other_accession_counts = {}
    total_viral_taxa_counts = {}
    total_bacterial_taxa_counts = {}
    total_viral_family_counts = {}
    total_bacterial_family_counts = {}
    total_viral_taxa_sequences = {}

    for results in results_list: 
        (all_read_ids, 
        filtered_read_count, 
        no_hit_read_count, 
        total_hit_count, 
        bacterial_read_count, 
        viral_read_count, 
        unclassified_read_count, 
        viral_accession_counts, 
        bacterial_accession_counts, 
        other_accession_counts, 
        viral_taxa_counts, 
        bacterial_taxa_counts, 
        viral_family_counts, 
        bacterial_family_counts, 
        viral_taxa_sequences) = results   

        total_filtered_read_count += filtered_read_count
        total_no_hit_read_count += no_hit_read_count
        total_total_hit_count += total_hit_count
        total_bacterial_read_count += bacterial_read_count
        total_viral_read_count += viral_read_count
        total_unclassified_read_count += unclassified_read_count

        total_query_def_list.extend(all_read_ids)

        for k, v in viral_accession_counts.items():
            total_viral_accession_counts.setdefault(k, []).extend(v)

        for k, v in bacterial_accession_counts.items():
            total_bacterial_accession_counts.setdefault(k, []).extend(v)
        
        for k, v in other_accession_counts.items():
            total_other_accession_counts.setdefault(k, []).extend(v)

        for k, v in viral_taxa_counts.items():
            total_viral_taxa_counts.setdefault(k, []).extend(v)

        for k, v in bacterial_taxa_counts.items():
            total_bacterial_taxa_counts.setdefault(k, []).extend(v)

        for k, v in bacterial_family_counts.items():
            total_bacterial_family_counts.setdefault(k, []).extend(v)

        for k, v in viral_family_counts.items():
            total_viral_family_counts.setdefault(k, []).extend(v)

        for k,v in viral_taxa_sequences.items():
            total_viral_taxa_sequences.setdefault(k, []).extend(v)

    print("Merge completed", flush=True)
    return (total_query_def_list, 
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
            total_viral_taxa_sequences)
