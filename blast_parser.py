#!/usr/bin/python
"""
Parses a single BLAST XML file, filters primary hits by alignment coverage relative to read length, 
classifies hits into viral, bacterial, or other, and collects counts and viral sequences.
"""
import xml.etree.ElementTree as ET
from taxonomy import get_taxonomy

def analyze_blast_xml(xml_file_path, 
                viral_acc2taxid_path, viral_taxid_names_path, 
                bacterial_acc2taxid_path, bacterial_taxid_names_path):
    """Iterates over BLAST <Iteration> read records, applies coverage and primary-hit criteria, 
    aggregates taxonomic/accession counts and viral reads, and returns summary statistics.
    """
    print ("--- START ANALYSIS ---")
    viral_accession_counts = {}
    bacterial_accession_counts = {}
    other_accession_counts = {}    
    viral_taxa_counts = {} 
    viral_taxa_sequences = {}
    bacterial_taxa_counts = {} 
    viral_family_counts = {}
    bacterial_family_counts = {}
    filtered_read_count = 0
    no_hit_read_count = 0
    total_hit_count = 0
    bacterial_read_count = 0
    unclassified_read_count = 0
    viral_read_count = 0

    print("Fetching taxonomy...")
    ( viral_accession_to_name, bacterial_accession_to_name, viral_accession_to_family, 
    bacterial_accession_to_family ) = get_taxonomy(bacterial_acc2taxid_path,
                                                               viral_acc2taxid_path,  
                                                               viral_taxid_names_path, 
                                                               bacterial_taxid_names_path)        
    print("Taxonomy ready")
    all_read_ids = []
    

    tree = ET.parse(xml_file_path) 
    root = tree.getroot()

    print("XML parsed", flush=True)
    for child in root: 
        if child.tag != "BlastOutput_iterations":
            continue 
        read_counter = 0
        for iteration_node in child: 
            read_counter += 1 
            if read_counter % 1000 == 0 : 
                print(f"Processed {read_counter} reads", flush=True)
            is_primary_hit = False 
            passes_alignment_coverage_filter = False 
            is_viral_hit = False 
            is_bacterial_hit = False
            is_other_hit = False
            has_no_hit = False
            is_classified = False
            read_id = None 
            accession_without_version = None
            read_length = int(iteration_node.findtext("Iteration_query-len"))

            for iteration_child in iteration_node: 
                if iteration_child.tag == "Iteration_query-def": 
                        read_id = iteration_child.text 
                        all_read_ids.append(read_id)
     
                elif iteration_child.tag == "Iteration_hits": 
                    if not list(iteration_child): 
                        has_no_hit = True
                        if has_no_hit: 
                            no_hit_read_count += 1 

                    for hit_node in iteration_child: 
                        for hit_children in hit_node: 
                            if hit_children.tag == "Hit_num": 
                                hit_num = hit_children.text 
                                if hit_num != "1": 
                                    continue
                                is_primary_hit = True 

                            elif hit_children.tag == "Hit_hsps": 
                                for hit_child in hit_children: 
                                    if hit_child.tag == "Hsp": 
                                        for hsp_node in hit_child: 
                                            if hsp_node.tag == "Hsp_align-len": 
                                                hsp_alignment_length = int(hsp_node.text)
                                                if (hsp_alignment_length / read_length) >= 0.5: 
                                                    passes_alignment_coverage_filter = True                                                

                            elif hit_children.tag == "Hit_def": 
                                hit_def = hit_children.text 
                                accession_without_version = hit_def.split('|')[3].split('.')[0]
                                if accession_without_version in viral_accession_to_name: 
                                    is_viral_hit = True 
                                    viral_taxon_name = viral_accession_to_name[accession_without_version]
                                        
                                elif accession_without_version in bacterial_accession_to_name:
                                    is_bacterial_hit = True
                                    bacterial_taxon_name = bacterial_accession_to_name[accession_without_version]

                                elif (accession_without_version not in bacterial_accession_to_name) and (accession_without_version not in viral_accession_to_name):
                                    is_other_hit = True
            
            iteration_child = iteration_node.find("Iteration_hits")
            if is_primary_hit and passes_alignment_coverage_filter: 
                    if iteration_child.tag == "Iteration_hits":
                        if not list(iteration_child):
                            pass
                        else: 
                            total_hit_count += 1 

                        for hit_node in iteration_child: 
                            for hit_children in hit_node: 
                                if hit_children.tag == "Hit_hsps": 
                                    for hit_child in hit_children: 
                                        if hit_child.tag == "Hsp": 
                                            for hsp_node in hit_child: 
                                                if hsp_node.tag == "Hsp_qseq":
                                                    if not is_classified:
                                                        filtered_read_count += 1

                                                    if is_viral_hit and not is_classified:
                                                        read_sequence = hsp_node.text 
                                                        viral_taxon_name = (viral_accession_to_name[accession_without_version])
                                                        sanitized_taxon_name = (viral_accession_to_name[accession_without_version]).replace(" ", "_").replace("/", "_")
                                                        viral_family_name = (viral_accession_to_family[accession_without_version])
                                                        viral_taxa_counts.setdefault(viral_taxon_name, []).append((read_id, read_sequence))
                                                        viral_taxa_sequences.setdefault(sanitized_taxon_name, []).append((read_id, read_sequence))
                                                        viral_family_counts.setdefault(viral_family_name, []).append((read_id, read_sequence))
                                                        viral_accession_counts.setdefault(accession_without_version, []).append((read_id, read_sequence))
                                                        viral_read_count +=1
                                                        is_classified = True

                                                    elif is_bacterial_hit and not is_classified:
                                                        read_sequence = hsp_node.text 
                                                        bacterial_taxon_name = (bacterial_accession_to_name[accession_without_version])
                                                        bacterial_family_name = (bacterial_accession_to_family[accession_without_version])
                                                        bacterial_taxa_counts.setdefault(bacterial_taxon_name, []).append((read_id, read_sequence))
                                                        bacterial_family_counts.setdefault(bacterial_family_name, []).append((read_id,read_sequence))
                                                        bacterial_accession_counts.setdefault(accession_without_version, []).append((read_id,read_sequence))
                                                        bacterial_read_count +=1
                                                        is_classified = True

                                                    elif is_other_hit and not is_classified:
                                                        read_sequence = hsp_node.text 
                                                        other_accession_counts.setdefault(accession_without_version, []).append((read_id,read_sequence))
                                                        unclassified_read_count += 1
                                                        is_classified = True
    print("--- ANALYSIS FINISHED ---")
    return  ( all_read_ids, filtered_read_count, no_hit_read_count, total_hit_count, bacterial_read_count, viral_read_count, 
             unclassified_read_count, viral_accession_counts, bacterial_accession_counts, other_accession_counts, viral_taxa_counts, 
             bacterial_taxa_counts, viral_family_counts, bacterial_family_counts, viral_taxa_sequences )                                                     

if __name__ == "__main__":
    from config import BLAST_XML_DIR, VIRAL_ACC2TAXID_PATH, VIRAL_TAXID_NAMES_PATH, BACTERIAL_TAXID_NAMES_PATH, BACTERIAL_ACC2TAXID_PATH

    results = analyze_blast_xml( BLAST_XML_DIR, VIRAL_ACC2TAXID_PATH, VIRAL_TAXID_NAMES_PATH, BACTERIAL_ACC2TAXID_PATH, BACTERIAL_TAXID_NAMES_PATH )

    (   all_read_ids,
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
        viral_taxa_sequences,
    ) = results

    print(f"Total reads: {len(all_read_ids)}")
    print(f"Reads with hits: {total_hit_count}")
    print(f"Reads passing filters: {filtered_read_count}")
    print(f"Viral reads: {viral_read_count}")
    print(f"Bacterial reads: {bacterial_read_count}")
    print(f"Other reads: {unclassified_read_count}")
    print(f"No-hit reads: {no_hit_read_count}")
    print("--- ANALYSIS FINISHED ---")
