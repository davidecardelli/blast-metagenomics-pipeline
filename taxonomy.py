#!/usr/bin/python
"""Reading of the taxonomy files and creation of the accession -> name / family dictionaries.

Functions moved unchanged from the original script:
    load_taxid_names, load_accession_to_taxid, build_accession_lookups, get_taxonomy, extract_accession
"""
from config import ( VIRAL_ACC2TAXID_PATH,  VIRAL_TAXID_NAMES_PATH, 
                    BACTERIAL_ACC2TAXID_PATH, BACTERIAL_TAXID_NAMES_PATH )
# Cache of the taxonomy dictionaries, so that they are built ONCE per process instead of once per XML file.
# The main process fills it before starting the workers; on Linux the workers inherit it (fork).
_TAXA_CACHE = {}
# ============================================================
# Reading taxonomy files and dictionary creation
# ============================================================
def load_taxid_names(bacterial_taxid_names_path, viral_taxid_names_path):
    """Read the two "taxid | name | lineage" files.
 
    Returns four dictionaries:
        viral_taxid_to_name / bacterial_taxid_to_name        taxid -> taxon name
        viral_taxid_to_family / bacterial_taxid_to_family  taxid -> "family" name (see NOTE below)
    (The "acc_" prefix in the names is historical: the keys are TAXIDs, not accessions.)"""
    viral_taxid_to_name = {}
    bacterial_taxid_to_name = {}
    viral_taxid_to_family = {}
    bacterial_taxid_to_family = {}
 
    # ---------- viral file ----------
    with open(viral_taxid_names_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            # Split on "|" and drop empty fields: [taxid, name, lineage]
            fields = [c.strip() for c in line.split("|") if c.strip()]
            if len(fields) < 2:
                continue
            viral_taxid = fields[0]                      # NCBI taxid
            viral_raw_name = fields[1]                # taxon name
            # Lineage may be empty (e.g. the root taxon): the original raised IndexError here.
            viral_fam_raw_name = fields[2] if len(fields) > 2 else ""
 
            # Dictionary taxid -> taxon name
            viral_names = [viral_name.strip() for viral_name in viral_raw_name.split("\t") if viral_name.strip()]
            for viral_name in viral_names:
                viral_taxid_to_name[viral_taxid] = viral_name
 
            # Dictionary taxid -> "family". The lineage is "A; B; C; ...": the 2nd element is taken.
            # NOTE: in NCBI fullnamelineage the 2nd element is usually a high rank (e.g. a realm such as
            # "Riboviria"), not a family. If you want real families use rankedlineage.dmp (it has a family
            # column) or a tool such as TaxonKit. Behaviour kept as in the original script.
            lineage_parts = [c.strip() for c in viral_fam_raw_name.split(";") if c.strip()]
            if len(lineage_parts) > 1:
                viral_family_name = lineage_parts[1]
            else:
                viral_family_name = viral_name          # lineage too short: fall back to the taxon name
            viral_taxid_to_family[viral_taxid] = viral_family_name
 
    # ---------- bacterial file (same layout) ----------
    with open(bacterial_taxid_names_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            fields = [c.strip() for c in line.split("|") if c.strip()]
            if len(fields) < 2:
                continue
            bacterial_taxid = fields[0]
            nome_raw_Bacterial = fields[1]
            nome_raw_Bacterial_Fam = fields[2] if len(fields) > 2 else ""
 
            # Dictionary taxid -> taxon name
            nomi_Bacterial = [nome_Bacterial.strip() for nome_Bacterial in nome_raw_Bacterial.split("\t") if nome_Bacterial.strip()]
            for nome_Bacterial in nomi_Bacterial:
                bacterial_taxid_to_name[bacterial_taxid] = nome_Bacterial
 
            # Dictionary taxid -> "family".
            # NOTE: for bacteria the lineage starts with "cellular organisms; Bacteria; ...", so the 2nd
            # element is "Bacteria" (the domain). Also the length test (> 2) differs from the viral one (> 1).
            # Behaviour kept as in the original script.
            lineage_parts = [c.strip() for c in nome_raw_Bacterial_Fam.split(";") if c.strip()]
            if len(lineage_parts) > 2:
                bacterial_family_name = lineage_parts[1]
            else:
                bacterial_family_name = nome_Bacterial
            bacterial_taxid_to_family[bacterial_taxid] = bacterial_family_name
 
    return viral_taxid_to_name, bacterial_taxid_to_name, viral_taxid_to_family, bacterial_taxid_to_family
 
def load_accession_to_taxid(bacterial_acc2taxid_path, viral_acc2taxid_path):
    """Read the two "accession | taxid" files.
    Returns viral_accession_to_taxid, bacterial_accession_to_taxid: dictionaries accession (no version) -> taxid.
    (Despite the comments in the original script, the FIRST field is the accession and the SECOND the taxid.)"""
    viral_accession_to_taxid = {}
    bacterial_accession_to_taxid = {}
 
    with open(viral_acc2taxid_path, "r") as f:
        for line in f:
            fields = [c.strip() for c in line.split("|") if c.strip()]
            if len(fields) >= 2:
                acc_raw_Viral = fields[0]             # accession(s)
                viral_taxid = fields[1]                  # taxid
                # A field may contain several accessions separated by tabs: one entry for each.
                accs_Viral = [acc_Viral.strip() for acc_Viral in acc_raw_Viral.split("\t") if acc_Viral.strip()]
                for acc_Viral in accs_Viral:
                    viral_accession_to_taxid[acc_Viral] = viral_taxid
 
    with open(bacterial_acc2taxid_path, "r") as f:
        for line in f:
            fields = [c.strip() for c in line.split("|") if c.strip()]
            if len(fields) >= 2:
                acc_raw_Bacterial = fields[0]
                bacterial_taxid = fields[1]
                accs_Bacterial = [acc_Bacterial.strip() for acc_Bacterial in acc_raw_Bacterial.split("\t") if acc_Bacterial.strip()]
                for acc_Bacterial in accs_Bacterial:
                    bacterial_accession_to_taxid[acc_Bacterial] = bacterial_taxid
 
    return viral_accession_to_taxid, bacterial_accession_to_taxid
 
def build_accession_lookups(bacterial_acc2taxid_path, viral_acc2taxid_path, viral_taxid_names_path, bacterial_taxid_names_path):
    """Join accession->taxid with taxid->name/family.
 
    Returns four dictionaries keyed by ACCESSION (without version):
        viral_accession_to_name / bacterial_accession_to_name        accession -> taxon name
        viral_accession_to_family / bacterial_accession_to_family  accession -> "family" name"""
    viral_accession_to_name = {}
    bacterial_accession_to_name = {}
    viral_accession_to_family = {}
    bacterial_accession_to_family = {}
 
    viral_accession_to_taxid, bacterial_accession_to_taxid = load_accession_to_taxid(bacterial_acc2taxid_path, viral_acc2taxid_path)
    viral_taxid_to_name, bacterial_taxid_to_name, viral_taxid_to_family, bacterial_taxid_to_family = load_taxid_names(
        bacterial_taxid_names_path, viral_taxid_names_path)
 
    # accession -> taxon name (viruses)
    for acc_Viral, viral_taxid in viral_accession_to_taxid.items():
        if viral_taxid in viral_taxid_to_name:
            viral_accession_to_name[acc_Viral] = viral_taxid_to_name[viral_taxid]
 
    # accession -> family (viruses)
    for acc_Viral, viral_taxid in viral_accession_to_taxid.items():
        if viral_taxid in viral_taxid_to_family:
            viral_accession_to_family[acc_Viral] = viral_taxid_to_family[viral_taxid]
 
    # accession -> taxon name (bacteria)
    for acc_Bacterial, bacterial_taxid in bacterial_accession_to_taxid.items():
        if bacterial_taxid in bacterial_taxid_to_name:
            bacterial_accession_to_name[acc_Bacterial] = bacterial_taxid_to_name[bacterial_taxid]
 
    # accession -> family (bacteria)
    for acc_Bacterial, bacterial_taxid in bacterial_accession_to_taxid.items():
        if bacterial_taxid in bacterial_taxid_to_family:
            bacterial_accession_to_family[acc_Bacterial] = bacterial_taxid_to_family[bacterial_taxid]
    
    print("Taxonomy files loaded")
    return viral_accession_to_name, bacterial_accession_to_name, viral_accession_to_family, bacterial_accession_to_family
 
def get_taxonomy(bacterial_acc2taxid_path, viral_acc2taxid_path, viral_taxid_names_path, bacterial_taxid_names_path):
    """Return build_accession_lookups(...) results, computing them only the first time for a given set of files."""
    key = (bacterial_acc2taxid_path, viral_acc2taxid_path, viral_taxid_names_path, bacterial_taxid_names_path)
    if key not in _TAXA_CACHE:
        print("Loading taxonomy files ...", flush=True)
        _TAXA_CACHE[key] = build_accession_lookups(*key)
    return _TAXA_CACHE[key]

if __name__ == "__main__":

    (
        viral_accession_to_name,
        bacterial_accession_to_name,
        viral_accession_to_family,
        bacterial_accession_to_family,
    ) = get_taxonomy(
        BACTERIAL_ACC2TAXID_PATH,
        VIRAL_ACC2TAXID_PATH,
        VIRAL_TAXID_NAMES_PATH,
        BACTERIAL_TAXID_NAMES_PATH,
    )

    print("\n=== TAXONOMY TEST ===")
    print("viral_accession_to_name:", len(viral_accession_to_name))
    print("bacterial_accession_to_name:", len(bacterial_accession_to_name))
    print("viral_accession_to_family:", len(viral_accession_to_family))
    print("bacterial_accession_to_family:", len(bacterial_accession_to_family))
