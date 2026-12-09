#!/usr/bin/python
""" 
Entry point of the BLAST XML analysis pipeline: discovers .xml files, dispatches parsing tasks to worker processes, 
collects results or errors, merges partial outputs, and writes final summary and viral read files.
"""
import glob
from  multiprocessing import Process, Queue, freeze_support
import os
import sys

from config import (BACTERIAL_ACC2TAXID_PATH,
    BACTERIAL_TAXID_NAMES_PATH,
    BLAST_XML_DIR,
    NUM_PROCESS,
    SAMPLE_NAME,
    SUMMARY_DIR,
    VIRAL_ACC2TAXID_PATH,
    VIRAL_READS_DIR,
    VIRAL_TAXID_NAMES_PATH,
)
from blast_parser import analyze_blast_xml
from merge_results import merge_results
from outputs import write_outputs
from parallel import worker


def main():
    """Orchestrates file discovery, multiprocessing queues, worker lifecycle, error reporting, result merging, and output generation."""
    blast_xml_dir = sys.argv[1] if len(sys.argv) > 1 else BLAST_XML_DIR
    xml_files = sorted(glob.glob(os.path.join(blast_xml_dir, "*.xml")))
    if not xml_files:
        raise FileNotFoundError(f"No file .xml found in: {blast_xml_dir}")

    
    processes = []
    TASKS = []

    task_queue = Queue()
    done_queue = Queue()

    for xml_path in xml_files:
        if xml_path.endswith(".xml"):
            TASKS.append((analyze_blast_xml, (xml_path,
                                              VIRAL_ACC2TAXID_PATH, 
                                              VIRAL_TAXID_NAMES_PATH, 
                                              BACTERIAL_ACC2TAXID_PATH,
                                              BACTERIAL_TAXID_NAMES_PATH)))

    for task in TASKS: 
        task_queue.put(task)

    for _ in range(NUM_PROCESS):
        p = Process(target=worker, args=(task_queue, done_queue))
        p.start()
        processes.append(p)
        print("Process worker started", flush=True)


    results_list = []
    print("Attending results from done_queue...", flush=True)
    for i in range(len(TASKS)):
        results_list.append(done_queue.get())
        print("Exit received", flush=True)

    for i in range(NUM_PROCESS):
        task_queue.put('STOP')
    for p in processes:
        p.join()


    print("--- MERGE STEP ---")
    merged = merge_results(results_list)
    print("--- WRITE OTUPUT STEP ---")

    write_outputs(
        SUMMARY_DIR,
        VIRAL_READS_DIR,
        SAMPLE_NAME,
        *merged,
    )


if __name__ == "__main__":
    main()