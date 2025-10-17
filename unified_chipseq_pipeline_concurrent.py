"""
Author: Vansh
Date: 16-10-2025
Description: 
    Unified pipeline to fetch ENCODE TF ChIP-seq data, download desired BED files,
    organize them into structured folders, and generate peak sets with FASTA sequences
    with concurrent processing and organizing which downloads, processes and organizes files simultaneously.
"""

import argparse
import requests
import os
import csv
import gzip
import shutil
import logging
import time
import pandas as pd
from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pysam
import multiprocessing as mp
import threading
import queue
from queue import Queue


# Configuration 

TOP_PEAKS = [5000, 1000, 500]
WINDOW_SIZES = [100, 200, 500, 1000]
ALLOWED_CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']

REQUIRED_FOLDERS = [
    "top1000_1000bp", "top1000_500bp", "top5000_100bp", "top500_1000bp",
    "top500_500bp", "top1000_100bp", "top5000_200bp", "top500_100bp",
    "top1000_200bp", "top5000_1000bp", "top5000_500bp", "top500_200bp"
]


# Step 1: Fetch Tfs and Cell Lines from ENCODE Portal 

class EncodeFetcher:
    BASE_URL = "https://www.encodeproject.org/search/"
    HEADERS = {"accept": "application/json"}

    def __init__(self, organism="Homo sapiens"):
        self.organism = organism
        self.data = None
    
    def fetch_experiments(self):
        """Fetch all TF ChIP-seq experiments for the organism
        with the below specified parameters."""
        params = {
            "type": "Experiment",
            "assay_title": "TF ChIP-seq",
            "replicates.library.biosample.donor.organism.scientific_name": self.organism,
            "status": "released",
            "limit": "all",
            "format": "json",
        }

        logging.info("Fetching ENCODE experiments...")
        response = requests.get(self.BASE_URL, headers=self.HEADERS, params=params)
        response.raise_for_status()
        self.data = response.json()
        logging.info(f"Fetched {len(self.data.get('@graph', []))} experiments.")

    def extract_unique_tfs(self):
        """Extract unique transcription factor (TF) names 
        from the fetched experiments data."""
        if not self.data:
            raise ValueError("Data not fetched yet. Call fetch_experiments() first.")

        tf_names = {
            exp["target"]["label"]
            for exp in self.data.get("@graph", [])
            if exp.get("target") and "label" in exp["target"]
        }
        logging.info(f"Extracted {len(tf_names)} unique TF names.")
        return sorted(tf_names)

    @staticmethod
    def debug_encode_structure():
        """Debug ENCODE JSON structure for TF ChIP-seq Cell Lines data."""
        url = (
            "https://www.encodeproject.org/chip-seq-matrix/"
            "?type=Experiment&replicates.library.biosample.donor.organism.scientific_name=Homo%20sapiens"
            "&assay_title=TF%20ChIP-seq&status=released&format=json"
        )

        try:
            response = requests.get(url)
            response.raise_for_status()
            return response.json()
        except Exception as e:
            logging.error(f"Error fetching debug structure: {e}")
            return None

    @staticmethod
    def extract_cell_lines_robust(data):
        """Extract cell lines using a deep search approach from the fetched json."""
        def find_cell_lines_deep(obj, path=""):
            found = []
            if isinstance(obj, dict):
                if (
                    obj.get("key") == "cell line"
                    and "biosample_ontology.term_name" in obj
                    and isinstance(obj["biosample_ontology.term_name"], dict)
                    and "buckets" in obj["biosample_ontology.term_name"]
                ):
                    term_buckets = obj["biosample_ontology.term_name"]["buckets"]
                    if isinstance(term_buckets, list):
                        for bucket in term_buckets:
                            if isinstance(bucket, dict) and "key" in bucket:
                                found.append(bucket["key"])
                for key, value in obj.items():
                    found.extend(find_cell_lines_deep(value, f"{path}.{key}" if path else key))
            elif isinstance(obj, list):
                for i, item in enumerate(obj):
                    found.extend(find_cell_lines_deep(item, f"{path}[{i}]"))
            return found

        return find_cell_lines_deep(data)

    @staticmethod
    def save_to_csv(filename, data, headers=None, metadata=None):
        """Save list of data to CSV with optional headers and metadata."""
        logging.info(f"Saving data to {filename}...")
        with open(filename, "w", newline="") as f:
            writer = csv.writer(f)
            if metadata:
                for key, value in metadata.items():
                    writer.writerow([key, value])
                writer.writerow([])
            if headers:
                writer.writerow(headers)
            for item in data:
                writer.writerow([item])
        logging.info(f"Saved {len(data)} records to {filename}")


# Step 2: Download BED Files from ENCODE 

class EncodeBedDownloader:
    BASE_API_URL = "https://www.encodeproject.org"

    def __init__(self, threads: int = 24, output_dir: str = "./downloaded_files"):
        """
        Initialize the downloader.

        Args:
            threads (int): Number of concurrent download threads.
            output_dir (str): Base directory to save downloaded files.
        """
        self.threads = threads
        self.output_dir = output_dir
        os.makedirs(self.output_dir, exist_ok=True)

    def search_experiments(self, target_label: str, biosample_term_name: str) -> list:
        """Search ENCODE for experiments matching the Transcription Factor
          and Cell line with below specified parameters."""
        params = {
            "type": "Experiment",
            "target.label": target_label,
            "biosample_ontology.term_name": biosample_term_name,
            "assay_title": "TF ChIP-seq",
            "biosample_ontology.classification": "cell line",
            "format": "json"
        }
        response = requests.get(f"{self.BASE_API_URL}/search/", params=params)
        if response.status_code != 200:
            logging.warning(f"No results found for TF: {target_label}, Cell line: {biosample_term_name}")
            return []
        data = response.json()
        return [item["accession"] for item in data.get("@graph", [])]

    

# Step 3: Process BED Files and Generate Peak Sets

class BedProcessor:
    """Process BED files to generate peak sets and FASTA sequences."""

    def __init__(self, base_dir: str, chrom_sizes_file: str, hg19_fasta: str, hg38_fasta: str):
        
        self.base_dir = base_dir

        chrom_sizes_df = pd.read_excel(chrom_sizes_file)
        self.hg19_sizes = dict(zip(chrom_sizes_df['chr'], chrom_sizes_df['hg19']))
        self.hg38_sizes = dict(zip(chrom_sizes_df['chr'], chrom_sizes_df['hg38']))

        self.genome_fastas = {
            "hg19": hg19_fasta,
            "GRCh38": hg38_fasta,
            "hg38": hg38_fasta
        }

    def get_genome_assembly_from_encode(self, accession):
        """Fetch genome assembly metadata from ENCODE."""
        url = f"https://www.encodeproject.org/files/{accession}/?format=json"
        headers = {"accept": "application/json"}
        r = requests.get(url, headers=headers)
        if r.status_code != 200:
            raise ValueError(f"Failed to fetch metadata for {accession} ({r.status_code})")
        data = r.json()
        return data.get("assembly", None)
    
    def sort_bed_by_score(self, bed_gz_path):
        """Sort BED file by 5th column (score) in descending order."""
        sorted_path = bed_gz_path.replace(".bed.gz", "_sorted.bed")
        
        # Skip if already sorted
        if os.path.exists(sorted_path):
            logging.info(f"Sorted file already exists: {sorted_path}")
            return sorted_path
            
        with gzip.open(bed_gz_path, "rt") as f:
            lines = [line.strip().split("\t") for line in f if line[0] != "#"]

        # Sort by score descending
        lines = sorted(lines, key=lambda x: float(x[4]), reverse=True)

        with open(sorted_path, "w") as f:
            for l in lines:
                if l[0] in ALLOWED_CHROMS:
                    f.write("\t".join(l) + "\n")
        return sorted_path

    def select_top_candidates(self, sorted_bed):
        """Select top candidate peaks from sorted BED file."""
        with open(sorted_bed) as f:
            candidates = [line.strip().split("\t") for line in f if line[0] != "#"]
        return candidates

    def generate_peak_sets(self, sorted_bed, genome, chrom_sizes):
        """Generate peak sets and FASTA files for different window sizes."""
        fasta = pysam.FastaFile(genome)
        candidates = self.select_top_candidates(sorted_bed)

        for n in TOP_PEAKS:
            # Write top N peaks BED
            subset_path = sorted_bed.replace("_sorted.bed", f"_top{n}.bed")
            with open(subset_path, "w") as f:
                for l in candidates[:n]:
                    f.write("\t".join(l) + "\n")

            # Expand to different window sizes
            for win in WINDOW_SIZES:
                seq_records = []
                expanded_bed = subset_path.replace(".bed", f"_{win}bp.bed")
                expanded_fa = expanded_bed.replace(".bed", ".fa")

                # Skip if already exists
                if os.path.exists(expanded_bed) and os.path.exists(expanded_fa):
                    logging.info(f"Peak set already exists: {expanded_bed}")
                    continue

                with open(expanded_bed, "w") as bedout:
                    written = 0
                    idx = 0
                    total_candidates = len(candidates)

                    while written < n and idx < total_candidates:
                        l = candidates[idx]
                        chrom, start, end = l[0], int(l[1]), int(l[2])

                        center = (start + end) // 2
                        new_start = center - win // 2
                        new_end = center + win // 2

                        # Skip out-of-bounds
                        if new_start < 0 or new_end > chrom_sizes.get(chrom, 0):
                            idx += 1
                            continue

                        seq = fasta.fetch(chrom, new_start, new_end).upper()
                        if "N" in seq:
                            idx += 1
                            continue  # Skip sequences with N

                        # Write BED and sequence
                        bedout.write(f"{chrom}\t{new_start}\t{new_end}\n")
                        seq_records.append(SeqRecord(Seq(seq),
                                                     id=f"{chrom}:{new_start}-{new_end}",
                                                     description=""))
                        written += 1
                        idx += 1

                # Write FASTA
                with open(expanded_fa, "w") as fout:
                    for rec in seq_records[:n]:
                        fout.write(f">{rec.id}\n{str(rec.seq)}\n")

    def process_file(self, bed_gz):
        """Process a single BED.gz file."""
        try:
            logging.info(f"[PID {os.getpid()}] Processing {bed_gz} ...")
            accession = os.path.basename(bed_gz).split(".")[0]

            assembly = self.get_genome_assembly_from_encode(accession)
            if assembly not in self.genome_fastas:
                raise ValueError(f"Unknown assembly {assembly} for {accession}")

            genome = self.genome_fastas[assembly]
            chrom_sizes = self.hg19_sizes if assembly == "hg19" else self.hg38_sizes

            logging.info(f"[PID {os.getpid()}] {accession} uses {assembly}")
            sorted_bed = self.sort_bed_by_score(bed_gz)
            self.generate_peak_sets(sorted_bed, genome, chrom_sizes)

        except Exception as e:
            logging.error(f"[PID {os.getpid()}] ERROR processing {bed_gz}: {e}")



# Step 4: Organize Files into Folder Structure

class ExperimentOrganizer:
    """
    Organizes experiment files (.bed and .fa) into predefined folders
    based on filename patterns, moving files and adding '_pos' suffix.
    """

    def __init__(self, base_dir: str):
        self.base_dir = Path(base_dir)
        if not self.base_dir.exists():
            logging.error(f"Base directory does not exist: {self.base_dir}")
            raise FileNotFoundError(f"Base directory does not exist: {self.base_dir}")

    def create_required_folders(self, experiment_path: Path):
        """Ensure all required folders exist in the experiment folder."""
        for folder in REQUIRED_FOLDERS:
            folder_path = experiment_path / folder
            folder_path.mkdir(parents=True, exist_ok=True)
            logging.debug(f"Ensured folder exists: {folder_path}")

    def add_pos_suffix(self, file_path: Path):
        """Rename a file to include '_pos' before the extension if not already present."""
        if not file_path.stem.endswith("_pos"):
            new_name = file_path.stem + "_pos" + file_path.suffix
            new_path = file_path.parent / new_name
            file_path.rename(new_path)
            logging.info(f"Renamed {file_path.name} -> {new_name}")
            return new_path
        return file_path

    def move_file_to_folder(self, file_path: Path, experiment_path: Path):
        """
        Move a file into the corresponding folder based on its name, 
        adding '_pos' suffix if not already present.
        """
        for folder in REQUIRED_FOLDERS:
            if folder in file_path.name:
                dest_folder = experiment_path / folder

                # Check if _pos version already exists
                bed_exists = any(f.stem.endswith("_pos") and f.suffix == ".bed" for f in dest_folder.iterdir())
                fa_exists = any(f.stem.endswith("_pos") and f.suffix == ".fa" for f in dest_folder.iterdir())

                # Move BED if needed
                if file_path.suffix == ".bed" and not bed_exists:
                    dest_path = dest_folder / (file_path.stem + "_pos" + file_path.suffix)
                    shutil.move(str(file_path), dest_path)
                    logging.info(f"Moved BED: {file_path.name} -> {dest_folder.name}/{dest_path.name}")
                    return

                # Move FA if needed
                if file_path.suffix == ".fa" and not fa_exists:
                    dest_path = dest_folder / (file_path.stem + "_pos" + file_path.suffix)
                    shutil.move(str(file_path), dest_path)
                    logging.info(f"Moved FA: {file_path.name} -> {dest_folder.name}/{dest_path.name}")
                    return

                logging.info(f"Skipping {file_path.name} - already exists with _pos")
                return
        logging.warning(f"No matching folder found for file: {file_path.name}")

    def enforce_pos_in_folder(self, folder_path: Path):
        """Ensure all files in the folder have '_pos' suffix."""
        for file_path in folder_path.iterdir():
            if file_path.is_file() and file_path.suffix in {".bed", ".fa"}:
                self.add_pos_suffix(file_path)

    def organize_experiment_folder(self, experiment_path: Path):
        """Organize all files in a single experiment folder."""
        self.create_required_folders(experiment_path)
        for file_path in experiment_path.iterdir():
            if file_path.is_file() and file_path.suffix in {".bed", ".fa"}:
                self.move_file_to_folder(file_path, experiment_path)

        # After moving, enforce _pos suffix for all files
        for folder in REQUIRED_FOLDERS:
            folder_path = experiment_path / folder
            if folder_path.exists():
                self.enforce_pos_in_folder(folder_path)


# Concurrent Pipeline Class

class ConcurrentPipeline:
    """Manages concurrent downloading, processing and organizing of ENCODE data."""
    
    def __init__(self, downloader, processor, organizer, num_workers=None):
        """
        Args:
            downloader: EncodeBedDownloader instance
            processor: BedProcessor instance
            organizer: ExperimentOrganizer instance
            num_workers: Number of processing workers (default: CPU count)
        """
        self.downloader = downloader
        self.processor = processor
        self.organizer = organizer
        self.num_workers = num_workers or mp.cpu_count()
        
        # A queue for files to be processed
        self.file_queue = Queue()
        
        # Tracking each process
        self.files_downloaded = 0
        self.files_processed = 0
        self.files_organized = 0
        self.download_complete = threading.Event()
        self.stop_workers = threading.Event()
        
        # Thread-safe lock for counters
        self.lock = threading.Lock()
        self.organize_lock = threading.Lock()
        
    def download_with_queue(self, tf_list, cell_line_list):
        """Download files and add them to processing queue."""
        try:
            for tf_name in tf_list:
                for cell_line_name in cell_line_list:
                    # Search for experiments
                    experiment_accessions = self.downloader.search_experiments(
                        tf_name, cell_line_name
                    )
                    
                    if not experiment_accessions:
                        continue
                    
                    target_folder = os.path.join(self.downloader.output_dir, tf_name)
                    cell_line_folder = os.path.join(target_folder, cell_line_name)
                    os.makedirs(cell_line_folder, exist_ok=True)
                    
                    for accession in experiment_accessions:
                        # Download the file
                        bed_file = self.download_single_experiment(
                            accession, cell_line_folder
                        )
                        
                        if bed_file:
                            # Add to queue for processing
                            self.file_queue.put(bed_file)
                            with self.lock:
                                self.files_downloaded += 1
                            logging.info(f"[QUEUE] Added {bed_file} (Total: {self.files_downloaded})")
        finally:
            # Signal that downloading is complete
            self.download_complete.set()
            logging.info("=" * 70)
            logging.info("DOWNLOAD PHASE COMPLETE - Waiting for processing to finish")
            logging.info("=" * 70)
    
    def download_single_experiment(self, accession: str, cell_line_folder: str):
        """Download a single experiment and return the file path."""
        experiment_folder = os.path.join(cell_line_folder, accession)
        os.makedirs(experiment_folder, exist_ok=True)
        
        # Check if already exists
        existing_files = [f for f in os.listdir(experiment_folder) if f.endswith(".bed") or f.endswith(".gz")]
        if existing_files:
            logging.info(f"BED file already exists for {accession}, skipping download.")
            # adding to queue for processing
            return os.path.join(experiment_folder, existing_files[0])
        
        # Fetch experiment metadata
        response = requests.get(
            f"{self.downloader.BASE_API_URL}/experiments/{accession}/?format=json"
        )
        if response.status_code != 200:
            logging.warning(f"Failed to fetch experiment {accession}")
            return None
        
        experiment_data = response.json()
        bed_url = None
        
        for file_info in experiment_data.get("files", []):
            if (
                file_info.get("file_format") == "bed"
                and file_info.get("output_type") == "optimal IDR thresholded peaks"
                and "narrowPeak" in file_info.get("file_type", "")
                and "href" in file_info
            ):
                bed_url = f"{self.downloader.BASE_API_URL}{file_info['href']}"
                break
        
        if not bed_url:
            return None
        
        # Download the file
        file_name = os.path.basename(bed_url)
        file_path = os.path.join(experiment_folder, file_name)
        
        try:
            response = requests.get(bed_url)
            if response.status_code == 200:
                with open(file_path, "wb") as f:
                    f.write(response.content)
                logging.info(f"Downloaded: {file_path}")
                return file_path
        except Exception as e:
            logging.error(f"Error downloading {bed_url}: {e}")
        
        return None
    
    def process_worker(self, worker_id: int):
        """Worker thread that processes files from the queue."""
        logging.info(f"[WORKER-{worker_id}] Started")
        
        while not self.stop_workers.is_set():
            try:
                # Get file from queue with timeout
                bed_file = self.file_queue.get(timeout=2)
                
                logging.info(f"[WORKER-{worker_id}] Processing {bed_file}")
                
                # Processing the file
                try:
                    self.processor.process_file(bed_file)
                    with self.lock:
                        self.files_processed += 1
                    logging.info(
                        f"[WORKER-{worker_id}] completed processing {bed_file} "
                        f"(Processed: {self.files_processed}/{self.files_downloaded})"
                    )
                    if self.organizer:
                        self.organize_single_experiment(bed_file, worker_id)
                        
                except Exception as e:
                    logging.error(f"[WORKER-{worker_id}] Error processing {bed_file}: {e}")
                finally:
                    self.file_queue.task_done()
                    
            except queue.Empty:
                # Check if download is complete and queue is empty
                if self.download_complete.is_set() and self.file_queue.empty():
                    break
                continue
        
        logging.info(f"[WORKER-{worker_id}] Finished")
    
    def organize_single_experiment(self, bed_file_path: str, worker_id: int):
        "Organize a single experiment folder after processing."
        try:
            # Extract experiment folder path from bed file path
            experiment_path = Path(bed_file_path).parent
            
            # Use lock to ensure only one worker organizes at a time
            with self.organize_lock:
                logging.info(f"[WORKER-{worker_id}] Organizing {experiment_path}")
                self.organizer.organize_experiment_folder(experiment_path)
                
                with self.lock:
                    self.files_organized += 1
                
                logging.info(
                    f"[WORKER-{worker_id}] Organized {experiment_path.name} "
                    f"(Organized: {self.files_organized}/{self.files_processed})"
                )
        except Exception as e:
            logging.error(f"[WORKER-{worker_id}] Error organizing {bed_file_path}: {e}")
    

    def run(self, tf_list, cell_line_list):
        """Running the concurrent pipeline."""
        logging.info("=" * 70)
        logging.info("STARTING CONCURRENT DOWNLOAD & PROCESSING PIPELINE")
        logging.info(f"Workers: {self.num_workers}")
        logging.info("=" * 70)
        if self.organizer:
            logging.info("Organization: Per-file (immediate after processing)")
        logging.info("=" * 70)
        
        # Start processing workers
        workers = []
        for i in range(self.num_workers):
            worker = threading.Thread(target=self.process_worker, args=(i,), daemon=True)
            worker.start()
            workers.append(worker)
        
        # Start download thread
        download_thread = threading.Thread(target=self.download_with_queue, args=(tf_list, cell_line_list), daemon=True )
        download_thread.start()
        
        download_thread.join()
        
        self.file_queue.join()
        
        # Stop workers
        self.stop_workers.set()
        for worker in workers:
            worker.join(timeout=5)
        
        logging.info("=" * 70)
        logging.info(f"PROCESSING COMPLETE")
        logging.info(f"Downloaded: {self.files_downloaded} files")
        logging.info(f"Processed: {self.files_processed} files")
        if self.organizer:
            logging.info(f"Organized: {self.files_organized} experiments")
        logging.info("=" * 70)


# Main Pipeline

def main():
    """Main function for concurrent processing pipeline."""
    parser = argparse.ArgumentParser(
        description="Concurrent ChIP-seq pipeline: download and process ENCODE data simultaneously."
    )
    parser.add_argument("--output-dir", type=str, default="./downloaded_files",
                        help="Base directory for downloaded files")
    parser.add_argument("--threads", type=int, default=24,
                        help="Number of concurrent download threads")
    parser.add_argument("--workers", type=int, default=None,
                        help="Number of processing workers (default: CPU count)")
    parser.add_argument("--chrom-sizes", type=str, default="chrom.sizes.xlsx",
                        help="Path to chromosome sizes Excel file")
    parser.add_argument("--hg19-fasta", type=str, default="./hg19.fa",
                        help="Path to hg19 FASTA file")
    parser.add_argument("--hg38-fasta", type=str, default="./hg38.fa",
                        help="Path to hg38 FASTA file")
    parser.add_argument("--skip-fetch", action="store_true",
                        help="Skip fetching TFs and cell lines (use existing CSVs)")
    parser.add_argument("--skip-organize", action="store_true",
                        help="Skip organizing files into folders")
    args = parser.parse_args()
    
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s"
    )

    start_time = time.time()
    
    # Step 1: Fetch TFs and Cell Lines
    if not args.skip_fetch:
        logging.info("=" * 70)
        logging.info("STEP 1: Fetching TFs and Cell Lines from ENCODE")
        logging.info("=" * 70)
        
        fetcher = EncodeFetcher()
        fetcher.fetch_experiments()
        
        tf_names = fetcher.extract_unique_tfs()
        fetcher.save_to_csv("TFs.csv", tf_names, headers=["target.label"])
        
        data = EncodeFetcher.debug_encode_structure()
        if data:
            cell_lines = EncodeFetcher.extract_cell_lines_robust(data)
            if cell_lines:
                unique_cell_lines = sorted(set(cell_lines))
                logging.info(f"Found {len(unique_cell_lines)} unique cell lines")
                fetcher.save_to_csv("cell_lines.csv", unique_cell_lines,
                                   headers=["biosample_ontology.term_name"])
            else:
                logging.error("No cell lines found. Exiting.")
                return
        else:
            logging.error("Failed to fetch ENCODE data. Exiting.")
            return
    
    # Load TFs and cell lines
    tf_df = pd.read_csv("TFs.csv")
    cell_line_df = pd.read_csv("cell_lines.csv")
    
    tf_list = tf_df["target.label"].tolist()
    cell_line_list = cell_line_df["biosample_ontology.term_name"].tolist()
    
    # Initialize components
    downloader = EncodeBedDownloader(threads = args.threads, output_dir=args.output_dir)
    processor = BedProcessor(
        base_dir=args.output_dir,
        chrom_sizes_file=args.chrom_sizes,
        hg19_fasta=args.hg19_fasta,
        hg38_fasta=args.hg38_fasta
    )
    
    organizer = None
    if not args.skip_organize:
        organizer = ExperimentOrganizer(args.output_dir)
    
    # Calling concurrent pipeline
    pipeline = ConcurrentPipeline(
            downloader=downloader,
            processor=processor,
            organizer=organizer,
            num_workers=args.workers
        )
        
    pipeline.run(tf_list, cell_line_list)
    
    # Final Log
    elapsed_time = time.time() - start_time
    logging.info("=" * 70)
    logging.info(f"PIPELINE COMPLETE! Total time: {elapsed_time:.2f} seconds")
    logging.info("=" * 70)


if __name__ == "__main__":
    main()