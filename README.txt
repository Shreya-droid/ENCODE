════════════════════════════════════════════════
Written by: Shreya Sharma, PhD Student @IITR
Email Address: shreya_s@bt.iitr.ac.in

## About ENCODE

This repository contains Python scripts for retrieving
and processing ChIP-seq data from the ENCODE database.

## Data Source

ENCODE Portal: https://www.encodeproject.org/
════════════════════════════════════════════════

➤ README: Explaining the Code

This README provides an overview and explanation of the Python code for downloading BigWig and BED files from the ENCODE project's API, as well as parallelizing the download process.

════════════════════════════════════════════════

➤ Overview

The provided Python script allows you to search for and download ChIP-seq experiment files from the ENCODE project's database. It performs the following tasks:

- Search for Experiments: The script searches for ChIP-seq experiments based on specified criteria, such as the target label (e.g., transcription factor) and biosample term name (e.g., cell line)
- Parallel File Downloads: To speed up file downloads, the script uses parallel processing to download BigWig and BED files concurrently
- Organized Storage: The downloaded files are organized into folders for each target label and experiment accession

════════════════════════════════════════════════

➤ Code Explanation

⚙ Dependencies

Before running the code, ensure you have the required Python libraries installed:

- os: Used for file and folder manipulation
- pandas: Allows reading CSV files and data manipulation
- requests: Used to make HTTP requests to the ENCODE API
- json: For working with JSON data
- csv: For reading and writing CSV files
- concurrent.futures.ThreadPoolExecutor: Provides a mechanism for parallelizing file downloads
- time: Used for measuring elapsed time during execution

⚙ Functions

- download_files(file_urls, output_folder):
  Downloads files in parallel using a ThreadPoolExecutor. Adjust max_workers to control the number of concurrent downloads. Called within search_and_download.

- search_and_download(target_label, biosample_term_name):
  Steps performed:
  - Constructs a search query for ChIP-seq experiments based on target_label and biosample_term_name
  - Sends the query to the ENCODE API and retrieves experiment data
  - Extracts BigWig and BED file URLs from the experiment data
  - Creates a folder for the experiment and uses download_files to download the files in parallel

════════════════════════════════════════════════

➤ Main Execution

The script reads target and biosample data from CSV files, then iterates through each target and biosample combination. For each combination, it calls search_and_download to search for relevant experiments and download their files.

════════════════════════════════════════════════

➤ Timing Measurement

The script measures the elapsed time for downloading all files and prints it at the end. This can help assess the performance of the download process.

════════════════════════════════════════════════

➤ Usage

1. Ensure you have the necessary dependencies installed
2. Place your target.csv and biosample.csv files in the same directory as the script
3. Run the script. It will search for ChIP-seq experiments based on the CSV data and download the associated BigWig and BED files
4. Monitor the script's progress, and check the downloaded_files directory for the organized file structure

════════════════════════════════════════════════

➤ Note

- Adjust max_workers in ThreadPoolExecutor to control parallelism based on your system
- The elapsed time printed at the end provides insight into download efficiency

════════════════════════════════════════════════

➤ Python Script

Python script named: get_BED.py  
This Python script is designed to download only BED files from the ENCODE project using concurrent threading.

➤ Note

- Input file required containing TFs column named "target.label"
- Each TF searched against each of the biosample_ontology.term_name values ("biosample.csv")
════════════════════════════════════════════════
