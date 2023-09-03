import os
import pandas as pd
import requests
import json
import csv
from concurrent.futures import ThreadPoolExecutor
import time

# Function to download files in parallel
def download_files(file_urls, output_folder):
    def download_file(url):
        file_name = os.path.basename(url)
        response = requests.get(url)
        with open(os.path.join(output_folder, file_name), 'wb') as file:
            file.write(response.content)

    with ThreadPoolExecutor(max_workers=5) as executor:  # Adjust max_workers as needed
        executor.map(download_file, file_urls)

# Function to search and download files
def search_and_download(target_label, biosample_term_name):
    # Define the ENCODE API endpoint for searching experiments
    encode_api_url = 'https://www.encodeproject.org/search/?type=Experiment'

    # Define the search parameters
    search_params = {
        'target.label': target_label,
        'biosample_ontology.term_name': biosample_term_name,
        'assay_title': 'TF ChIP-seq',
        'biosample_ontology.classification': 'cell line',
        'format': 'json'
    }

    # Perform the search
    response = requests.get(encode_api_url, params=search_params)
    data = response.json()

    # Extract experiment accessions from the search results
    experiment_accessions = [item['accession'] for item in data['@graph']]

    # Loop through each experiment accession and generate URLs for BigWig and BED files
    for accession in experiment_accessions:
        # Generate the URL for the experiment JSON
        experiment_url = f'https://www.encodeproject.org/experiments/{accession}/?format=json'

        # Get the experiment JSON
        response = requests.get(experiment_url)
        experiment_data = response.json()

        # Extract URLs for BigWig and BED files from the experiment JSON
        bigwig_urls = []
        bed_urls = []
        if 'files' in experiment_data:
            for file_info in experiment_data['files']:
                if 'href' in file_info and 'download' in file_info['href']:
                    file_url = f'https://www.encodeproject.org{file_info["href"]}'
                    if file_info['file_format'] == 'bigWig':
                        bigwig_urls.append(file_url)
                    elif file_info['file_format'] == 'bed':
                        bed_urls.append(file_url)

        # Create a folder for the current experiment
        experiment_folder = os.path.join('downloaded_files', target_label, accession)
        os.makedirs(experiment_folder, exist_ok=True)

        # Download and save BigWig and BED files in parallel
        download_files(bigwig_urls + bed_urls, experiment_folder)

# Read the target.csv and biosample.csv files
target_df = pd.read_csv('target.csv')
biosample_df = pd.read_csv('biosample.csv')

# Start measuring the time
start_time = time.time()

# Loop through each row in target.csv
for _, target_row in target_df.iterrows():
    target_label = target_row['target.label']

    # Create a folder for the current target.label
    target_folder = os.path.join('downloaded_files', target_label)
    os.makedirs(target_folder, exist_ok=True)

    # Loop through each row in the filtered biosample_df
    for _, biosample_row in biosample_df.iterrows():
        biosample_term_name = biosample_row['biosample_ontology.term_name']

        # Call the search_and_download function for each combination of target and biosample
        search_and_download(target_label, biosample_term_name)

# Calculate and print the elapsed time
end_time = time.time()
elapsed_time = end_time - start_time
print(f'BigWig and BED files downloaded and stored in experiment folders. Elapsed Time: {elapsed_time} seconds')
