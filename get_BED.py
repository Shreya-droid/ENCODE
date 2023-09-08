import os
import json
import csv
import pandas as pd
import requests
from concurrent.futures import ThreadPoolExecutor
import time
import argparse

# Function to download BED files in parallel
def download_bed_files(file_urls, output_folder, num_threads):
    def download_file(url):
        file_name = os.path.basename(url)
        response = requests.get(url)
        with open(os.path.join(output_folder, file_name), 'wb') as file:
            file.write(response.content)

    with ThreadPoolExecutor(max_workers=num_threads) as executor:  # Adjust max_workers as needed
        executor.map(download_file, file_urls)

# Function to load JSON data from a file
def load_json_data(file_path):
    with open(file_path, 'r') as json_file:
        data = json.load(json_file)
    return data

# Function to extract and save data to a CSV file
def extract_and_save_to_csv(data, output_file):
    target_field = "biosample_ontology.term_name"

    target_index = None
    facets = data.get("facets", [])

    for index, facet in enumerate(facets):
        if facet.get("field") == target_field:
            target_index = index
            break

    if target_index is not None:
        target_facet = facets[target_index]
        terms = target_facet.get("terms", [])

        with open(output_file, 'w', newline='') as csv_file:
            csv_writer = csv.writer(csv_file)
            csv_writer.writerow([target_field, "doc_count"])

            for term in terms:
                key = term.get("key")
                doc_count = term.get("doc_count")
                print(f"Field: {target_field}, Key: {key}, Doc Count: {doc_count}")
                csv_writer.writerow([key, doc_count])
    else:
        print(f"Field '{target_field}' not found within the 'facets' list.")

# Function to search and download files
def search_and_download(target_label, biosample_term_name, num_threads):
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
    
    if response.status_code != 200:
        print(f"No results found for target.label: {target_label} and biosample_term_name: {biosample_term_name}")
        return
    
    data = response.json()

    # Extract experiment accessions from the search results
    experiment_accessions = [item['accession'] for item in data['@graph']]

    if not experiment_accessions:
        print(f"No experiments found for target.label: {target_label} and biosample_term_name: {biosample_term_name}")
        return

    # Create a folder for the current target label
    target_folder = os.path.join('downloaded_files', target_label)
    os.makedirs(target_folder, exist_ok=True)

    # Loop through each experiment accession and generate URLs for BED files
    for accession in experiment_accessions:
        # Generate the URL for the experiment JSON
        experiment_url = f'https://www.encodeproject.org/experiments/{accession}/?format=json'

        # Get the experiment JSON
        response = requests.get(experiment_url)
        experiment_data = response.json()

        # Extract URLs for BED files from the experiment JSON
        bed_urls = []
        if 'files' in experiment_data:
            for file_info in experiment_data['files']:
                if 'href' in file_info and 'download' in file_info['href'] and file_info['file_format'] == 'bed':
                    file_url = f'https://www.encodeproject.org{file_info["href"]}'
                    bed_urls.append(file_url)

        if bed_urls:
            # Create a folder for the current experiment
            experiment_folder = os.path.join(target_folder, accession)
            os.makedirs(experiment_folder, exist_ok=True)

            # Download and save BED files in parallel
            download_bed_files(bed_urls, experiment_folder, num_threads)

# Main function
def main():
    # Create an ArgumentParser object to handle command-line arguments
    parser = argparse.ArgumentParser(description="Download BED files from the ENCODE project.")
    
    # Add an argument for specifying the number of threads (default to 5)
    parser.add_argument('--threads', type=int, default=5, help='Number of threads for concurrent downloads')

    # Parse the command-line arguments
    args = parser.parse_args()

    # Read the 'target.label' from the CSV file
    target_label_df = pd.read_csv('nuclear_receptor_family_members.csv')
    target_labels = target_label_df['target.label']  # Use the correct column name 'target.label'

    HEADERS = {'accept': 'application/json'}
    URL = "https://www.encodeproject.org/chip-seq-matrix/?type=Experiment&replicates.library.biosample.donor.organism.scientific_name=Homo%20sapiens&assay_title=TF%20ChIP-seq&status=released"

    response = requests.get(URL, headers=HEADERS)
    response_json_dict = response.json()

    file_path = "ENCODE_scraping.txt"

    with open(file_path, "w") as file:
        file.write(json.dumps(response_json_dict, indent=4, separators=(',', ': ')))

    data = load_json_data("ENCODE_scraping.txt")
    output_file = 'biosample.csv'
    extract_and_save_to_csv(data, output_file)

    biosample_df = pd.read_csv('biosample.csv')

    if not os.path.exists('downloaded_files'):
        os.makedirs('downloaded_files')

    # Start measuring the time
    start_time = time.time()

    # Loop through each target_label
    for target_label in target_labels:
        # Loop through each row in the filtered biosample_df
        for _, biosample_row in biosample_df.iterrows():
            biosample_term_name = biosample_row['biosample_ontology.term_name']

            # Call the search_and_download function for each combination of target and biosample
            search_and_download(target_label, biosample_term_name, args.threads)

    # Calculate and print the elapsed time
    end_time = time.time()
    elapsed_time = end_time - start_time
    print(f'BED files downloaded and stored in folders named after biosample or cell line names. Elapsed Time: {elapsed_time} seconds')

if __name__ == "__main__":
    main()
