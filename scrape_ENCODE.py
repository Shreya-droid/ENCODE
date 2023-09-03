import os
import json
import csv
import pandas as pd
import requests

# Function to perform the initial ENCODE search and save the JSON response to a file
def perform_encode_search_and_save():
    HEADERS = {'accept': 'application/json'}
    URL = "https://www.encodeproject.org/chip-seq-matrix/?type=Experiment&replicates.library.biosample.donor.organism.scientific_name=Homo%20sapiens&assay_title=TF%20ChIP-seq&status=released"

    response = requests.get(URL, headers=HEADERS)
    response_json_dict = response.json()

    file_path = "ENCODE_scraping.txt"

    with open(file_path, "w") as file:
        file.write(json.dumps(response_json_dict, indent=4, separators=(',', ': ')))

# Function to load JSON data from a file
def load_json_data(file_path):
    with open(file_path, 'r') as json_file:
        data = json.load(json_file)
    return data

# Function to extract and save data to CSV files
def extract_and_save_to_csv(data, output_file1, output_file2):
    target_fields = ["biosample_ontology.term_name", "target.label"]

    for target_field in target_fields:
        target_index = None
        facets = data.get("facets", [])

        for index, facet in enumerate(facets):
            if facet.get("field") == target_field:
                target_index = index
                break

        if target_index is not None:
            target_facet = facets[target_index]
            terms = target_facet.get("terms", [])

            if target_field == "biosample_ontology.term_name":
                output_file = output_file1
            elif target_field == "target.label":
                output_file = output_file2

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

# Function to search experiments on ENCODE and retrieve URLs
def search_encode_and_download(target_label, biosample_term_name, output_dir):
    encode_api_url = 'https://www.encodeproject.org/search/?type=Experiment'
    search_params = {
        'target.label': target_label,
        'biosample_ontology.term_name': biosample_term_name,
        'assay_title': 'TF ChIP-seq',
        'biosample_ontology.classification': 'cell line',
        'format': 'json'
    }

    response = requests.get(encode_api_url, params=search_params)
    data = response.json()
    experiment_accessions = [item['accession'] for item in data['@graph']]

    for accession in experiment_accessions:
        experiment_url = f'https://www.encodeproject.org/experiments/{accession}/?format=json'
        response = requests.get(experiment_url)
        experiment_data = response.json()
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

        if bigwig_urls:
            with open(os.path.join(output_dir, f'{accession}_bigwig_files.txt'), 'w') as file:
                file.write('\n'.join(bigwig_urls))
        if bed_urls:
            with open(os.path.join(output_dir, f'{accession}_bed_files.txt'), 'w') as file:
                file.write('\n'.join(bed_urls))

# Main function
def main():
    perform_encode_search_and_save()
    data = load_json_data("example.txt")
    output_file1 = 'biosample.csv'
    output_file2 = 'target.csv'
    extract_and_save_to_csv(data, output_file1, output_file2)

    target_df = pd.read_csv('target.csv')
    biosample_df = pd.read_csv('biosample.csv')

    if not os.path.exists('downloaded_files'):
        os.makedirs('downloaded_files')

    for _, target_row in target_df.iterrows():
        target_label = target_row['target.label']
        target_folder = os.path.join('downloaded_files', target_label)
        os.makedirs(target_folder, exist_ok=True)

        for _, biosample_row in biosample_df.iterrows():
            biosample_term_name = biosample_row['biosample_ontology.term_name']
            search_encode_and_download(target_label, biosample_term_name, target_folder)

    print('BigWig and BED file URLs saved in separate files for each experiment.')

if __name__ == "__main__":
    main()
