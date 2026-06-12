import os
import re
import glob
import time
import csv
import argparse
from datetime import datetime
import pandas as pd
import requests

def parse_accession_from_header(header: str) -> str:
    """Extract accession ID from FASTA header line."""
    h = header.lstrip('>').strip()
    if '|' in h:
        parts = h.split('|')
        if len(parts) >= 2:
            return parts[1].strip()
    return h.split()[0]

def is_valid_uniprot_id(val, pattern=re.compile(r"^[A-Z0-9]{6}(?:[A-Z0-9]{4})?$", re.IGNORECASE)) -> bool:
    """Validate if the string is a valid UniProt accession format."""
    if not isinstance(val, str):
        return False
    return bool(pattern.match(val.strip()))

def load_existing_cache(fasta_path: str) -> set:
    """Read existing FASTA file and parse accession IDs to set up a lookup cache."""
    cache = set()
    if not os.path.exists(fasta_path):
        return cache
    
    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                accession = parse_accession_from_header(line)
                cache.add(accession.strip().upper())
            
    print(f"Loaded {len(cache)} existing records from cache ({fasta_path}).")
    return cache

def fetch_fasta(accession: str, log_filename: str, session: requests.Session = None) -> str:
    """Fetch FASTA sequence from UniProt with exponential backoff retries."""
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    max_attempts = 5
    result = None
    
    requester = session if session is not None else requests
    
    try:
        for attempt in range(1, max_attempts + 1):
            try:
                response = requester.get(url, timeout=10)
                if response.status_code == 200:
                    print(f"Success: Fetched {accession}")
                    result = response.text
                    break
                else:
                    error_msg = f"HTTP status {response.status_code}"
                    print(f"Error fetching {accession} (Attempt {attempt}/{max_attempts}): {error_msg}")
                    
            except requests.exceptions.RequestException as error:
                error_msg = f"Network error: {error}"
                print(f"Error fetching {accession} (Attempt {attempt}/{max_attempts}): {error_msg}")
            
            if attempt < max_attempts:
                wait_time = 2 ** attempt
                print(f"Waiting {wait_time} seconds before retrying...")
                time.sleep(wait_time)
            else:
                print(f"Failed to fetch {accession} after {max_attempts} attempts.")
                
                timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
                with open(log_filename, "a", encoding="utf-8") as log_file:
                    log_file.write(f"[{timestamp}] Accession: {accession} | Error: {error_msg}\n")
    finally:
        # Polite delay to respect UniProt API rate limits
        time.sleep(1)
        
    return result

def split_multi_fasta(multi_fasta: str) -> dict:
    """Helper to split a multi-FASTA string into a dictionary of {accession: sequence}"""
    records = {}
    current_acc = None
    current_lines = []
    
    for line in multi_fasta.strip().split("\n"):
        if line.startswith(">"):
            if current_acc:
                records[current_acc] = "\n".join(current_lines)
            current_acc = parse_accession_from_header(line)
            current_lines = [line]
        else:
            if current_acc:
                current_lines.append(line)
                
    if current_acc:
        records[current_acc] = "\n".join(current_lines)
        
    return records

def ingest_input_csvs(input_dir: str) -> pd.DataFrame:
    """Load, combine, and validate UniProt IDs from all CSV files in the input directory."""
    csv_files = glob.glob(os.path.join(input_dir, "*.csv"))
    if not csv_files:
        print(f"Warning: No CSV files found in {input_dir}")
        return pd.DataFrame()
    
    dfs = []
    for filepath in csv_files:
        try:
            df = pd.read_csv(filepath)
            dfs.append(df)
            print(f"Ingested {filepath} with {len(df)} rows.")
        except Exception as e:
            print(f"Error reading {filepath}: {e}")
            
    if not dfs:
        return pd.DataFrame()
        
    combined_df = pd.concat(dfs, ignore_index=True)
    initial_count = len(combined_df)
    
    # 1. Define the exact columns you want to preserve in your final metadata output
    columns_to_keep = [
        "global_node_id",
        "selected_uniprot_accession", 
        "selected_protein_name",
        "selected_gene_name",
        "selected_organism"
    ]
    
    # Check if the needed column even exists in the file to avoid crashing
    if "selected_uniprot_accession" not in combined_df.columns:
        print("Error: 'selected_uniprot_accession' column not found in input files.")
        return pd.DataFrame()
        
    # 2. Keep only the columns we care about
    # We use a list comprehension to only keep columns that actually exist in the dataframe
    existing_cols = [col for col in columns_to_keep if col in combined_df.columns]
    combined_df = combined_df[existing_cols]
    
    # 3. Drop any rows where the UniProt Accession is completely blank (NaN)
    combined_df = combined_df.dropna(subset=["selected_uniprot_accession"])
    
    # 4. Standardize the column name so the rest of your pipeline understands it
    combined_df = combined_df.rename(columns={"selected_uniprot_accession": "uniprot_id"})
    
    # 5. Filter for valid format, uppercase them, and DE-DUPLICATE
    combined_df = combined_df[combined_df["uniprot_id"].apply(is_valid_uniprot_id)]
    combined_df["uniprot_id"] = combined_df["uniprot_id"].astype(str).str.strip().str.upper()
    
    # THIS IS THE MAGIC LINE: It crushes the 728 rows down to 37 unique IDs!
    combined_df = combined_df.drop_duplicates(subset=["uniprot_id"])
    
    print(f"Ingested {initial_count} total rows.")
    print(f"Filtered out blanks and duplicates down to {len(combined_df)} unique accessions to fetch.")
    
    return combined_df

def save_metadata_record(metadata_path: str, row_dict: dict, fieldnames: list):
    """Append a metadata record to the sequence_metadata.csv file."""
    write_dict = {field: row_dict.get(field, "") for field in fieldnames}
    with open(metadata_path, "a", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
        writer.writerow(write_dict)

def save_fasta_record(fasta_path: str, sequence: str):
    """Append a FASTA record to the psfd_sequences.fasta file."""
    fasta_record = sequence.strip() + "\n"
    with open(fasta_path, "a", encoding="utf-8") as f:
        f.write(fasta_record)

def run_pipeline(input_dir: str, output_dir: str, batch_size: int, force: bool):
    """Execute the database creator pipeline."""
    print("Starting UniProt FASTA Pipeline...")
    
    fasta_output = os.path.join(output_dir, "psfd_sequences.fasta")
    metadata_output = os.path.join(output_dir, "sequence_metadata.csv")
    os.makedirs(output_dir, exist_ok=True)
    
    run_timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    log_filename = os.path.join(output_dir, f"failed_accessions_{run_timestamp}.log")

    df = ingest_input_csvs(input_dir)
    if df.empty:
        print("No valid accessions to process. Exiting.")
        return
        
    df = df.fillna("")
    cache = load_existing_cache(fasta_output) if not force else set()
    
    # Prepare metadata CSV headers
    fieldnames = list(df.columns)
    if os.path.exists(metadata_output):
        try:
            with open(metadata_output, "r", newline="", encoding="utf-8") as f:
                reader = csv.reader(f)
                fieldnames = next(reader)
        except Exception:
            pass
    else:
        os.makedirs(os.path.dirname(metadata_output), exist_ok=True)
        with open(metadata_output, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            
    # Filter out cached items instantly using pandas
    uncached_df = df[~df['uniprot_id'].isin(cache)]
    cache_hits = len(df) - len(uncached_df)
    print(f"Cache Hits: {cache_hits} already downloaded! Skipping...")

    success_count = 0
    failure_count = 0
    
    try:
        with requests.Session() as session:
            # Loop through the uncached dataframe in chunks of batch_size
            for i in range(0, len(uncached_df), batch_size):
                batch_df = uncached_df.iloc[i:i+batch_size]
                batch_accessions = batch_df['uniprot_id'].tolist()
                print(f"\nProcessing Batch {i//batch_size + 1} ({len(batch_accessions)} sequences)...")
                
                # Fetch batch of sequences
                url = f"https://rest.uniprot.org/uniprotkb/accessions?accessions={','.join(batch_accessions)}&format=fasta"
                
                try:
                    response = session.get(url, timeout=20)
                    
                    if response.status_code == 200:
                        print("Batch successful! Parsing sequences...")
                        fetched_dict = split_multi_fasta(response.text)
                        
                        # Verify each ID in the batch
                        for _, row in batch_df.iterrows():
                            acc = row['uniprot_id']
                            if acc in fetched_dict:
                                save_fasta_record(fasta_output, fetched_dict[acc])
                                save_metadata_record(metadata_output, row.to_dict(), fieldnames)
                                cache.add(acc)
                                success_count += 1
                            else:
                                print(f"Warning: {acc} not found in UniProt database.")
                                timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
                                with open(log_filename, "a", encoding="utf-8") as log_file:
                                    log_file.write(f"[{timestamp}] Accession: {acc} | Error: 404 Not Found in UniProt\n")
                                failure_count += 1
                        
                        time.sleep(1) 
                        continue
                        
                except requests.exceptions.RequestException:
                    print("Batch network failed! Triggering Sequential Fallback...")
                    
                # Fall back to original 1-by-1 logic if the batch fails
                for _, row in batch_df.iterrows():
                    acc = row["uniprot_id"]
                    sequence = fetch_fasta(acc, log_filename, session=session)
                    
                    if sequence:
                        save_fasta_record(fasta_output, sequence)
                        save_metadata_record(metadata_output, row.to_dict(), fieldnames)
                        cache.add(acc)
                        success_count += 1
                    else:
                        failure_count += 1
    except KeyboardInterrupt:
        print("\nPipeline interrupted by user. Gracefully exiting...")
            
    print(f"\nPipeline execution finished.")
    print(f"Total processed: {len(df)}")
    print(f"Cache Hits: {cache_hits}")
    print(f"Successfully Fetched & Saved: {success_count}")
    print(f"Failed Fetches: {failure_count}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Fetch UniProt sequences in batches to construct a local database.")
    parser.add_argument("--input", "-i", default="input_database", help="Path to input directory containing CSV files (default: 'input_database').")
    parser.add_argument("--output", "-o", default="output_database", help="Path to output directory (default: 'output_database').")
    parser.add_argument("--batch-size", "-b", type=int, default=100, help="Batch size for UniProt queries (default: 100).")
    parser.add_argument("--force", "-f", action="store_true", help="Force re-download of all sequences, ignoring existing cache.")
    args = parser.parse_args()

    run_pipeline(args.input, args.output, args.batch_size, args.force)