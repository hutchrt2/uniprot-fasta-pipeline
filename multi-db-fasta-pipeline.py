import os
import re
import glob
import time
import csv
import argparse
import hashlib
from datetime import datetime
import pandas as pd
import requests

def get_sequence_hash(sequence: str) -> str:
    """Generate SHA-256 hash of the sequence string."""
    clean_seq = re.sub(r'\s+', '', sequence.upper())
    return hashlib.sha256(clean_seq.encode('utf-8')).hexdigest()

def parse_accession_from_header(header: str) -> str:
    """Extract accession ID from our custom FASTA header."""
    # Custom format: >{global_node_id} | {source_database}:{accession} | {selected_organism}
    h = header.lstrip('>').strip()
    if '|' in h:
        parts = [p.strip() for p in h.split('|')]
        if len(parts) >= 2:
            db_acc = parts[1]
            if ':' in db_acc:
                return db_acc.split(':', 1)[1].strip().upper()
            return db_acc.strip().upper()
    return h.split()[0].strip().upper()

def parse_raw_uniprot_accession(header: str) -> str:
    """Extract accession from standard UniProt/NCBI headers (e.g. >sp|Q9FL62|WRK30 or >NP_568439.1)"""
    h = header.lstrip('>').strip()
    if '|' in h:
        parts = h.split('|')
        if len(parts) >= 2:
            return parts[1].strip().upper()
    return h.split()[0].strip().upper()

def split_multi_fasta(multi_fasta: str) -> dict:
    """Helper to split a multi-FASTA string into {accession: sequence}"""
    records = {}
    current_acc = None
    current_lines = []
    
    for line in multi_fasta.strip().split("\n"):
        if line.startswith(">"):
            if current_acc:
                records[current_acc] = "\n".join(current_lines)
            # Try to get the raw accession from standard uniprot fasta header
            h = line.lstrip('>').strip()
            if '|' in h:
                parts = h.split('|')
                if len(parts) >= 2:
                    current_acc = parts[1].strip().upper()
                else:
                    current_acc = h.split()[0].strip().upper()
            else:
                current_acc = h.split()[0].strip().upper()
            current_lines = []
        else:
            if current_acc:
                current_lines.append(line.strip())
                
    if current_acc:
        records[current_acc] = "\n".join(current_lines)
        
    return records

class BaseFetcher:
    def __init__(self, output_fasta, metadata_csv, log_filename, accession_to_hash, sequence_hashes, failed_accessions):
        self.output_fasta = output_fasta
        self.metadata_csv = metadata_csv
        self.log_filename = log_filename
        self.accession_to_hash = accession_to_hash
        self.sequence_hashes = sequence_hashes
        self.failed_accessions = failed_accessions
        self.session = requests.Session()
        
    def fetch_queue(self, queue_df):
        """Must be implemented by subclasses."""
        raise NotImplementedError

    def _exponential_backoff_request(self, method, url, max_attempts=5, timeout=15, **kwargs):
        """Polite exponential backoff for REST APIs."""
        for attempt in range(1, max_attempts + 1):
            try:
                if method.lower() == 'post':
                    response = self.session.post(url, timeout=timeout, **kwargs)
                else:
                    response = self.session.get(url, timeout=timeout, **kwargs)
                    
                if response.status_code == 200:
                    return response
                elif response.status_code in [429, 500, 502, 503, 504]:
                    wait_time = 2 ** attempt
                    time.sleep(wait_time)
                else:
                    return f"HTTP status {response.status_code}"
            except requests.exceptions.RequestException as error:
                if attempt == max_attempts:
                    return f"Network error: {error}"
                wait_time = 2 ** attempt
                time.sleep(wait_time)
        return "Unknown error"

    def save_sequence(self, target_db, accession, sequence, global_node_id, organism):
        """Saves physical sequence to FASTA if unique and updates the accession map."""
        if not sequence:
            self.failed_accessions.add(accession)
            return
            
        seq_hash = get_sequence_hash(sequence)
        self.accession_to_hash[accession] = seq_hash
        
        # Clean organism name to avoid nan/none
        clean_organism = ""
        if pd.notna(organism) and organism is not None:
            o_str = str(organism).strip()
            if o_str.lower() not in ['nan', 'none']:
                clean_organism = o_str
        
        # Check Tier 2 cache
        if seq_hash not in self.sequence_hashes:
            self.sequence_hashes.add(seq_hash)
            header = f">{global_node_id} | {target_db}:{accession} | {clean_organism}"
            fasta_record = f"{header}\n{sequence.strip()}\n"
            with open(self.output_fasta, "a", encoding="utf-8") as f:
                f.write(fasta_record)
        else:
            print(f"[{target_db}] {accession}: Sequence duplicate found via hash, skipped FASTA append.")

    def log_failure(self, db_name, accession, error_msg):
        self.failed_accessions.add(accession)
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        with open(self.log_filename, "a", encoding="utf-8") as f:
            f.write(f"[{timestamp}] ERROR - Source DB: {db_name} | Accession: {accession} | Reason: {error_msg}\n")
        print(f"[{db_name}] Failed to fetch {accession}: {error_msg}")

class UniProtFetcher(BaseFetcher):
    def fetch_queue(self, queue_df):
        batch_size = 100
        for i in range(0, len(queue_df), batch_size):
            batch_df = queue_df.iloc[i:i+batch_size]
            batch_accessions = batch_df['target_accession'].tolist()
            print(f"\n[UniProt] Processing Batch {i//batch_size + 1} ({len(batch_accessions)} sequences)...")
            
            url = f"https://rest.uniprot.org/uniprotkb/accessions?accessions={','.join(batch_accessions)}&format=fasta"
            
            response = self._exponential_backoff_request('get', url, max_attempts=5, timeout=20)
            
            if isinstance(response, requests.Response) and response.status_code == 200:
                print("[UniProt] Batch successful! Parsing sequences...")
                fetched_dict = split_multi_fasta(response.text)
                
                for _, row in batch_df.iterrows():
                    acc = row['target_accession']
                    if acc in fetched_dict:
                        # Extract just the sequence lines, remove header
                        seq_lines = fetched_dict[acc].split('\n')[1:] if '\n' in fetched_dict[acc] else []
                        clean_seq = '\n'.join(seq_lines) if seq_lines else fetched_dict[acc]
                        self.save_sequence('UniProt', acc, clean_seq, row.get('global_node_id', ''), row.get('selected_organism', ''))
                    else:
                        print(f"[UniProt] Batch missed {acc}. Trying single fetch fallback...")
                        self._fetch_single(row)
                time.sleep(1)
            else:
                print("[UniProt] Batch network failed! Triggering Sequential Fallback...")
                for _, row in batch_df.iterrows():
                    self._fetch_single(row)
                    
    def _fetch_single(self, row):
        acc = row["target_accession"]
        url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
        response = self._exponential_backoff_request('get', url)
        if isinstance(response, requests.Response) and response.status_code == 200:
            seq_lines = response.text.strip().split('\n')[1:]
            clean_seq = '\n'.join(seq_lines)
            self.save_sequence('UniProt', acc, clean_seq, row.get('global_node_id', ''), row.get('selected_organism', ''))
            print(f"[UniProt] Success: Fetched {acc}")
        else:
            error_info = response if isinstance(response, str) else "Failed"
            self.log_failure('UniProt', acc, error_info)
        time.sleep(1)

class NCBIFetcher(BaseFetcher):
    def fetch_queue(self, queue_df):
        print(f"\n[NCBI] Processing {len(queue_df)} sequences...")
        for _, row in queue_df.iterrows():
            acc = row['target_accession']
            url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&id={acc}"
            response = self._exponential_backoff_request('get', url)
            
            if isinstance(response, requests.Response) and response.status_code == 200:
                text = response.text.strip()
                if text and text.startswith('>'):
                    seq_lines = text.split('\n')[1:]
                    clean_seq = '\n'.join(seq_lines)
                    self.save_sequence('NCBI', acc, clean_seq, row.get('global_node_id', ''), row.get('selected_organism', ''))
                    print(f"[NCBI] Success: Fetched {acc}")
                else:
                    self.log_failure('NCBI', acc, "Invalid FASTA returned")
            else:
                error_info = response if isinstance(response, str) else "Failed"
                self.log_failure('NCBI', acc, error_info)
            time.sleep(1)

class EnsemblFetcher(BaseFetcher):
    def fetch_queue(self, queue_df):
        print(f"\n[Ensembl] Processing {len(queue_df)} sequences...")
        headers = {"Content-Type": "text/x-fasta"}
        for _, row in queue_df.iterrows():
            acc = row['target_accession']
            url = f"https://rest.ensembl.org/sequence/id/{acc}?type=protein"
            response = self._exponential_backoff_request('get', url, headers=headers)
            
            if isinstance(response, requests.Response) and response.status_code == 200:
                text = response.text.strip()
                if text and text.startswith('>'):
                    seq_lines = text.split('\n')[1:]
                    clean_seq = '\n'.join(seq_lines)
                    self.save_sequence('Ensembl', acc, clean_seq, row.get('global_node_id', ''), row.get('selected_organism', ''))
                    print(f"[Ensembl] Success: Fetched {acc}")
                else:
                    self.log_failure('Ensembl', acc, "Invalid FASTA returned")
            else:
                error_info = response if isinstance(response, str) else "Failed"
                self.log_failure('Ensembl', acc, error_info)
            time.sleep(1)

class PhytozomeFetcher(BaseFetcher):
    def fetch_queue(self, queue_df):
        print(f"\n[Phytozome] Processing {len(queue_df)} sequences...")
        for _, row in queue_df.iterrows():
            acc = row['target_accession']
            organism = row.get('selected_organism', '')
            print(f"[Phytozome] Resolving and fetching sequence for {acc}...")
            
            # Step 1: Try searching UniProt
            uniprot_acc = self._search_uniprot(acc)
            if uniprot_acc:
                print(f"[Phytozome] Resolved {acc} to UniProt accession {uniprot_acc}")
                url = f"https://rest.uniprot.org/uniprotkb/{uniprot_acc}.fasta"
                response = self._exponential_backoff_request('get', url)
                if isinstance(response, requests.Response) and response.status_code == 200:
                    seq_lines = response.text.strip().split('\n')[1:]
                    clean_seq = '\n'.join(seq_lines)
                    self.save_sequence('UniProt', uniprot_acc, clean_seq, row.get('global_node_id', ''), organism)
                    # Update accession mapping so the final metadata writer finds it
                    self.accession_to_hash[acc] = get_sequence_hash(clean_seq)
                    time.sleep(1)
                    continue
            
            # Step 2: Try searching NCBI protein
            ncbi_id = self._search_ncbi(acc, organism)
            if ncbi_id:
                print(f"[Phytozome] Resolved {acc} to NCBI protein ID {ncbi_id}")
                url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&id={ncbi_id}"
                response = self._exponential_backoff_request('get', url)
                if isinstance(response, requests.Response) and response.status_code == 200:
                    text = response.text.strip()
                    if text and text.startswith('>'):
                        seq_lines = text.split('\n')[1:]
                        clean_seq = '\n'.join(seq_lines)
                        self.save_sequence('NCBI', ncbi_id, clean_seq, row.get('global_node_id', ''), organism)
                        # Update accession mapping so the final metadata writer finds it
                        self.accession_to_hash[acc] = get_sequence_hash(clean_seq)
                        time.sleep(1)
                        continue
            
            self.log_failure('Phytozome', acc, "Could not resolve or fetch sequence from UniProt or NCBI")
            time.sleep(1)

    def _search_uniprot(self, query):
        search_term = query.split('.')[0]
        url = f"https://rest.uniprot.org/uniprotkb/search?query={search_term}&format=json"
        response = self._exponential_backoff_request('get', url)
        if isinstance(response, requests.Response) and response.status_code == 200:
            try:
                data = response.json()
                results = data.get('results', [])
                if results:
                    return results[0].get('primaryAccession')
            except Exception:
                pass
        return None

    def _search_ncbi(self, query, organism):
        search_term = query.split('.')[0]
        term = f"{search_term}[All Fields]"
        if organism and str(organism).lower() not in ['nan', 'none']:
            term += f" AND \"{organism}\"[Organism]"
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=protein&term={term}"
        response = self._exponential_backoff_request('get', url)
        if isinstance(response, requests.Response) and response.status_code == 200:
            import xml.etree.ElementTree as ET
            try:
                root = ET.fromstring(response.text)
                ids = [id_elem.text for id_elem in root.findall('.//IdList/Id')]
                if ids:
                    return ids[0]
            except Exception:
                pass
        # Fallback search without organism filter
        if organism and str(organism).lower() not in ['nan', 'none']:
            url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=protein&term={search_term}[All Fields]"
            response = self._exponential_backoff_request('get', url)
            if isinstance(response, requests.Response) and response.status_code == 200:
                import xml.etree.ElementTree as ET
                try:
                    root = ET.fromstring(response.text)
                    ids = [id_elem.text for id_elem in root.findall('.//IdList/Id')]
                    if ids:
                        return ids[0]
                except Exception:
                    pass
        return None

def migrate_metadata_schema(fasta_path: str, metadata_path: str):
    """If metadata has the old schema, migrate it to the new format."""
    if not os.path.exists(metadata_path):
        return
        
    # Read the first line to verify schema
    with open(metadata_path, "r", encoding="utf-8") as f:
        reader = csv.reader(f)
        try:
            headers = next(reader)
        except StopIteration:
            return
            
    if "uniprot_id" in headers and "target_db" not in headers:
        print("[Migration] Old metadata schema detected. Migrating to new schema...")
        
        # 1. Parse accession sequence hashes from the existing FASTA
        acc_to_hash = {}
        if os.path.exists(fasta_path):
            current_acc = None
            current_seq = []
            with open(fasta_path, "r", encoding="utf-8") as f:
                for line in f:
                    if line.startswith(">"):
                        if current_acc and current_seq:
                            acc_to_hash[current_acc] = get_sequence_hash("\n".join(current_seq))
                        # Try parsing custom header first
                        current_acc = parse_accession_from_header(line)
                        if current_acc == line.lstrip('>').strip().split()[0].upper():
                            # Fallback to raw uniprot format
                            current_acc = parse_raw_uniprot_accession(line)
                        current_seq = []
                    else:
                        current_seq.append(line.strip())
                if current_acc and current_seq:
                    acc_to_hash[current_acc] = get_sequence_hash("\n".join(current_seq))
                    
        # 2. Convert old rows to the new schema
        migrated_rows = []
        with open(metadata_path, "r", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                uniprot_id = row.get("uniprot_id", "").strip()
                node_id = row.get("global_node_id", "").strip()
                
                target_db = ""
                target_accession = ""
                retrieval_status = "missing_id"
                seq_hash = ""
                
                if uniprot_id and uniprot_id.lower() != 'nan':
                    target_db = "UniProt"
                    target_accession = uniprot_id.upper()
                    retrieval_status = "success"
                    seq_hash = acc_to_hash.get(target_accession, "")
                
                migrated_row = {
                    "global_node_id": node_id,
                    "target_db": target_db,
                    "target_accession": target_accession,
                    "retrieval_status": retrieval_status,
                    "sequence_hash": seq_hash,
                    "selected_protein_name": row.get("selected_protein_name", ""),
                    "selected_gene_name": row.get("selected_gene_name", ""),
                    "selected_organism": row.get("selected_organism", "")
                }
                # Clean NaNs and 'nan'/'none' strings in migrated rows too
                for k in migrated_row:
                    val = migrated_row[k]
                    if pd.isna(val) or val is None or str(val).strip().lower() in ['nan', 'none']:
                        migrated_row[k] = ""
                migrated_rows.append(migrated_row)
                
        # 3. Rewrite metadata file with the new headers
        new_headers = [
            "global_node_id",
            "target_db",
            "target_accession",
            "retrieval_status",
            "sequence_hash",
            "selected_protein_name",
            "selected_gene_name",
            "selected_organism"
        ]
        with open(metadata_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=new_headers)
            writer.writeheader()
            for r in migrated_rows:
                writer.writerow(r)
                
        print(f"[Migration] Successfully migrated {len(migrated_rows)} metadata rows.")

def load_two_tier_cache(fasta_path: str, metadata_path: str, log_filename: str):
    """Loads processed nodes (Tier 1), accession-to-hash mappings, and unique sequence hashes (Tier 2)."""
    processed_nodes = set()
    accession_to_hash = {}
    sequence_hashes = set()
    
    # Load hashes from FASTA
    if os.path.exists(fasta_path):
        current_seq = []
        with open(fasta_path, "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith(">"):
                    if current_seq:
                        sequence_hashes.add(get_sequence_hash("\n".join(current_seq)))
                    current_seq = []
                else:
                    current_seq.append(line.strip())
            if current_seq:
                sequence_hashes.add(get_sequence_hash("\n".join(current_seq)))
                
    # Load processed node IDs and mapping from Metadata CSV
    if os.path.exists(metadata_path):
        with open(metadata_path, "r", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                node_id = row.get('global_node_id')
                status = row.get('retrieval_status')
                acc = row.get('target_accession')
                seq_hash = row.get('sequence_hash')
                
                # Only mark as processed if we resolved it or explicitly skipped it (not failed)
                if node_id and status in ['success', 'family_only', 'missing_id']:
                    processed_nodes.add(node_id.strip())
                    
                if acc and status == 'success' and seq_hash:
                    accession_to_hash[acc.strip().upper()] = seq_hash
                    
    print(f"Cache: Loaded {len(processed_nodes)} processed entities, {len(accession_to_hash)} accession-to-hash matches, and {len(sequence_hashes)} unique sequence hashes.")
    return processed_nodes, accession_to_hash, sequence_hashes

def triage_row(row):
    """Applies the waterfall triage logic to determine target database and accession."""
    # Priority 1: UniProt
    if pd.notna(row.get('selected_uniprot_accession')) and str(row.get('selected_uniprot_accession')).strip():
        return pd.Series(['UniProt', str(row.get('selected_uniprot_accession')).strip(), 'queued'])
        
    # Priority 2: NCBI
    for col in ['selected_refseq', 'selected_geneid']:
        if pd.notna(row.get(col)) and str(row.get(col)).strip():
            return pd.Series(['NCBI', str(row.get(col)).strip(), 'queued'])
            
    # Priority 3: Ensembl
    for col in ['selected_ensembl_plants', 'selected_gramene', 'selected_tair']:
        if pd.notna(row.get(col)) and str(row.get(col)).strip():
            return pd.Series(['Ensembl', str(row.get(col)).strip(), 'queued'])
            
    # Priority 4: Phytozome
    phyto_id = None
    for col in ['selected_phytozome_gene_id', 'selected_phytozome_base_gene_id']:
        if pd.notna(row.get(col)) and str(row.get(col)).strip():
            phyto_id = str(row.get(col)).strip()
            break
    if phyto_id:
        return pd.Series(['Phytozome', phyto_id, 'queued'])
        
    # Guardrail: Family Only
    has_family = False
    for col in ['selected_interpro', 'selected_pfam', 'selected_family_id']:
        if pd.notna(row.get(col)) and str(row.get(col)).strip():
            has_family = True
            
    if has_family:
        return pd.Series([None, None, 'family_only'])
        
    # Nothing found
    return pd.Series([None, None, 'missing_id'])

def ingest_input_csvs(input_dir: str) -> pd.DataFrame:
    """Load, combine, and apply triage to CSV files in the input directory."""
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
    
    # Run the triage waterfall
    combined_df[['target_db', 'target_accession', 'retrieval_status']] = combined_df.apply(triage_row, axis=1)
    
    # Priority sorting: queued (0) > family_only (1) > missing_id (2)
    status_priority = {'queued': 0, 'family_only': 1, 'missing_id': 2}
    combined_df['_priority'] = combined_df['retrieval_status'].map(status_priority)
    
    # Sort by priority and drop duplicates on global_node_id keeping the highest priority mapping
    combined_df = combined_df.sort_values(by='_priority')
    combined_df = combined_df.drop_duplicates(subset=['global_node_id'], keep='first')
    combined_df = combined_df.drop(columns=['_priority'], errors='ignore')
    
    # Clean target_accession without turning nulls/nans into literal strings
    if 'target_accession' in combined_df.columns:
        combined_df['target_accession'] = combined_df['target_accession'].apply(
            lambda x: str(x).strip().upper() if pd.notna(x) and x is not None and str(x).strip().lower() not in ['nan', 'none'] else None
        )
    
    print(f"Ingested {initial_count} total rows. Deduplicated to {len(combined_df)} unique entities by global_node_id.")
    return combined_df

def run_pipeline(input_dir: str, output_dir: str, force: bool):
    """Execute the multi-database creator pipeline."""
    print("Starting Multi-DB FASTA Pipeline...")
    
    fasta_output = os.path.join(output_dir, "psfd_sequences.fasta")
    metadata_output = os.path.join(output_dir, "sequence_metadata.csv")
    os.makedirs(output_dir, exist_ok=True)
    
    run_timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    log_filename = os.path.join(output_dir, f"failed_accessions_{run_timestamp}.log")

    # Migrate metadata schema if old format is present
    if not force:
        migrate_metadata_schema(fasta_output, metadata_output)

    df = ingest_input_csvs(input_dir)
    if df.empty:
        print("No valid data to process. Exiting.")
        return
        
    processed_nodes, accession_to_hash, sequence_hashes = set(), {}, set()
    if not force:
        processed_nodes, accession_to_hash, sequence_hashes = load_two_tier_cache(fasta_output, metadata_output, log_filename)

    # Filter out entities that are already successfully processed
    df = df[~df['global_node_id'].isin(processed_nodes)]
    
    if df.empty:
        print("All rows in the input CSV have already been successfully processed. Exiting.")
        return

    # Add missing sequence_hash column if not there
    df['sequence_hash'] = ""

    # Keep a strict set of columns for the metadata CSV
    fieldnames = [
        "global_node_id",
        "target_db",
        "target_accession",
        "retrieval_status",
        "sequence_hash",
        "selected_protein_name",
        "selected_gene_name",
        "selected_organism"
    ]
    
    # Make sure file header exists
    if not os.path.exists(metadata_output):
        with open(metadata_output, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()

    # Process "family_only" and "missing_id" rows (no fetch, omitted from success-only metadata CSV)
    no_fetch_df = df[df['retrieval_status'].isin(['family_only', 'missing_id'])]
    if not no_fetch_df.empty:
        print(f"Skipping writing {len(no_fetch_df)} family_only or missing_id rows to success-only metadata CSV.")

    # Process queued items
    queued_df = df[df['retrieval_status'] == 'queued']
    if queued_df.empty:
        print("No new sequences to fetch. Pipeline finished.")
        return

    # 1. Separate queue into already-cached accession mapping vs. uncached
    cached_queued = queued_df[queued_df['target_accession'].isin(accession_to_hash)]
    uncached_queued = queued_df[~queued_df['target_accession'].isin(accession_to_hash)]

    # 2. Write cached queued items to metadata immediately (no network call needed)
    if not cached_queued.empty:
        print(f"Writing {len(cached_queued)} cached accession rows directly to metadata (Tier 1 hits)...")
        with open(metadata_output, "a", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
            for _, row in cached_queued.iterrows():
                row_dict = row.to_dict()
                acc = row_dict['target_accession']
                row_dict['sequence_hash'] = accession_to_hash[acc]
                row_dict['retrieval_status'] = 'success'
                write_dict = {field: row_dict.get(field, "") for field in fieldnames}
                for k in write_dict:
                    val = write_dict[k]
                    if pd.isna(val) or val is None or str(val).strip().lower() in ['nan', 'none']:
                        write_dict[k] = ""
                writer.writerow(write_dict)

    # 3. For uncached accessions, deduplicate to fetch each unique accession exactly once
    if not uncached_queued.empty:
        fetch_queue_df = uncached_queued.drop_duplicates(subset=['target_accession'])
        print(f"Need to query {len(fetch_queue_df)} unique accessions from APIs (total rows affected: {len(uncached_queued)})")
        
        # Dispatch to Fetchers
        failed_accessions = set()
        fetchers = {
            'UniProt': UniProtFetcher(fasta_output, metadata_output, log_filename, accession_to_hash, sequence_hashes, failed_accessions),
            'NCBI': NCBIFetcher(fasta_output, metadata_output, log_filename, accession_to_hash, sequence_hashes, failed_accessions),
            'Ensembl': EnsemblFetcher(fasta_output, metadata_output, log_filename, accession_to_hash, sequence_hashes, failed_accessions),
            'Phytozome': PhytozomeFetcher(fasta_output, metadata_output, log_filename, accession_to_hash, sequence_hashes, failed_accessions)
        }

        try:
            for db_name, fetcher in fetchers.items():
                db_queue = fetch_queue_df[fetch_queue_df['target_db'] == db_name]
                if not db_queue.empty:
                    fetcher.fetch_queue(db_queue)
        except KeyboardInterrupt:
            print("\nPipeline interrupted by user. Gracefully exiting...")
            return

        # 4. Now save the metadata rows for all uncached queued items
        print("Writing final API-fetched rows to metadata...")
        with open(metadata_output, "a", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
            for _, row in uncached_queued.iterrows():
                row_dict = row.to_dict()
                acc = row_dict['target_accession']
                
                if acc in accession_to_hash:
                    row_dict['sequence_hash'] = accession_to_hash[acc]
                    row_dict['retrieval_status'] = 'success'
                    
                    write_dict = {field: row_dict.get(field, "") for field in fieldnames}
                    for k in write_dict:
                        val = write_dict[k]
                        if pd.isna(val) or val is None or str(val).strip().lower() in ['nan', 'none']:
                            write_dict[k] = ""
                    writer.writerow(write_dict)

    print(f"\nPipeline execution finished.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Multi-DB Sequence Fetcher Engine")
    parser.add_argument("--input", "-i", default="input_database", help="Path to input directory containing CSV files (default: 'input_database').")
    parser.add_argument("--output", "-o", default="output_database", help="Path to output directory (default: 'output_database').")
    parser.add_argument("--force", "-f", action="store_true", help="Force re-download of all sequences, ignoring existing cache.")
    args = parser.parse_args()

    run_pipeline(args.input, args.output, args.force)
