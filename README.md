# psfd-sequence-fetcher (Multi-DB FASTA Pipeline)

A highly robust, multi-source sequence retrieval engine to ingest biological identifier mappings and dynamically route sequence requests to correct biological REST APIs (UniProt, NCBI, Ensembl, Phytozome) while outputting everything to a single, unified local database optimized for MMseqs2/ESM-2 query/indexing.

## Features

- **Triage & Waterfall Logic**: Automatically parses input mapping files and cascades query resolution in priority order:
  1. `selected_uniprot_accession` or `representative_uniprot_accession` (Target: UniProt KB API)
  2. `selected_refseq` or `selected_geneid` (Target: NCBI E-utilities API)
  3. `selected_ensembl_plants`, `selected_gramene`, or `selected_tair` (Target: Ensembl REST API)
  4. Phytozome Locus Tag (`selected_phytozome_gene_id` or `selected_phytozome_base_gene_id`) resolved via UniProt search and NCBI E-utilities APIs.
- **Phytozome Locus Tag Normalization**: Automatically normalizes Phytozome IDs to maximize API search resolution:
  - Preserves the first two dot-separated segments for soybean locus tags (e.g. `Glyma.08G281600` instead of splitting to `Glyma`), preventing incorrect multi-gene mapping.
  - Strips transcript/protein suffixes (e.g. `_P01`, `_T01`) using regex (`_[PT]\d+$`) to resolve maize and tomato genes at the gene lookup level.
  - **Automated Rice Locus Mapping**: Automatically maps Rice MSU locus IDs (`LOC_Os*`) to their corresponding RAP-DB (`Os*`) identifiers using an embedded official conversion dictionary. This circumvents an upstream pipeline oversight where RAP-DB mappings were omitted, ensuring perfect 1:1 API resolution against primary protein databases like UniProt.
- **Extensible API Fetchers**: Modular fetcher classes inheriting from `BaseFetcher`, featuring built-in exponential backoff retry protocol to handle 429 and 500 status codes politely.
- **Log Relocation & Run Statistics**: Relocates logs to a dedicated `./logs/` directory (configurable via `-l` / `--logs`) and automatically appends detailed execution statistics (run time, cache hits, successfully fetched IDs) at the end of the execution.
- **Two-Tier Cache Manager**:
  - **Tier 1 (Accession Cache)**: Skips querying previously retrieved or failed accessions, saving substantial network bandwidth.
  - **Tier 2 (Post-Fetch Hash Deduplication)**: Computes a SHA-256 hash of the amino acid sequence. If the sequence is already in the database, it logs the new metadata without duplicating the FASTA record.
- **Node-Level Deduplication**: Tracks completed source node IDs, preventing duplicate metadata writing and redundant processing across subsequent script runs.
- **Automatic Database Schema Migration**: Automatically detects and migrates older UniProt-only metadata formats to the new multi-source metadata schema.

## Setup & Installation

Install the required Python packages:

```bash
pip install -r requirements.txt
```

## Directory Structure

```
├── multi-db-fasta-pipeline.py   # Refactored pipeline script
├── input_database/              # Default directory for source CSV maps
├── output_database/             # Default directory for generated databases
├── requirements.txt             # Project dependencies
└── LICENSE                      # Project license (MIT)
```

## Usage

Place CSV mapping files containing normalization columns in your input directory, then execute the script.

### Default Execution

Reads CSVs from `./input_database/` and outputs the constructed database to `./output_database/`:

```bash
python multi-db-fasta-pipeline.py
```

### Advanced CLI Options

Configure directory paths and cache overrides using arguments:

```bash
python multi-db-fasta-pipeline.py \
    --input my_csv_folder \
    --output custom_output \
    --force
```

### Options

| Flag | Long Option | Description | Default |
| --- | --- | --- | --- |
| `-i` | `--input` | Directory containing source CSV files to ingest. | `input_database` |
| `-o` | `--output` | Target directory for generated database files. | `output_database` |
| `-f` | `--force` | Force re-download of all accessions, ignoring cache. | `False` |

## Output Files

The pipeline automatically creates the specified output directory and generates:

- `psfd_sequences.fasta`: Unified database containing fetched sequence records in FASTA format, with headers formatted as: `>{global_node_id} | {source_database}:{accession} | {selected_organism}`.
- `sequence_metadata.csv`: Accompanying metadata table containing only successful retrievals, linking entities, accessions, status, and sequence hashes (failed, family_only, and missing_id entries are excluded to guarantee a strict 1-to-1 mapping with the FASTA database).
- `failed_accessions_*.log`: Log files mapping accessions that failed to resolve, along with the specific error code.

## License

This project is licensed under the [MIT License](LICENSE).
