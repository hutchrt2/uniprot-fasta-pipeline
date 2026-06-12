# UniProt FASTA Pipeline

A command-line Python utility to fetch protein sequences and metadata from UniProt to construct local databases optimized for MMseqs2 query/indexing.

## Features

- **High-Throughput Batch Fetching**: Queries the UniProt REST API in configurable batches (default: 100 sequences) to optimize network roundtrips.
- **Fail-Safe Fallback**: If a batch request fails due to network hiccups, the script automatically drops down to standard 1-by-1 queries with exponential backoff retries.
- **Incremental Cache**: Parses existing FASTA database files to index already-fetched accession IDs, preventing redundant network requests on subsequent runs.
- **Flexible Configuration**: Configurable input directories, output directories, batch sizes, and cache overrides via command-line arguments.
- **Error Resilient**: Captures and logs unsuccessful fetches (e.g., 404 accessions) to a run-specific log file for subsequent audit.
- **Interruptible Execution**: Catches `Ctrl+C` interrupts gracefully, saving metadata and FASTA files up to the point of exit.

## Setup & Installation

Install the required Python packages:

```bash
pip install -r requirements.txt
```

## Directory Structure

```
├── uniprot-fasta-pipeline.py    # Pipeline execution script
├── input_database/              # Default directory for source CSV maps
├── output_database/             # Default directory for generated databases
├── requirements.txt             # Project dependencies
└── LICENSE                      # Project license (MIT)
```

## Usage

Place CSV mapping files containing a column header named `selected_uniprot_accession` in your input directory, then execute the script.

### Default Execution

Reads CSVs from `./input_database/` and outputs the constructed database to `./output_database/`:

```bash
python uniprot-fasta-pipeline.py
```

### Advanced CLI Options

Configure directory paths and fetching parameters using standard arguments:

```bash
python uniprot-fasta-pipeline.py \
    --input my_csv_folder \
    --output custom_output \
    --batch-size 50 \
    --force
```

### Options

| Flag | Long Option | Description | Default |
| --- | --- | --- | --- |
| `-i` | `--input` | Directory containing source CSV files to ingest. | `input_database` |
| `-o` | `--output` | Target directory for generated database files. | `output_database` |
| `-b` | `--batch-size`| Number of accession IDs to query per request (Max: 100). | `100` |
| `-f` | `--force` | Force re-download of all accessions, ignoring cache. | `False` |

## Output Files

The pipeline automatically creates the specified output directory and generates:

- `psfd_sequences.fasta`: Unified database containing fetched sequence records in FASTA format.
- `sequence_metadata.csv`: Accompanying metadata table matching the fetched records.
- `failed_accessions_*.log`: Log files mapping accessions that failed to resolve, along with their specific error code.

## License

This project is licensed under the [MIT License](LICENSE).
