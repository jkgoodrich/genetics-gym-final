# genetics-gym-final

Pipeline for importing, formatting, and analyzing missense variant scores (VSMs) across ~15 predictors. Outputs Hail Tables and TSVs for downstream analysis. Uses GRCh38.

## Pipeline

The pipeline has four stages, each driven by a CLI script in `data_preprocessing/`:

1. **Import** (`import_vsm.py`) -- Reads raw score files (TSVs, Hail Tables) from GCS, parses them into a standardized schema with `locus`/`alleles` or protein-level keys, and writes checkpoint Hail Tables.
2. **Validate** (`validate_vsm.py`) -- Checks imported scores against UniProt reference data: verifies accession mapping, sequence coverage, and amino acid sequence agreement. Optionally queries the UniProt API to explain mismatches.
3. **Link** (`create_linkers.py`) -- Builds reference tables that map between coordinate systems: GENCODE transcript/CDS/position tables and GENCODE-to-UniProt mapping tables. These linkers enable joining genomic-coordinate scores with protein-coordinate scores.
4. **Map** (`map_vsm.py`) -- Joins imported VSM tables with linker tables to produce unified output (in progress).

## Project Structure

```
genetics-gym-final/
├── genetics_gym/                 # Top-level package
│   ├── __init__.py
│   ├── resources/                # Configuration and paths
│   │   ├── constants.py          # Field name constants, score config groups
│   │   ├── resources.py          # GCS path definitions using TableResource
│   │   ├── paths.py              # Output write paths
│   │   └── functions.py          # locus_alleles_to_chr_pos_ref_alt() helper
│   └── utils/                    # Shared utility modules
│       ├── importing.py          # import_score(), parse_*() functions, get_scores_config()
│       ├── validation.py         # validate_*(), log_*(), shared helpers, validator registries
│       ├── linkers.py            # GENCODE FASTA/CDS functions, build_gencode_cds_overlap_ht()
│       └── uniprot.py            # UniProt XML/DAT parsing, API queries, isoform mapping
├── data_preprocessing/           # CLI entry-point scripts
│   ├── import_vsm.py             # Import raw scores → checkpoint HTs
│   ├── validate_vsm.py           # Validate imported scores (UniProt mapping checks)
│   ├── create_linkers.py         # Build GENCODE + UniProt linker tables
│   └── map_vsm.py                # Join VSM tables with linkers (placeholder)
├── docs/                         # Sphinx documentation
└── data_preprocessing_OLD/       # Legacy code (kept for reference)
```

## Dependencies

- **[Hail](https://hail.is/)** -- distributed genomics framework
- **[gnomad_methods](https://github.com/broadinstitute/gnomad_methods)** -- shared gnomAD utilities
- Python 3.8+, GCS access via `GOOGLE_APPLICATION_CREDENTIALS`

## Usage

Scripts are submitted to a Dataproc cluster via `hailctl`. The `genetics_gym/` package (plus `gnomad_methods`) is zipped and passed as `--pyfiles`:

```bash
# Build pyfiles zip
cd /path/to/genetics-gym-final
zip -r /tmp/pyfiles.zip genetics_gym/ -x '*.pyc' '*__pycache__*'
cd /path/to/gnomad_methods
zip -r /tmp/pyfiles.zip gnomad/ -x '*.pyc' '*__pycache__*' '*.DS_Store'

# Import scores
hailctl dataproc submit <cluster> \
  /absolute/path/to/data_preprocessing/import_vsm.py \
  --pyfiles /tmp/pyfiles.zip -- --resources esm1b --overwrite

# Validate scores
hailctl dataproc submit <cluster> \
  /absolute/path/to/data_preprocessing/validate_vsm.py \
  --pyfiles /tmp/pyfiles.zip -- --resources esm1b --query-reasons

# Build linker tables
hailctl dataproc submit <cluster> \
  /absolute/path/to/data_preprocessing/create_linkers.py \
  --pyfiles /tmp/pyfiles.zip -- --build-gencode-v44-cds --overwrite
```

Each CLI script exposes a `get_parser()` function; run with `--help` for full argument details, or see the Sphinx docs.
