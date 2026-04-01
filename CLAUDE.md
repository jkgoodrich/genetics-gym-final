# genetics-gym-final Project Reference

## Project Overview

Pipeline for importing, formatting, and analyzing missense variant scores (VSMs) across ~15 predictors. Outputs Hail Tables and TSVs for downstream analysis. Uses GRCh38.

Key repos:
- **genetics-gym-final** — this repo
- **gnomad_methods** — shared gnomAD utilities (zipped with pyfiles)
- **genetics_gym_cleaned** — reference cleaned version of this pipeline

## Project Structure

```
genetics-gym-final/
├── genetics_gym/                 # Top-level package (matches gnomad_methods/gnomad_constraint convention)
│   ├── __init__.py
│   ├── resources/                # Configuration and paths
│   │   ├── constants.py          # Field name constants, score config groups
│   │   ├── resources.py          # GCS path definitions using TableResource
│   │   ├── paths.py              # Output write paths
│   │   └── functions.py          # locus_alleles_to_chr_pos_ref_alt() helper
│   └── utils/                    # Shared utility modules
│       ├── __init__.py
│       ├── importing.py          # import_score(), 16 parse_*() functions, get_scores_config()
│       ├── validation.py         # validate_*(), log_*(), shared helpers, validator registries
│       ├── combining.py          # rekey_base_linker(), combine_scores()
│       ├── linkers.py            # GENCODE FASTA/CDS functions, build_gencode_cds_overlap_ht()
│       └── uniprot.py            # UniProt XML/DAT parsing, API queries, isoform mapping
├── data_preprocessing/           # CLI entry-point scripts
│   ├── import_vsm.py             # CLI: import raw scores → checkpoint HTs
│   ├── validate_vsm.py           # CLI: validate imported scores (UniProt mapping checks)
│   ├── create_linkers.py         # CLI: build GENCODE + UniProt linker tables
│   ├── combine_vsm.py            # CLI: combine all scores onto missense linker
│   └── map_vsm.py                # CLI: join VSM tables with linkers (placeholder)
├── score_methods.md              # Score documentation
└── data_preprocessing_OLD/       # LEGACY (kept for reference, not used)
    ├── import_scores.py          # Original monolith (2579 lines)
    ├── linkers/                  # Original linker scripts
    └── VSMs/                     # Original per-score import scripts
```

## Dataproc Submission

**IMPORTANT:** Always use an **absolute path** for the script — the zip step `cd`s into `gnomad_methods`, so relative paths break.

```bash
conda activate hail

rm -f /tmp/pyfiles.zip
# Run from genetics-gym-final root — zip genetics_gym/ package:
cd /path/to/genetics-gym-final
zip -r /tmp/pyfiles.zip genetics_gym/ -x '*.pyc' '*__pycache__*'
cd /path/to/gnomad_methods
zip -r /tmp/pyfiles.zip gnomad/ -x '*.pyc' '*__pycache__*' '*.DS_Store'

# Import example (use absolute path for script):
hailctl dataproc submit <cluster> \
  /absolute/path/to/data_preprocessing/import_vsm.py \
  --pyfiles /tmp/pyfiles.zip -- --resources esm1b --overwrite

# Validate example:
hailctl dataproc submit <cluster> \
  /absolute/path/to/data_preprocessing/validate_vsm.py \
  --pyfiles /tmp/pyfiles.zip -- --resources esm1b --query-reasons

# Create linkers example:
hailctl dataproc submit <cluster> \
  /absolute/path/to/data_preprocessing/create_linkers.py \
  --pyfiles /tmp/pyfiles.zip -- --build-gencode-tables --gencode-version v44 --overwrite
```

## CLI Entry Points

Each CLI script exposes a `get_parser()` function for its argparse parser. `sphinx-argparse` auto-documents these in the Sphinx HTML docs. All scripts accept `--tmp-dir` (default: `TMP_DIR` from `resources/paths.py`; `create_linkers.py` uses `LINKER_TMP_DIR`).

### data_preprocessing/import_vsm.py
```
--resources <name> [<name> ...]   # Scores to import
--all-resources                    # Import all scores
--overwrite                        # Overwrite existing output
```

### data_preprocessing/validate_vsm.py
```
--resources <name> [<name> ...]   # Scores to validate
--all-resources                    # Validate all scores
--query-reasons                    # Query UniProt API for mismatch explanations
--overwrite                        # Overwrite validation output
```

### data_preprocessing/create_linkers.py
```
--build-gencode-tables             # Build GENCODE tables (transcript-level + CDS overlap)
--gencode-version v39              # GENCODE version (default: v39; also v38, v44)
--build-uniprot-map                # Build GENCODE-UniProt map
--build-uniprot-isoform-map        # Build UniProt isoform mapping from XML/DAT
--release 2021_04                  # UniProt release
--join-uniprot-mappings            # Join two UniProt releases
--release2 2025_10                 # Second release (for joining)
--extract-human-dat                # Extract human entries from TrEMBL DAT
--overwrite
```

## genetics_gym/utils/validation.py Organization

Four sections, each with a comment header:
1. **Shared helpers** — `_get_canonical_uniprot_ht`, `_get_all_isoforms_uniprot_ht`, `_validate_bare_uniprot_mapping`, `_reconstruct_and_match_sequences`, `_validate_coverage`, `_log_coverage_summary`, `_log_sequence_match_summary`
2. **Validation functions** — all `validate_*()` functions
3. **Log functions** — all `log_*()` functions
4. **Validator registries** — `VALIDATORS`, `COVERAGE_VALIDATORS`, `SEQUENCE_VALIDATORS`

Functions with unique logic (not delegated to helpers): `validate_esm1b` (custom sprot keying by isoform ID), `validate_misfit` (GENCODE v38 cross-check), `validate_cpt` (entry_name lookup), `validate_popeve`/`log_popeve` (simpler schema).

## GCS Path Centralization

All GCS output paths live in `genetics_gym/resources/paths.py` (`IMPORTED_VSM_PATH`, `VSM_VALIDATION_PATH`). No hardcoded `gs://` paths outside `genetics_gym/resources/` and `genetics_gym/utils/uniprot.py` (which defines its own input path constants).

## import_score() Pipeline

The `import_score()` function in `genetics_gym/utils/importing.py` runs these steps in order:
1. `hl.import_table()` with `import_args`
2. `parse_func(ht)` — constructs `locus`/`alleles`, resolves identifiers, adds new fields
3. `rename_fields` — applied after parse
4. `repartition(n_partitions)`
5. `key_by("locus", "alleles")`
6. `select(select_fields)` — key fields are auto-preserved

### Score-Specific Notes

| Score | Key Notes |
|-------|-----------|
| **esm1b** | Resolves bare UniProt accessions → canonical isoform IDs via UniProt 2021_04 sprot HT; adds `original_uniprot_isoform_id` |
| **misfit** | V1.5 single-file format; `Chrom` has no "chr" prefix — must prepend; uses sprot+trembl union |
| **am_canonical** | Uses protein-level file (`AlphaMissense_aa_substitutions.tsv.gz`), not the genomic file. Keyed by `(aa_pos, aa_ref, aa_alt, uniprot_id)`. `protein_variant` (e.g. `A2C`) parsed into ref/pos/alt at import. |
| **polyphen** | Original final script has bugs (`POLYPHE2_PATH` undefined, `ranscript_consequences` typo) |

## GCS Paths

```
# Input VSM scores
gs://missense-scoring/                        # most raw scores
gs://missense-scoring/misfit_2025/MisFit_V1.5_SNV.txt.gz
gs://gnomad-julia/genetics_gym/              # project root

# Output tables
gs://gnomad-julia/genetics_gym/vsm_tables/   # WRITE_VSM_TABLES_PATH
gs://gnomad-julia/genetics_gym/imported_vsm/ # checkpoint HTs from data_preprocessing/import_vsm.py

# Linker tables (completed)
gs://gnomad-julia/genetics_gym/linkers/gencode_v39_positions.ht          # 125M rows
gs://gnomad-julia/genetics_gym/linkers/gencode_v39_uniprot_map.ht        # 107K rows
gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v39_cds.ht
```

## UniProt Resources

`UNIPROT_MAPPING_RESOURCES` in `genetics_gym/resources/resources.py`: `{release: {db: TableResource}}`
- Releases: `2021_02`, `2021_03`, `2021_04`, `2022_02`, `2025_10`
- DBs: `sprot`, `trembl`
- **ESM1B + MisFit use 2021_04**
- HT schema: `id`, `uniprot_id` (bare), `uniprot_isoform_id` (e.g. "P12345-1"), `isoform_canonical` (bool), `sequence`
- UniProt HTs have no key (`Key: []`) — always filter/join explicitly

## MisFit V1.5 Format

File: `gs://missense-scoring/misfit_2025/MisFit_V1.5_SNV.txt.gz`

Columns: `Chrom Pos Ref Alt UniprotID Symbol GeneID TranscriptID Ensembl_protein_position Uniprot_position AA_ref AA_alt MisFit_D MisFit_S`

- `Chrom` has no "chr" prefix (e.g. `"1"`, not `"chr1"`)
- All mapping info embedded in the SNV file — no separate per-protein mapping needed

## Linker Tables

| Table | GCS Path | Rows |
|-------|----------|------|
| GENCODE Transcripts | `gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v39_transcripts.ht` | 107,413 |
| GENCODE Translations | `gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v39_translations.ht` | 107,413 |
| GENCODE CDS | `gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v39_cds.ht` | 107,413 |
| GENCODE Positions | `gs://gnomad-julia/genetics_gym/linkers/gencode_v39_positions.ht` | 125,132,421 |
| GENCODE-UniProt Map | `gs://gnomad-julia/genetics_gym/linkers/gencode_v39_uniprot_map.ht` | 107,413 |

## Dataproc Best Practices

- **Always test first**: Before running any pipeline step at full scale, run with `--test` (or `--test-gene PCSK9` for linker builds) to verify correctness on a small subset. Only run the full pipeline after confirming the test passes.

## Known Gotchas

- **Use `hl.filter_intervals` instead of `ht.filter`** for locus-based subsetting — it prunes partitions and is orders of magnitude faster on large tables like the VEP context
- **`VEP_ANNOTATED_CONTEXT`** is the correct resource name (old scripts used `CONTEXT_VEP_ANNOTATED`)
- **GTF import** needs `force=True` (not block-gzipped)
- **GENCODE FASTA** transcript IDs have version suffixes (`.4`) — strip with `.split("\\.")[0]`
- **FASTA `wholetext=True`** produces 1 partition — always `repartition(100)` after loading
- **`ht.get()` doesn't exist on Hail Tables** — use `field in ht.row` to check field existence
- **Absolute script path** required for `hailctl dataproc submit` due to zip step changing cwd
- **sprot/trembl schema mismatch** for 2021_04: `protein_existence` (int32 vs str) and `features.start/end` (int32 vs str). Always `.select()` only needed fields before `.union()`
- **Docstring literal blocks** — use `::` (not `:`) before indented blocks in docstrings, otherwise Sphinx collapses whitespace. Example: `Output schema::` not `Output schema:`
- **Checkpoint after filtering in test mode** — when filtering HTs to a test gene, always checkpoint the filtered HT to a temp file before using it in joins. Without a checkpoint, Hail re-evaluates the filter lazily during the join, scanning the entire source table. This is especially important for protein-keyed scores where `ht.filter()` (not `filter_intervals`) is needed.
- **Hail `select()` cannot include key fields** — key fields are auto-preserved by `select()`. Including a key field in `select_fields` causes `"cannot overwrite key field"` error.

## Code Style & Pre-commit

`.pre-commit-config.yaml` enforces formatting on all non-legacy code (top-level `exclude: "^data_preprocessing_OLD/"`):
- **black** (24.3.0, `--preview`)
- **isort** (5.12.0, `--profile black`)
- **pydocstyle** (`--convention=pep257`) — all public modules, packages, functions, and classes need docstrings
- **end-of-file-fixer**, **trailing-whitespace**, **check-yaml**

No lazy imports — always use top-level imports unless needed to resolve circular imports.

**Utils function I/O rules:**
- `genetics_gym/utils/` functions must be pure transformations: take Hail Tables in, return Hail Tables out.
- No reading from file paths or resource constants inside `genetics_gym/utils/` functions (no `hl.read_table()`, `resource.ht()`, etc.).
- No writing to paths inside `genetics_gym/utils/` functions (no `.write()`, `.checkpoint()`).
- All I/O (reading inputs, writing outputs) belongs in CLI scripts (`data_preprocessing/`).
- Utils functions taking a single Hail Table should name the parameter ``ht``; use descriptive names only when taking multiple HTs.
- FASTA/file format converters (e.g., `convert_fasta_to_table`) are an exception — they take explicit paths as parameters.

Run `pre-commit run --all-files` to check. Hooks run automatically on `git commit`.

Build docs: `cd docs && ./build.sh` — generates API reference for `data_preprocessing/` and `genetics_gym/` into `docs/html/`.

## Dependencies

- **hail** — distributed genomics framework
- **gnomad** (gnomad_methods) — shared gnomAD utilities
- Python 3.8+, GCS access via `GOOGLE_APPLICATION_CREDENTIALS`
