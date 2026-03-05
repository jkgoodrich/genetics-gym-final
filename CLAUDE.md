# genetics-gym-final Project Reference

## Project Overview

Pipeline for importing, formatting, and analyzing missense variant scores (VSMs) across ~15 predictors. Outputs Hail Tables and TSVs for downstream analysis. Uses GRCh38.

Key repos:
- **genetics-gym-final** (`/Users/jgoodric/PycharmProjects/genetics-gym-final`) — this repo
- **gnomad_methods** (`/Users/jgoodric/PycharmProjects/gnomad_methods`) — shared gnomAD utilities (zipped with pyfiles)
- **genetics_gym_cleaned** (`/Users/jgoodric/PycharmProjects/genetics_gym_cleaned`) — reference cleaned version of this pipeline

## Project Structure

| Path | Purpose |
|------|---------|
| `resources/constants.py` | Field name constants (`UNIPROT_ID_FIELD`, `AA_POS_FIELD`, etc.) and score config groups |
| `resources/resources.py` | GCS path definitions using `TableResource`; `UNIPROT_MAPPING_RESOURCES` dict |
| `resources/paths.py` | Output write paths (`WRITE_VSM_TABLES_PATH`, `FORMATTED_VSM_HT_PATHS`) |
| `resources/functions.py` | `locus_alleles_to_chr_pos_ref_alt()` helper |
| `data_preprocessing/import_scores.py` | **Canonical entry point** — unified import pipeline for all scores |
| `data_preprocessing/VSMs/1_import_each_VSM_to_ht/` | Legacy per-score import scripts (kept for reference) |
| `data_preprocessing/linkers/` | Scripts to build GENCODE and UniProt linker tables |

## Dataproc Submission

**Cluster:** `jg3`

**IMPORTANT:** Always use an **absolute path** for the script — the zip step `cd`s into `gnomad_methods`, so relative paths break.

```bash
export PATH="/Users/jgoodric/google-cloud-sdk/bin:/usr/bin:/usr/local/bin:$PATH"
source /Users/jgoodric/miniconda3/etc/profile.d/conda.sh && conda activate hail

rm -f /tmp/pyfiles.zip
# Run from genetics-gym-final root:
zip -r /tmp/pyfiles.zip resources/ -x '*.pyc' '*__pycache__*'
# Zip linkers/ from data_preprocessing/ so it's importable as 'linkers.*':
cd /Users/jgoodric/PycharmProjects/genetics-gym-final/data_preprocessing
zip -r /tmp/pyfiles.zip linkers/ -x '*.pyc' '*__pycache__*'
cd /Users/jgoodric/PycharmProjects/gnomad_methods
zip -r /tmp/pyfiles.zip gnomad/ -x '*.pyc' '*__pycache__*' '*.DS_Store'

# Use absolute path for script (cwd is now gnomad_methods):
hailctl dataproc submit jg3 \
  /Users/jgoodric/PycharmProjects/genetics-gym-final/data_preprocessing/import_scores.py \
  --pyfiles /tmp/pyfiles.zip -- --resources esm1b --overwrite
```

## import_scores.py Pipeline

The `import_score()` function runs these steps in order:
1. `hl.import_table()` with `import_args`
2. `parse_func(ht)` — constructs `locus`/`alleles`, resolves identifiers, adds new fields
3. `rename_fields` — applied after parse
4. `repartition(n_partitions)`
5. `key_by("locus", "alleles")`
6. `select(select_fields)` — key fields are auto-preserved

**Key CLI flags:** `--scores <name>`, `--overwrite`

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

# Linker tables (completed)
gs://gnomad-julia/genetics_gym/linkers/gencode_v39_positions.ht          # 125M rows
gs://gnomad-julia/genetics_gym/linkers/gencode_v39_uniprot_map.ht        # 107K rows
gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v39_cds.ht
```

## UniProt Resources

`UNIPROT_MAPPING_RESOURCES` in `resources/resources.py`: `{release: {db: TableResource}}`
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

## Known Gotchas

- **`VEP_ANNOTATED_CONTEXT`** is the correct resource name (old scripts used `CONTEXT_VEP_ANNOTATED`)
- **GTF import** needs `force=True` (not block-gzipped)
- **GENCODE FASTA** transcript IDs have version suffixes (`.4`) — strip with `.split("\\.")[0]`
- **FASTA `wholetext=True`** produces 1 partition — always `repartition(100)` after loading
- **`ht.get()` doesn't exist on Hail Tables** — use `field in ht.row` to check field existence
- **Absolute script path** required for `hailctl dataproc submit` due to zip step changing cwd

## Dependencies

- **hail** — distributed genomics framework
- **gnomad** (gnomad_methods) — shared gnomAD utilities
- Python 3.8+, GCS access via `GOOGLE_APPLICATION_CREDENTIALS`
