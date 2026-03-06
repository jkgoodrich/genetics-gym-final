# data_preprocessing

CLI entry-point scripts for importing, validating, and linking missense variant scores. These are thin wrappers that call into `utils/` and are submitted to Dataproc via `hailctl dataproc submit`.

## Scripts

| Script | Description |
|--------|-------------|
| `import_vsm.py` | Import raw scores into checkpoint Hail Tables |
| `validate_vsm.py` | Validate imported scores (UniProt mapping, coverage, sequence checks) |
| `create_linkers.py` | Build GENCODE and UniProt linker tables |
| `map_vsm.py` | Join VSM tables with linkers (placeholder) |

## Usage

See the top-level [README](../README.md) for the full Dataproc submission pattern. Each script supports `--help` for argument details.

```bash
hailctl dataproc submit <cluster> \
  /absolute/path/to/data_preprocessing/import_vsm.py \
  --pyfiles /tmp/pyfiles.zip -- --resources esm1b --overwrite
```
