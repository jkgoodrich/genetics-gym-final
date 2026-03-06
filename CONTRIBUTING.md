# Contributing

## Setup

1. Use the `hail` conda environment:
   ```bash
   source /path/to/miniconda3/etc/profile.d/conda.sh && conda activate hail
   ```

2. Install pre-commit hooks:
   ```bash
   pre-commit install
   ```

## Code Style

Pre-commit hooks enforce formatting automatically on `git commit`. You can also run them manually:

```bash
pre-commit run --all-files
```

Hooks configured (see `.pre-commit-config.yaml`):
- **black** (24.3.0, `--preview`)
- **isort** (5.12.0, `--profile black`)
- **pydocstyle** (`--convention=pep257`) -- all public modules, functions, and classes need docstrings
- **end-of-file-fixer**, **trailing-whitespace**, **check-yaml**

Legacy code in `data_preprocessing_OLD/` is excluded from all hooks.

## Project Layout

- **`genetics_gym/`** -- top-level package (matches `gnomad`/`gnomad_constraint` convention).
  - **`genetics_gym/resources/`** -- configuration, GCS paths, constants. Rarely changes.
  - **`genetics_gym/utils/`** -- shared logic (importing, validation, linkers, UniProt). Most new code goes here.
- **`data_preprocessing/`** -- CLI entry-point scripts. Thin wrappers that call into `genetics_gym.utils`.

### Adding a New Score

1. Add a `parse_<score>()` function in `genetics_gym/utils/importing.py`.
2. Add the score config to `get_scores_config()` in `genetics_gym/utils/importing.py`.
3. Add score fields to `SCORE_FIELDS` and key group to `SCORE_KEY_GROUPS` in `genetics_gym/resources/constants.py`.
4. If the score needs validation, add `validate_<score>()` and `log_<score>()` in `genetics_gym/utils/validation.py` and register them in `VALIDATORS` / `COVERAGE_VALIDATORS` / `SEQUENCE_VALIDATORS`.

### Adding a CLI Argument

Each CLI script has a `get_parser()` function that returns its `argparse.ArgumentParser`. Add new arguments there. These are auto-documented in the Sphinx docs via `sphinx-argparse`.

## Docstrings

Use `::` (not `:`) before indented blocks in docstrings so Sphinx renders them as literal blocks:

```python
"""
Output schema::

    Row fields:
        'aa_pos': int32
        'uniprot_id': str
"""
```

A blank line is required after `::`. Do not use double blank lines inside a literal block (reST interprets them as ending the block).

## Running Scripts

Scripts are submitted to a Dataproc cluster. See `README.md` for the full submission pattern. Key points:

- Always use an **absolute path** for the script (the zip step changes cwd).
- Zip `genetics_gym/` from this repo, plus `gnomad/` from `gnomad_methods`, into `--pyfiles`.
- Script imports are absolute (`from genetics_gym.resources.constants import ...`, `from genetics_gym.utils.importing import ...`) and resolve via the pyfiles zip.

## Documentation

Build the Sphinx HTML docs:

```bash
cd docs && ./build.sh
```

Output goes to `docs/html/` (gitignored). The `generate_api_reference.py` script auto-discovers all modules in `data_preprocessing/` and `genetics_gym/`, and adds `.. argparse::` directives for any module with a `get_parser()` function.
