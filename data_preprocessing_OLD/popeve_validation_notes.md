# popEVE Validation Notes

## Current validation (implemented)

- Total proteins (NP IDs): 18,313
- Total variants: 184,997,718
- Proteins with any null `popEVE` score: 18
- Global max aa_pos: 2,302

The 18 proteins with null scores mostly have exactly 19 null values (= one full
position's worth), consistent with positions that had too-high MSA gap frequency
for popEVE to score. `NP_001501.2` is an outlier with 3,629 nulls (~191 positions).

## Validation items to add

### 1. Completeness per protein

Each protein of length L should have exactly 19 × L variants (one row per
non-reference substitution per position). We can check this by comparing
`n_variants` vs `19 × max_aa_pos` per protein. Proteins where
`n_variants < 19 × max_aa_pos` have missing positions.

This extends the current `validate_popeve()` output — add a field like:
```
expected_variants = 19 * max_aa_pos
n_missing_positions = (expected_variants - n_variants) / 19
```

### 2. Score distribution stats

Add global stats for `popEVE`, `EVE`, and `ESM_1v` (min, max, mean, stddev)
to sanity-check that score ranges are reasonable. Expected popEVE range is
roughly −10 to +5; lower = more deleterious.

Extend `log_popeve_validation_summary()` to aggregate and log these.

### 3. Key design issue (critical)

**The HT is keyed by `(aa_pos, aa_ref, aa_alt)` only — this is almost certainly wrong.**

- 18,313 proteins each have position 1, 2, 3, …, so every `(aa_pos, aa_ref, aa_alt)`
  tuple appears in hundreds of different proteins' rows.
- The table has 184M rows but at most ~700K unique `(aa_pos, aa_ref, aa_alt)`
  combinations → massive duplicate keys.
- Lookups will silently return only one arbitrary protein's score.

**Question:** Was `"aa_substitution"` in `SCORE_KEY_GROUPS["popeve"]` intentional
(i.e., popEVE is meant to be used as an amino-acid-substitution-level aggregate)?
Or is it a bug and the key should include the protein identifier?

**Likely fix:** Add `NP` to the key, or map NP → UniProt/ENST and use
`"aa_substitution_uniprot"` or `"aa_substitution_transcript"` as the key group.
See `SCORE_KEY_GROUPS` comment in `resources/constants.py`:
```
"popeve": "aa_substitution",
# TODO: Check this, there isn't really a UniProt ID, but the filename has something
# in it that might be able to be mapped to a UniProt ID if it actually matters.
```

### 4. NP → transcript/UniProt mapping coverage

The NP RefSeq protein IDs can potentially be mapped to ENST transcripts and/or
UniProt accessions. Check how many of the 18,313 NP IDs map to known
GENCODE/UniProt entries (using the existing linker tables in
`gs://gnomad-julia/genetics_gym/linkers/`).

This would also inform the key design question above — if NP → ENST mapping
is high-coverage, we can re-key by transcript.

## Files to modify

- `data_preprocessing/import_scores.py`: `validate_popeve()`,
  `log_popeve_validation_summary()`, and possibly `get_scores_config()["popeve"]`
  key group / key_by_fields.
- `resources/constants.py`: `SCORE_KEY_GROUPS["popeve"]` — may need updating.
