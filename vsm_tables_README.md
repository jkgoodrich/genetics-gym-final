# VSM Hail Tables Reference

This document describes the Hail Tables produced by the import, mapping, and validation pipeline steps. All tables use GRCh38 coordinates where applicable. Amino acid positions are 1-based.

## `imported_vsm/`

| Table | Description |
|-------|-------------|
| `am_canonical.ht` | AlphaMissense canonical protein-level scores (~216M variants, UniProt 2021_02) |
| `am_isos.ht` | AlphaMissense isoform-level scores (~421M variants, GENCODE v32) |
| `cadd.ht` | CADD v1.7 whole-genome SNV scores with GENCODE v44 CDS transcript annotations |
| `cpt.ht` | CPT per-protein scores keyed by UniProt entry name |
| `dbnsfp4.ht` | **NOT USED.** Raw dbNSFP 4.4a combined HT; `dbnsfp4_variant` and `dbnsfp4_transcript` are the pipeline outputs |
| `dbnsfp4_transcript.ht` | MVP + gMVP transcript-level scores from dbNSFP 4.4a (GENCODE v29) |
| `dbnsfp4_variant.ht` | PrimateAI + M-CAP variant-level scores from dbNSFP 4.4a |
| `esm1b.ht` | ESM-1b protein language model LLR scores, all isoforms (~487M variants) |
| `eve.ht` | **NOT USED.** EVE scores removed from pipeline; legacy leftover |
| `gmvp.ht` | gMVP standalone pre-computed scores (~65M variants after dedup) |
| `gpn_msa.ht` | GPN-MSA genomic conservation scores (~8.8B variants) |
| `misfit.ht` | MisFit V1.5 fitness effect scores (~63M variants, UniProt 2022_02) |
| `misfit.ht_annotated` | **NOT USED.** Annotated MisFit intermediate from earlier exploration |
| `mpc.ht` | MPC v4.1.1 scores, canonical transcripts only (~70M variants) |
| `pai3d.ht` | PrimateAI-3D scores (~63M variants, GENCODE v35) |
| `phylop.ht` | phyloP 241-way conservation scores (~2.85B positions) |
| `polyphen.ht` | PolyPhen-2 v2.2.2 scores from VEP v105 (~273M variants) |
| `popeve.ht` | popEVE + EVE + ESM-1v scores keyed by RefSeq NP (~185M variants) |
| `proteinmpnn.ht` | ProteinMPNN structure-based LLR scores (~221M variants) |
| `rasp.ht` | RaSP stability prediction scores (~228M variants) |
| `revel.ht` | REVEL ensemble scores (GRCh38 via liftOver) |
| `sift.ht` | SIFT v5.2.2 scores from VEP v105 (~270M variants) |

## `mapped_vsm/`

| Table | Description |
|-------|-------------|
| `am_canonical.ht` | AM canonical with `uniprot_map_id` resolved via `map_bare_uniprot` (2021_02) |
| `am_isos.ht` | AM isoforms with UniProt IDs resolved via sequence reconstruction (2021_02 + 2025_10) |
| `am_isos_reconstructed_seqs.ht` | **NOT USED.** Per-ENST reconstructed protein sequences; intermediate from earlier exploration |
| `alphamissense_union.ht` | **NOT USED.** Union of AM canonical + isoforms; computed dynamically at combine time instead |
| `cpt.ht` | CPT with entry names resolved to UniProt accessions (2021_02 + 2022_02) |
| `esm1b.ht` | ESM-1b with isoform-aware UniProt resolution (2021_04 sprot) |
| `gmvp.ht` | gMVP with UniProt IDs resolved via sequence reconstruction (2021_02 + 2025_10) |
| `misfit.ht` | MisFit with `uniprot_map_id` + per-protein `seq_len_match` (2022_02) |
| `pai3d.ht` | PAI3D with UniProt IDs resolved via GENCODE v35 translations (2021_02 + 2025_10) |
| `popeve.ht` | popEVE with NP-to-UniProt mapping via sequence reconstruction (2021_02 + 2025_10) |
| `proteinmpnn.ht` | ProteinMPNN with `uniprot_map_id` + version matching (2021_02 + 2021_03) |
| `rasp.ht` | RaSP with `uniprot_map_id` + version matching + `partial_score` (2021_02 + 2021_03) |

## `vsm_validation/`

| Table | Description |
|-------|-------------|
| `am_canonical_uniprot_mapping.ht` | AM canonical: per-protein seq length vs UniProt 2021_02 canonical |
| `alphamissense_canonical_problematic.ht` | AM canonical: proteins with seq length mismatch or not found in UniProt |
| `am_isos_coverage.ht` | AM isoforms: per-ENST variant counts, completeness, score range |
| `am_isos_sequence.ht` | AM isoforms: per-ENST reconstructed sequence matched against UniProt 2021_02 |
| `cpt_uniprot_mapping.ht` | CPT: per-entry-name seq length vs UniProt 2021_02 canonical |
| `cpt_problematic.ht` | CPT: entries with seq length mismatch or not found in UniProt |
| `esm1b_uniprot_mapping.ht` | ESM-1b: per-isoform seq length vs UniProt 2021_04 sprot |
| `esm1b_problematic.ht` | ESM-1b: isoforms with seq length mismatch or not found in UniProt |
| `gmvp_coverage.ht` | gMVP: per-ENST variant counts, completeness, score range |
| `gmvp_sequence.ht` | gMVP: per-ENST reconstructed sequence matched against UniProt 2021_02 |
| `misfit_uniprot_mapping.ht` | MisFit: per-protein seq length vs UniProt 2022_02 + GENCODE v38 |
| `misfit_problematic.ht` | MisFit: proteins with seq length mismatch or not found in UniProt |
| `pai3d_coverage.ht` | PAI3D: per-ENST variant counts, completeness, score range |
| `pai3d_sequence.ht` | PAI3D: per-ENST reconstructed sequence matched against UniProt 2021_02 |
| `popeve_coverage.ht` | popEVE: per-NP variant counts and amino acid position ranges |
| `popeve_sequence.ht` | popEVE: per-NP reconstructed sequence matched against UniProt 2021_02 |
| `proteinmpnn_uniprot_mapping.ht` | ProteinMPNN: per-protein seq length vs UniProt 2021_02 canonical |
| `proteinmpnn_problematic.ht` | ProteinMPNN: proteins with seq length mismatch or not found in UniProt |
| `rasp_uniprot_mapping.ht` | RaSP: per-protein seq length vs UniProt 2021_02 canonical (AF DB v2 filtered) |
| `rasp_coverage.ht` | RaSP: per-protein variant counts, completeness, score range |
| `rasp_problematic.ht` | RaSP: proteins with seq length mismatch or not found in UniProt |

## `combined_vsm/` (IN PROGRESS)

> **NOTE:** The combining step is still actively in development. These tables are intermediate
> per-score outputs from `combine_scores()` and may be regenerated or restructured. The final
> combined table (`vsm_combined.ht`) is not yet complete.

Each `*_only.ht` table is the base missense transcript linker annotated with a single score
and its `missing_reasons` set. These are produced during iterative development of
`combine_scores()` in `genetics_gym/utils/combining.py`.

| Table | Description |
|-------|-------------|
| `alphamissense_only.ht` | Base linker + `AM_score` (canonical+isoform union, keyed by `uniprot_map_id`) |
| `cadd_only.ht` | Base linker + `cadd_score` (variant-level) |
| `cpt_only.ht` | Base linker + `cpt1_score` (re-keyed from `uniprot_entry` to `uniprot_map_id`) |
| `dbnsfp4_variant_only.ht` | Base linker + `primateai_score` + `mcap_score` (variant-level) |
| `esm1b_only.ht` | Base linker + `esm1b` (keyed by `uniprot_map_id`) |
| `gmvp_only.ht` | Base linker + `gmvp_score` (re-keyed from `enst` to `uniprot_map_id`) |
| `gpn_msa_only.ht` | Base linker + `gpn_msa_score` (variant-level) |
| `misfit_only.ht` | Base linker + `MisFit_D` + `MisFit_S` (re-keyed from `uniprot_id` to `uniprot_map_id`) |
| `mpc_only.ht` | Base linker + `mpc` (transcript-level, canonical only) |
| `pai3d_only.ht` | Base linker + `score_PAI3D` (re-keyed from `enst` to `uniprot_map_id`) |
| `phylop_only.ht` | Base linker + `phylop` (locus-level) |
| `polyphen_only.ht` | Base linker + `polyphen_score` (transcript-level) |
| `popeve_only.ht` | Base linker + `popEVE` + `EVE` + `ESM_1v` (re-keyed from `NP` to `uniprot_map_id`) |
| `proteinmpnn_only.ht` | Base linker + `proteinmpnn_llr` (re-keyed from `uniprot_id` to `uniprot_map_id`) |
| `rasp_only.ht` | Base linker + `rasp_score` (re-keyed from `uniprot_id` to `uniprot_map_id`) |
| `revel_only.ht` | Base linker + `revel` (variant + amino acid level) |
| `sift_only.ht` | Base linker + `sift_score` (transcript-level) |

## `linkers/`

| Table | Description |
|-------|-------------|
| `missense_transcript_linker.ht` | All missense variants x transcripts from VEP v105; base for combining |
| `vsm_base_keyed.ht` | Missense linker re-keyed by `LINKER_KEY_FIELDS` for combine joins |
| `vsm_base_em_gene.ht` | **NOT USED.** Missense linker annotated with EM-gene mapping; exploratory |
| `vsm_base_em_gene_keyed.ht` | **NOT USED.** EM-gene linker re-keyed; exploratory |
| `gencode_v38_positions.ht` | **NOT USED.** GENCODE v38 positions; pipeline uses v39 |
| `gencode_v39_positions.ht` | GENCODE v39: every CDS nucleotide position mapped to amino acid position (~125M rows) |
| `gencode_v44_positions.ht` | **NOT USED.** GENCODE v44 positions; only `v44_cds_overlap` is used (by CADD import) |
| `gencode_v38_cds_overlap.ht` | **NOT USED.** GENCODE v38 CDS overlap; pipeline uses v39/v44 |
| `gencode_v39_cds_overlap.ht` | GENCODE v39: locus-keyed, array of CDS-overlapping transcripts per position |
| `gencode_v44_cds_overlap.ht` | GENCODE v44: locus-keyed, array of CDS-overlapping transcripts per position |
| `gencode_v39_uniprot_map.ht` | GENCODE v39 transcripts matched to UniProt entries by protein sequence (~107K rows) |
| `gencode_version_map.ht` | Cross-GENCODE-version transcript map with protein sequence change tracking (~114K rows) |
| `alphafold2_sequences.ht` | AlphaFold DB v2 human proteome sequences with coverage annotations |
| `vsm_base_partitions.he` | Partition intervals for the full linker key |
| `vsm_base_variant_partitions.he` | Partition intervals projected to `(locus, alleles)` |
| `vsm_base_variant_transcript_partitions.he` | Partition intervals projected to `(locus, alleles, enst)` |
| `vsm_base_variant_aa_partitions.he` | Partition intervals projected to `(locus, alleles, aa_ref, aa_alt)` |
| `vsm_base_variant_uniprot_transcript_partitions.he` | Partition intervals projected to `(locus, alleles, uniprot_id, enst)` |
| `vsm_base_locus_partitions.he` | Partition intervals projected to `(locus)` |
| `vsm_base_aa_substitution_partitions.he` | Partition intervals projected to `(aa_pos, aa_ref, aa_alt)` |
| `vsm_base_aa_substitution_transcript_partitions.he` | Partition intervals projected to `(enst, aa_pos, aa_ref, aa_alt)` |
| `vsm_base_aa_substitution_uniprot_partitions.he` | Partition intervals projected to `(uniprot_map_id, aa_pos, aa_ref, aa_alt)` |
| `vsm_base_aa_substitution_alt_uniprot_transcript_partitions.he` | Partition intervals projected to `(aa_pos, aa_alt, uniprot_id, enst)` |
| `vsm_base_em_gene_partitions.he` | **NOT USED.** Partition intervals for the EM-gene linker; exploratory |

### `linkers/intermediate/`

| Table | Description |
|-------|-------------|
| `gencode_v{VER}_transcripts.ht` | Per-transcript nucleotide sequences and CDS regions from GENCODE FASTA |
| `gencode_v{VER}_translations.ht` | Per-transcript protein sequences from GENCODE translations FASTA |
| `gencode_v{VER}_cds.ht` | Per-transcript CDS metadata joining transcripts, translations, and GTF |

### `linkers/refseq/`

| Table | Description |
|-------|-------------|
| `refseq_{DATE}_proteins.ht` | RefSeq protein sequences from FASTA, keyed by NP accession |

---

## Pipeline overview

```
Raw scores ──► import_vsm.py ──► imported_vsm/*.ht ──► map_vsm.py ──► mapped_vsm/*.ht ──► combine_vsm.py ──► vsm_combined.ht
                                        │                     │
                                        └──► validate_vsm.py ─┘──► vsm_validation/*.ht
```

1. **Import** (`data_preprocessing/import_vsm.py`): parses raw score files into checkpoint Hail Tables with standardized field names and keys.
2. **Map** (`data_preprocessing/map_vsm.py`): resolves score-specific identifiers (UniProt accessions, entry names, RefSeq NPs, Ensembl transcript IDs) to a common UniProt namespace (`uniprot_map_id`). Only protein-keyed and transcript-keyed scores require mapping; variant/locus-level scores skip this step.
3. **Validate** (`data_preprocessing/validate_vsm.py`): checks imported/mapped scores against UniProt reference data. Produces protein-level or transcript-level validation HTs.
4. **Combine** (`data_preprocessing/combine_vsm.py`): annotates all scores onto the missense transcript linker.

---

## Mapping strategies

Mapping functions live in `genetics_gym/utils/mapping.py` and use three strategies:

1. **Direct UniProt lookup** (`map_bare_uniprot`) -- scores with bare UniProt accession IDs are joined to a canonical-filtered UniProt HT to resolve `uniprot_map_id` (the isoform-level `id` field, e.g. "Q99972-1"). Used by: MisFit, RaSP, ProteinMPNN, AM canonical.

2. **Isoform-aware lookup** (`map_esm1b`) -- ESM-1b uses mixed identifiers (bare accession for canonical, full isoform ID for non-canonical). The UniProt HT is re-keyed to match this format before joining.

3. **Sequence reconstruction + matching** (`map_popeve`, `map_pai3d`, `map_gmvp`, `map_am_isoforms`) -- scores keyed by RefSeq NP or Ensembl transcript ID have no UniProt identifiers. Protein sequences are reconstructed from per-position `aa_ref` values (or looked up from GENCODE translations), then matched against UniProt release sequences. Two releases are tried: a primary (matching the score's original data) and a fallback (for additional coverage).

### Fields added by mapping

All mapping functions add at least:

| Field | Description |
|-------|-------------|
| `uniprot_map_id` | UniProt HT `id` field (isoform-level, e.g. "O75030-1") |
| `uniprot_id` | Bare UniProt accession (e.g. "O75030") |
| `uniprot_isoform` | Resolved isoform ID (e.g. "O75030-1") |

Some mapping functions add additional per-protein metadata:

| Field | Scores | Description |
|-------|--------|-------------|
| `uniprot_version_matched` | RaSP, ProteinMPNN, CPT, popEVE, PAI3D, gMVP, AM isos | Which UniProt release matched |
| `partial_score` | RaSP | True if max scored pos < canonical seq length (AF2 truncation) |
| `seq_len_match` | MisFit | Whether max scored position == canonical sequence length |
| `entry_name_source` | CPT | UniProt release where entry name was found |
| `aa_ref_corrected` | popEVE | True if `aa_ref` at position 1 was corrected from L to M |
| `no_uniprot_match` | popEVE, PAI3D, gMVP, AM isos | True if no UniProt sequence match in either release |
| `original_uniprot_isoform_id` | ESM-1b | Original raw `uniprot` value before mapping |

---

## Score catalog

### ESM-1b

Protein language model log-likelihood ratio scores, all isoforms.

- **Directionality:** Higher = less deleterious
- **Source:** `gs://missense-scoring/esm1b-650m-brandes/proc/*.txt.bgz`
- **UniProt version:** 2021_04 (Swiss-Prot only)
- **Variants:** ~487M across 42,286 isoforms

**Imported** (`imported_vsm/esm1b.ht`):

| Field | Type |
|-------|------|
| `uniprot` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `esm1b` | float64 |

Key: `[uniprot, aa_pos, aa_ref, aa_alt]`

Note: `uniprot` uses bare accessions for canonical isoforms (e.g. `O75030`) and full isoform IDs for non-canonical (e.g. `O75030-2`).

**Mapped** (`mapped_vsm/esm1b.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field (e.g. "O75030-1") |
| `uniprot_id` | str | Bare UniProt accession |
| `uniprot_isoform` | str | Resolved isoform ID |
| `original_uniprot_isoform_id` | str | Original `uniprot` value before mapping |

Key: `[uniprot_map_id, aa_pos, aa_ref, aa_alt]`

Mapping: `map_esm1b()` -- isoform-aware lookup against 2021_04 Swiss-Prot isoform mapping HT.

---

### MisFit V1.5

Fitness effect scores from a Bayesian model of human missense variants.

- **Directionality:** Higher = more deleterious (both D and S)
- **Source:** `gs://missense-scoring/misfit_2025/MisFit_V1.5_SNV.txt.gz`
- **UniProt version:** 2022_02 (Swiss-Prot + TrEMBL)
- **Ensembl version:** 104 / GENCODE v38
- **Variants:** ~63M (after dedup on protein-level key)

**Imported** (`imported_vsm/misfit.ht`):

| Field | Type |
|-------|------|
| `uniprot_id` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `enst` | str |
| `ensembl_version` | str |
| `MisFit_D` | float64 |
| `MisFit_S` | float64 |

Key: `[uniprot_id, aa_pos, aa_ref, aa_alt]`

**Mapped** (`mapped_vsm/misfit.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field |
| `uniprot_isoform` | str | Resolved canonical isoform ID |
| `seq_len_match` | bool | Whether max scored position == canonical sequence length |

Key: `[uniprot_id, aa_pos, aa_ref, aa_alt]`

Mapping: `map_misfit()` -- extends `map_bare_uniprot` with per-protein sequence length matching against 2022_02 union.

---

### RaSP

Rapid Stability Prediction using AlphaFold2 structures.

- **Directionality:** Higher = more deleterious
- **Source:** `gs://nnfc-fdp-konrad-public/RaSP/rasp_preds_alphafold_UP000005640_9606_HUMAN_v2.ht`
- **UniProt version:** 2021_02 (filtered to AlphaFold DB v2)
- **Variants:** ~228M

**Imported** (`imported_vsm/rasp.ht`):

| Field | Type |
|-------|------|
| `uniprot_id` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `rasp_score` | float64 |

Key: `[uniprot_id, aa_pos, aa_ref, aa_alt]`

**Mapped** (`mapped_vsm/rasp.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field |
| `uniprot_isoform` | str | Resolved canonical isoform ID |
| `uniprot_version_matched` | str | "2021_02" or "2021_03" |
| `partial_score` | bool | True if max scored pos < canonical seq length (AF2 truncation at 1,400 residues) |

Key: `[uniprot_id, aa_pos, aa_ref, aa_alt]`

Mapping: `map_rasp()` -- extends `map_bare_uniprot` with version matching (2021_02 primary, 2021_03 fallback) and partial score detection.

---

### ProteinMPNN

Structure-based protein design log-likelihood ratios using AlphaFold2 structures.

- **Directionality:** Higher = less deleterious
- **Source:** `gs://missense-scoring/mpnn-outputs/AF_total_variants.ht`
- **UniProt version:** 2021_02 (filtered to AlphaFold DB v2)
- **Variants:** ~221M

**Imported** (`imported_vsm/proteinmpnn.ht`):

| Field | Type |
|-------|------|
| `uniprot_id` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `proteinmpnn_llr` | float64 |

Key: `[uniprot_id, aa_pos, aa_ref, aa_alt]`

**Mapped** (`mapped_vsm/proteinmpnn.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field |
| `uniprot_isoform` | str | Resolved canonical isoform ID |
| `uniprot_version_matched` | str | "2021_02" or "2021_03" |

Key: `[uniprot_id, aa_pos, aa_ref, aa_alt]`

Mapping: `map_proteinmpnn()` -- extends `map_bare_uniprot` with version matching (2021_02 primary, 2021_03 fallback).

---

### CPT

Conditional Probability of being Tolerant. Per-protein CSV files keyed by UniProt entry name.

- **Directionality:** Higher = more deleterious
- **Source:** `gs://missense-scoring/cpt_all/*.csv.gz`
- **UniProt version:** 2021_02 (primary) + 2022_02 (fallback)

**Imported** (`imported_vsm/cpt.ht`):

| Field | Type |
|-------|------|
| `uniprot_entry` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `cpt1_score` | float64 |

Key: `[uniprot_entry, aa_pos, aa_ref, aa_alt]`

Note: `uniprot_entry` is an entry **name** (e.g. `TYRO_HUMAN`), not an accession ID.

**Mapped** (`mapped_vsm/cpt.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field |
| `uniprot_id` | str | Resolved bare UniProt accession |
| `uniprot_isoform` | str | Resolved canonical isoform ID |
| `entry_name_source` | str | UniProt release where entry name was found ("2021_02" or "2022_02") |
| `uniprot_version_matched` | str | Release whose seq length matches max scored position |

Key: `[uniprot_entry, aa_pos, aa_ref, aa_alt]`

Mapping: `map_cpt()` -- resolves entry names to accession IDs via 2021_02 (primary) + 2022_02 (fallback), with version matching.

---

### popEVE

Population-aware EVE scores, keyed by RefSeq protein (NP) accession.

- **Directionality:** popEVE: higher = less deleterious; EVE: higher = more deleterious; ESM_1v: higher = less deleterious
- **Source:** `gs://missense-scoring/popEVE_ukbb_20250312/*.csv`
- **UniProt version:** 2021_02 (primary) + 2025_10 (fallback)
- **Variants:** ~185M

**Imported** (`imported_vsm/popeve.ht`):

| Field | Type |
|-------|------|
| `NP` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `popEVE` | float64 |
| `EVE` | float64 |
| `ESM_1v` | float64 |
| `popped_EVE` | float64 |
| `popped_ESM_1v` | float64 |

Key: `[NP, aa_pos, aa_ref, aa_alt]`

**Mapped** (`mapped_vsm/popeve.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field |
| `uniprot_id` | str | Bare UniProt accession matched by sequence |
| `uniprot_isoform` | str | Resolved isoform ID |
| `uniprot_version_matched` | str | "2021_02" or "2025_10" |
| `aa_ref_corrected` | bool | True if `aa_ref` at position 1 was corrected from L to M |
| `no_uniprot_match` | bool | True if no UniProt sequence match in either release |

Key: `[NP, aa_pos, aa_ref, aa_alt]`

Mapping: `map_popeve()` -- reconstructs sequences from per-position `aa_ref` values, matches against UniProt. 3 NPs have a known L-to-M correction at position 1. ~286 NPs remain unmatched (RefSeq-only isoforms or retired accessions).

---

### AlphaMissense (canonical)

Protein-level amino acid substitution scores for ~20k UniProt canonical isoforms.

- **Directionality:** Higher = more deleterious
- **Source:** `gs://dm_alphamissense/AlphaMissense_aa_substitutions.tsv.gz`
- **UniProt version:** 2021_02
- **Variants:** ~216M

**Imported** (`imported_vsm/am_canonical.ht`):

| Field | Type |
|-------|------|
| `uniprot_id` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `AM_score` | float64 |
| `consequence` | str |

Key: `[uniprot_id, aa_pos, aa_ref, aa_alt]`

**Mapped** (`mapped_vsm/am_canonical.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field |
| `uniprot_isoform` | str | Resolved canonical isoform ID |

Key: `[uniprot_id, aa_pos, aa_ref, aa_alt]`

Mapping: `map_bare_uniprot()` against 2021_02.

---

### AlphaMissense (isoforms)

Isoform-level scores keyed by Ensembl transcript ID (GENCODE v32).

- **Directionality:** Higher = more deleterious
- **Source:** `gs://dm_alphamissense/AlphaMissense_isoforms_aa_substitutions.tsv.gz`
- **GENCODE version:** v32
- **Variants:** ~421M

**Imported** (`imported_vsm/am_isos.ht`):

| Field | Type |
|-------|------|
| `enst` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `AM_score` | float64 |
| `enst_orig` | str |

Key: `[enst, aa_pos, aa_ref, aa_alt]`

**Mapped** (`mapped_vsm/am_isos.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field |
| `uniprot_id` | str | Bare UniProt accession matched by sequence |
| `uniprot_isoform` | str | Resolved isoform ID |
| `uniprot_version_matched` | str | "2021_02" or "2025_10" |
| `no_uniprot_match` | bool | True if ENST's reconstructed sequence not matched in either release |

Key: `[enst, aa_pos, aa_ref, aa_alt]`

Mapping: `map_am_isoforms()` -- reconstructs sequences from `aa_ref` values per GENCODE v32 ENST, matches against UniProt. ~98.3% match rate against 2021_02 alone.

**Union** (`mapped_vsm/alphamissense_union.ht`) -- **NOT USED; stale checkpoint:**

The union is computed dynamically at combine time by `union_alphamissense()` in `genetics_gym/utils/combining.py`. This file is a stale checkpoint from earlier development. The logic unions `am_canonical` and `am_isos` (both re-keyed to `[uniprot_map_id, aa_pos, aa_ref, aa_alt]`), with canonical values taking priority (anti-join + union).

| Field | Type |
|-------|------|
| `uniprot_map_id` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `AM_score` | float64 |

Key: `[uniprot_map_id, aa_pos, aa_ref, aa_alt]`

---

### PrimateAI-3D

Deep learning pathogenicity scores incorporating 3D protein structure and primate sequence data.

- **Directionality:** Higher = more deleterious
- **Source:** `gs://gnomad-julia/genetics_gym/resources/PrimateAI-3D.hg38.txt.gz`
- **GENCODE version:** v35
- **Variants:** ~63M (after dedup)
- **Note:** Does not score amino acid position 1 (start methionine). Deduplication takes max score across genomic duplicates.

**Imported** (`imported_vsm/pai3d.ht`):

| Field | Type |
|-------|------|
| `enst` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `score_PAI3D` | float64 |
| `percentile_PAI3D` | float64 |

Key: `[enst, aa_pos, aa_ref, aa_alt]`

**Mapped** (`mapped_vsm/pai3d.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field |
| `uniprot_id` | str | Bare UniProt accession matched by sequence |
| `uniprot_isoform` | str | Resolved isoform ID |
| `uniprot_version_matched` | str | "2021_02" or "2025_10" |
| `no_uniprot_match` | bool | True if ENST translation not matched (or ENST not in GENCODE v35) |

Key: `[enst, aa_pos, aa_ref, aa_alt]`

Mapping: `map_pai3d()` -- uses GENCODE v35 translation sequences (not reconstructed, since PAI3D doesn't score position 1) to match against UniProt. ~104 ENSTs absent from GENCODE v35; ~25 ENSTs have no UniProt equivalent.

---

### gMVP (standalone)

Gene-level Missense Variant Pathogenicity predictions from the standalone pre-computed file.

- **Directionality:** Higher = more deleterious
- **Source:** `gs://gnomad-julia/genetics_gym/resources/raw_vsm/gMVP/gMVP.2021-02-28.csv.gz`
- **Variants:** ~65M (after dedup; 72.6M raw rows)

**Imported** (`imported_vsm/gmvp.ht`):

| Field | Type |
|-------|------|
| `enst` | str |
| `aa_pos` | int32 |
| `aa_ref` | str |
| `aa_alt` | str |
| `gmvp_score` | float64 |

Key: `[enst, aa_pos, aa_ref, aa_alt]`

**Mapped** (`mapped_vsm/gmvp.ht`):

| Additional fields | Type | Description |
|-------------------|------|-------------|
| `uniprot_map_id` | str | UniProt HT `id` field |
| `uniprot_id` | str | Bare UniProt accession matched by sequence |
| `uniprot_isoform` | str | Resolved isoform ID |
| `uniprot_version_matched` | str | "2021_02" or "2025_10" |
| `no_uniprot_match` | bool | True if ENST's reconstructed sequence not matched in either release |

Key: `[enst, aa_pos, aa_ref, aa_alt]`

Mapping: `map_gmvp()` -- reconstructs complete protein sequences from per-position `aa_ref` values (gMVP scores all 20 AAs at every position including position 1), matches against UniProt 2021_02 (primary) + 2025_10 (fallback).

---

### MPC

Missense badness, PolyPhen-2, and Constraint (gnomAD v4.1.1).

- **Directionality:** Higher = more deleterious
- **Source:** `gs://gcp-public-data--gnomad/papers/2026-rmc/gnomad_v4.1.1_mpc.ht`
- **GENCODE version:** v39 (VEP v105)
- **Variants:** ~70M
- **Note:** Canonical transcripts only.

**Imported** (`imported_vsm/mpc.ht`):

| Field | Type |
|-------|------|
| `locus` | locus\<GRCh38\> |
| `alleles` | array\<str\> |
| `enst` | str |
| `mpc` | float64 |

Key: `[locus, alleles, enst]`

No mapping step (already on GENCODE v39).

---

### PolyPhen-2 v2.2.2

Sequence- and structure-based amino acid substitution impact predictor.

- **Directionality:** Higher = more deleterious
- **Source:** VEP annotated context table (VEP v105 / GENCODE 39)
- **Variants:** ~273M

**Imported** (`imported_vsm/polyphen.ht`):

| Field | Type |
|-------|------|
| `locus` | locus\<GRCh38\> |
| `alleles` | array\<str\> |
| `enst` | str |
| `ensg` | str |
| `gene_symbol` | str |
| `polyphen_score` | float64 |

Key: `[locus, alleles, enst]`

No mapping step (already on GENCODE v39).

---

### SIFT v5.2.2

Sorting intolerant from tolerant amino acid substitutions.

- **Directionality:** Higher = less deleterious (< 0.05 = damaging)
- **Source:** VEP annotated context table (VEP v105 / GENCODE 39)
- **Variants:** ~270M

**Imported** (`imported_vsm/sift.ht`):

| Field | Type |
|-------|------|
| `locus` | locus\<GRCh38\> |
| `alleles` | array\<str\> |
| `enst` | str |
| `ensg` | str |
| `gene_symbol` | str |
| `sift_score` | float64 |

Key: `[locus, alleles, enst]`

No mapping step (already on GENCODE v39).

---

### REVEL

Rare Exome Variant Ensemble Learner.

- **Directionality:** Higher = more deleterious
- **Source:** `gs://missense-scoring/revel_with_transcript_ids`
- **Note:** GRCh38 coordinates via liftOver from native GRCh37. Transcript IDs dropped; deduplicated at amino acid change level (86 ties resolved arbitrarily).

**Imported** (`imported_vsm/revel.ht`):

| Field | Type |
|-------|------|
| `locus` | locus\<GRCh38\> |
| `alleles` | array\<str\> |
| `aa_ref` | str |
| `aa_alt` | str |
| `revel` | float64 |

Key: `[locus, alleles, aa_ref, aa_alt]`

No mapping step.

---

### CADD v1.7

Combined Annotation Dependent Depletion scores for all possible SNVs.

- **Directionality:** Higher = more deleterious
- **Source:** `gs://genetics-gym-not-public/Trisha/whole_genome_SNVs.tsv.gz`
- **Note:** Annotated with GENCODE v44 CDS-overlapping transcripts. `cds_transcripts` is missing for variants outside any CDS.

**Imported** (`imported_vsm/cadd.ht`):

| Field | Type |
|-------|------|
| `locus` | locus\<GRCh38\> |
| `alleles` | array\<str\> |
| `cds_transcripts` | array\<struct{enst, ensg, gene_symbol}\> |
| `cadd_score` | float64 |

Key: `[locus, alleles]`

No mapping step.

---

### GPN-MSA

Genomic Pre-trained Network with Multiple Sequence Alignment scores.

- **Directionality:** Higher = more deleterious
- **Source:** `gs://missense-scoring/GPN-MSA/scores.tsv.bgz`
- **Variants:** ~8.8B

**Imported** (`imported_vsm/gpn_msa.ht`):

| Field | Type |
|-------|------|
| `locus` | locus\<GRCh38\> |
| `alleles` | array\<str\> |
| `gpn_msa_score` | float64 |

Key: `[locus, alleles]`

No mapping step.

---

### dbNSFP4 variant (PrimateAI + M-CAP)

Variant-level scores extracted from dbNSFP 4.4a.

- **Directionality:** Both higher = more deleterious
- **Note:** PrimateAI (Sundaram 2018) is distinct from PrimateAI-3D (Gao 2023), imported separately as `pai3d`.

**Imported** (`imported_vsm/dbnsfp4_variant.ht`):

| Field | Type |
|-------|------|
| `locus` | locus\<GRCh38\> |
| `alleles` | array\<str\> |
| `primateai_score` | float64 |
| `mcap_score` | float64 |
| `PrimateAI_pred` | str |
| `mcap_pred` | str |

Key: `[locus, alleles]`

No mapping step.

---

### dbNSFP4 transcript (MVP + gMVP)

Transcript-level scores extracted from dbNSFP 4.4a.

- **Directionality:** Both higher = more deleterious
- **GENCODE version:** v29 / Ensembl 94 (from dbNSFP 4.4a)

**Imported** (`imported_vsm/dbnsfp4_transcript.ht`):

| Field | Type |
|-------|------|
| `locus` | locus\<GRCh38\> |
| `alleles` | array\<str\> |
| `enst` | str |
| `mvp_score` | float64 |
| `gmvp_score` | float64 |

Key: `[locus, alleles, enst]`

No mapping step (deferred).

---

### phyloP

Phylogenetic p-values for conservation/acceleration (241-way Cactus alignment).

- **Directionality:** Higher = more deleterious (more conserved)
- **Source:** `gs://gnomad/v4.0/annotations/in_silico_predictors/gnomad.v4.0.phylop.grch38.ht`
- **Variants:** ~2.85B positions

**Imported** (`imported_vsm/phylop.ht`):

| Field | Type |
|-------|------|
| `locus` | locus\<GRCh38\> |
| `phylop` | float64 |

Key: `[locus]`

No mapping step.

---

## Validation tables

Base path: `gs://gnomad-julia/genetics_gym/vsm_validation/`

Validation HTs are produced by `data_preprocessing/validate_vsm.py` using functions in `genetics_gym/utils/validation.py`. There are three types:

### UniProt mapping validation (`*_uniprot_mapping.ht`)

Protein-level tables that compare each score's max scored amino acid position against the canonical sequence length from the relevant UniProt release. Produced by `VALIDATORS` registry functions.

| Field | Type | Description |
|-------|------|-------------|
| *protein key* | str | `uniprot_map_id` (ESM-1b), `uniprot_id` (MisFit, RaSP, ProteinMPNN, AM), or `uniprot_entry` (CPT) |
| `max_aa_pos` | int32 | Maximum scored amino acid position for this protein |
| `resolved` | bool | Whether `map_bare_uniprot` resolved bare accession to isoform ID |
| `uniprot_seq_len` | int32 | Canonical sequence length from UniProt (missing if not found) |
| `uniprot_found` | bool | Whether the protein was found in the UniProt HT |
| `seq_len_match` | bool | Whether `max_aa_pos == uniprot_seq_len` |

Score-specific additional fields:

- **ESM-1b:** also has `uniprot_id`, `uniprot_isoform`, `original_uniprot_isoform_id`
- **MisFit:** also has `uniprot_isoform`, `enst`, `gencode_v38_seq_len`, `gencode_v38_match` (cross-checks against GENCODE v38 / Ensembl 104)
- **CPT:** also has `uniprot_id` (resolved accession for API lookups)

| Table | Key | UniProt release |
|-------|-----|-----------------|
| `esm1b_uniprot_mapping.ht` | `uniprot_map_id` | 2021_04 sprot |
| `misfit_uniprot_mapping.ht` | `uniprot_id` | 2022_02 union |
| `rasp_uniprot_mapping.ht` | `uniprot_id` | 2021_02 union (filtered to AF DB v2) |
| `proteinmpnn_uniprot_mapping.ht` | `uniprot_id` | 2021_02 union (filtered to AF DB v2) |
| `cpt_uniprot_mapping.ht` | `uniprot_entry` | 2021_02 |
| `am_canonical_uniprot_mapping.ht` | `uniprot_id` | 2021_02 union |

### Problematic protein tables (`*_problematic.ht`)

Subsets of the mapping validation tables containing only proteins where `uniprot_found = false` or `seq_len_match = false`. When `--query-reasons` is used, these also include a `uniprot_status` struct with UniProt API results explaining the mismatch (e.g. entry merged, deleted, demerged, sequence updated).

| Table | Source |
|-------|--------|
| `esm1b_problematic.ht` | From `esm1b_uniprot_mapping.ht` |
| `misfit_problematic.ht` | From `misfit_uniprot_mapping.ht` |
| `rasp_problematic.ht` | From `rasp_uniprot_mapping.ht` |
| `proteinmpnn_problematic.ht` | From `proteinmpnn_uniprot_mapping.ht` |
| `cpt_problematic.ht` | From `cpt_uniprot_mapping.ht` |
| `alphamissense_canonical_problematic.ht` | From `am_canonical_uniprot_mapping.ht` |

### Coverage validation (`*_coverage.ht`)

Per-protein or per-transcript tables with variant counts and completeness statistics. Produced by `COVERAGE_VALIDATORS` registry functions via `_validate_coverage()`.

| Field | Type | Description |
|-------|------|-------------|
| *group key* | str | `uniprot_id` (RaSP) or `enst` (PAI3D, gMVP, AM isoforms) or `NP` (popEVE) |
| `n_variants` | int64 | Total scored variants for this protein/transcript |
| `n_missing_score` | int64 | Variants with missing score value |
| `min_aa_pos` | int32 | Minimum amino acid position |
| `max_aa_pos` | int32 | Maximum amino acid position |
| `min_score` | float64 | Minimum score value |
| `max_score` | float64 | Maximum score value |
| `expected_variants` | int64 | `19 * max_aa_pos` (expected if all 19 alt AAs scored at every position) |
| `incomplete` | bool | `n_variants < expected_variants` |
| `score_out_of_range` | bool | Score outside [0, 1] |

Note: popEVE coverage (`popeve_coverage.ht`) uses a simpler schema without `expected_variants`, `incomplete`, or `score_out_of_range` (popEVE scores are not bounded to [0, 1]).

| Table | Key |
|-------|-----|
| `rasp_coverage.ht` | `uniprot_id` |
| `pai3d_coverage.ht` | `enst` |
| `gmvp_coverage.ht` | `enst` |
| `am_isos_coverage.ht` | `enst` |
| `popeve_coverage.ht` | `NP` |

### Sequence match validation (`*_sequence.ht`)

Per-protein or per-transcript tables that reconstruct the full amino acid sequence from scored `aa_ref` values and match it against UniProt (all isoforms, not just canonical). Produced by `SEQUENCE_VALIDATORS` registry functions via `_reconstruct_and_match_sequences()`.

| Field | Type | Description |
|-------|------|-------------|
| *group key* | str | `enst` (PAI3D, gMVP, AM isoforms) or `NP` (popEVE) |
| `max_aa_pos` | int32 | Maximum amino acid position |
| `reconstructed_sequence` | str | Full protein sequence reconstructed from `aa_ref` values |
| `matched_uniprot_id` | str | UniProt accession of the matching sequence (missing if no match) |
| `matched_is_canonical` | bool | Whether the matched UniProt entry is the canonical isoform |
| `uniprot_matched` | bool | Whether any UniProt sequence matched |

All sequence validation tables match against UniProt 2021_02 (all isoforms).

| Table | Key |
|-------|-----|
| `popeve_sequence.ht` | `NP` |
| `pai3d_sequence.ht` | `enst` |
| `gmvp_sequence.ht` | `enst` |
| `am_isos_sequence.ht` | `enst` |

---

## Combined tables (IN PROGRESS)

> **NOTE:** The combining step is still actively in development. These tables are intermediate
> per-score outputs and may be regenerated or restructured. The final combined table
> (`vsm_combined.ht`) is not yet complete.

Base path: `gs://gnomad-julia/genetics_gym/combined_vsm/`

Each `*_only.ht` table is produced by running `combine_scores()` with a single score against the base missense transcript linker (`vsm_base_keyed.ht`). This produces one-score-at-a-time outputs for iterative development and debugging of the combine logic.

### Base linker key

All combined tables are keyed by `LINKER_KEY_FIELDS`:

```
[locus, alleles, aa_pos, aa_ref, aa_alt, enst]
```

### Schema

Each `*_only.ht` extends the base linker with:

1. **Score field(s)** -- the score value(s) for this score, indexed into the linker using the score's combine key group. Missing when the score doesn't cover this variant/transcript.

2. **Negated score fields** (`*_neg`) -- for scores where higher = less deleterious (ESM-1b, ProteinMPNN, SIFT, popEVE, ESM_1v), a negated copy is added so that higher always means more deleterious across all `_neg` fields.

3. **`missing_reasons` struct** -- a struct with one `set<str>` field per score. When the score is present, the field is missing. When the score is absent, it contains a set of reason strings (empty set if no specific reason identified):

    - `no_uniprot_match` -- CDS sequence not found in any UniProt release
    - `gencode_version_sequence_change` -- protein sequence changed between score's GENCODE version and linker's (v39)
    - `protein_not_in_uniprot_at_score_release` -- protein absent from UniProt when the score was built
    - `only_canonical_isoform_scored` -- best match is non-canonical but the canonical isoform IS scored
    - `uniprot_isoform_not_scored` -- best match is non-canonical; other isoforms scored, but not this one
    - `gene_not_scored` -- no isoforms of this gene appear in the score
    - `sprot_sequence_updated_after_score_release` -- TrEMBL-only in score's release; SwissProt entry had sequence updated after score was built
    - `trembl_in_score_release` -- protein is TrEMBL-only in this score's release
    - `all_trembl_and_only_sprot_scored` -- protein is TrEMBL across all releases; score only covers SwissProt
    - `uniprot_id_conflict` -- multiple distinct `uniprot_id` values in filtered matches
    - `protein_not_in_alphafold` -- UniProt accession not in AlphaFold2 DB (for AM, RaSP, ProteinMPNN)
    - `position_1_not_scored` -- variant at amino acid position 1 (e.g. PAI3D)
    - `non_canonical_transcript` -- transcript is not Ensembl canonical (e.g. MPC)

### UniProt resolution at combine time

For protein-keyed scores, `combine_scores()` resolves UniProt IDs dynamically from the linker's `uniprot_match_by_seq` array field rather than using the mapped HT's pre-resolved IDs. This ensures consistent ID resolution across all scores using the same linker-level sequence matching. The resolution logic prefers: ENST-matched canonical > ENST-matched SwissProt > ENST-matched > any canonical > any match.

---

## Tables not used by the current pipeline

The following tables exist on GCS but are **not referenced** by any code in the current codebase. They are leftovers from earlier exploration, removed features, or one-off intermediates.

| Table | Why unused |
|-------|------------|
| `imported_vsm/dbnsfp4.ht` | Raw dbNSFP 4.4a combined HT. The pipeline uses `dbnsfp4_variant.ht` and `dbnsfp4_transcript.ht` (parsed subsets) instead. |
| `imported_vsm/eve.ht` | EVE scores were removed from the pipeline (see git history). |
| `imported_vsm/misfit.ht_annotated` | One-off annotated MisFit intermediate from earlier exploration. |
| `mapped_vsm/am_isos_reconstructed_seqs.ht` | Per-ENST reconstructed sequences checkpointed during AM isoforms mapping development. |
| `mapped_vsm/alphamissense_union.ht` | The AM canonical + isoforms union is computed dynamically by `union_alphamissense()` at combine time; this file is a stale checkpoint. |
| `linkers/vsm_base_em_gene.ht` | Exploratory EM-gene annotated linker; no code references it. |
| `linkers/vsm_base_em_gene_keyed.ht` | Re-keyed version of the EM-gene linker; no code references it. |
| `linkers/vsm_base_em_gene_partitions.he` | Partitions for the EM-gene linker; no code references it. |
| `linkers/gencode_v38_positions.ht` | GENCODE v38 positions table; the pipeline uses v39 (`LINKER_GENCODE_VERSION = "v39"`). |
| `linkers/gencode_v38_cds_overlap.ht` | GENCODE v38 CDS overlap; the pipeline uses v39 and v44. |
| `linkers/gencode_v44_positions.ht` | GENCODE v44 positions table; only `gencode_v44_cds_overlap.ht` is used (by CADD import). |

---

## Re-keying at combine time

At combine time (`combine_scores()` in `genetics_gym/utils/combining.py`), mapped HTs are re-keyed to a common namespace. All protein-keyed scores converge to `[uniprot_map_id, aa_pos, aa_ref, aa_alt]`:

| Score | On-disk key field | Re-keyed to |
|-------|------------------|-------------|
| esm1b | `uniprot_map_id` | (no change) |
| alphamissense | `uniprot_map_id` | (no change) |
| cpt | `uniprot_entry` | `uniprot_map_id` |
| popeve | `NP` | `uniprot_map_id` |
| misfit | `uniprot_id` | `uniprot_map_id` |
| rasp | `uniprot_id` | `uniprot_map_id` |
| proteinmpnn | `uniprot_id` | `uniprot_map_id` |
| pai3d | `enst` | `uniprot_map_id` |
| gmvp | `enst` | `uniprot_map_id` |

Scores without a mapping step use their imported key directly at combine time:

| Score | Combine key |
|-------|-------------|
| mpc, polyphen, sift | `[locus, alleles, enst]` |
| revel | `[locus, alleles, aa_ref, aa_alt]` |
| cadd, gpn_msa, dbnsfp4_variant | `[locus, alleles]` |
| phylop | `[locus]` |

---

## Linker tables

Base path: `gs://gnomad-julia/genetics_gym/linkers/`

Linker tables are built by `data_preprocessing/create_linkers.py` using functions in `genetics_gym/utils/linkers.py`. They provide the reference framework that connects genomic variants to protein positions, transcripts, and UniProt entries.

### missense_transcript_linker.ht

The core linker table: all missense variants x transcripts from the VEP v105 annotated context table. This is the base onto which all scores are combined.

| Field | Type | Description |
|-------|------|-------------|
| `locus` | locus\<GRCh38\> | |
| `alleles` | array\<str\> | |
| `enst` | str | Ensembl transcript ID |
| `ensg` | str | Ensembl gene ID |
| `ensp` | str | Ensembl protein ID |
| `gene_symbol` | str | Gene name from VEP |
| `aa_pos` | int32 | Amino acid position (1-based) |
| `aa_ref` | str | Reference amino acid |
| `aa_alt` | str | Alternate amino acid |
| `mane_select` | bool | MANE Select transcript |
| `canonical` | bool | Ensembl canonical transcript |
| `aalength` | int32 | Protein length |
| `cds_len` | int32 | CDS nucleotide length |
| `gtf_cds_len` | int32 | GTF CDS length |
| `cds_len_mismatch` | bool | GTF CDS length != FASTA CDS length |
| `cds_len_not_div_by_3` | bool | CDS length not divisible by 3 |
| `uniprot_match_by_seq` | array\<struct\> | UniProt entries matched by protein sequence (see below) |

- **Key:** `[locus, alleles, enst]`
- **Source:** VEP v105 annotated context (GENCODE 39), filtered to autosomes + chrX, missense only, Ensembl transcripts only
- **Built by:** `create_linkers.py --build-missense-linker`

#### `uniprot_match_by_seq` struct fields

| Field | Type | Description |
|-------|------|-------------|
| `release` | str | UniProt release (e.g. "2021_02") |
| `db` | str | "sprot" or "trembl" |
| `id` | str | Isoform-level ID (e.g. "Q99972-1") |
| `uniprot_id` | str | Bare accession |
| `entry_name` | str | UniProt entry name |
| `uniprot_isoform_id` | str | Isoform ID |
| `isoform_canonical` | bool | Whether this is the canonical isoform |
| `ensembl_enst_id` | str | Semi-colon-delimited ENST IDs (if cross-referenced) |

### vsm_base_keyed.ht

The missense transcript linker re-keyed by `LINKER_KEY_FIELDS` for use in `combine_scores()`. Same schema as above.

- **Key:** `[locus, alleles, aa_pos, aa_ref, aa_alt, enst]`
- **Built by:** `combine_vsm.py --rekey-and-partition`

### GENCODE positions tables (`gencode_v{VER}_positions.ht`)

Every CDS nucleotide position exploded to one row per position, mapping genomic loci to amino acid positions. Built for v38, v39, v44.

| Field | Type | Description |
|-------|------|-------------|
| `locus` | locus\<GRCh38\> | Genomic position |
| `enst` | str | Transcript ID |
| `ensg` | str | Gene ID |
| `ref` | str | Reference nucleotide (strand-aware) |
| `aapos` | int32 | Amino acid position (0-based) |
| `sequence` | str | Protein sequence |
| `strand` | str | "+" or "-" |

- **Key:** `[locus, enst]`
- **Rows:** ~125M (v39)
- **Built by:** `create_linkers.py --build-gencode-positions`

### GENCODE CDS overlap tables (`gencode_v{VER}_cds_overlap.ht`)

Locus-keyed table listing all CDS-overlapping transcripts at each genomic position. Built for v38, v39, v44. Used by CADD import to annotate variants with CDS transcript context.

| Field | Type | Description |
|-------|------|-------------|
| `locus` | locus\<GRCh38\> | |
| `cds_transcripts` | array\<struct{enst, ensg, gene_symbol}\> | Transcripts with CDS at this locus |

- **Key:** `[locus]`
- **Built by:** `create_linkers.py --build-gencode-cds-overlap`

### gencode_v39_uniprot_map.ht

Maps GENCODE v39 transcripts to UniProt entries by matching protein sequences against multiple UniProt releases. Central to how protein-keyed scores are resolved at combine time.

| Field | Type | Description |
|-------|------|-------------|
| `enst` | str | Transcript ID |
| `ensg` | str | Gene ID |
| `sequence` | str | Protein sequence |
| `aalength` | int32 | Protein length |
| `uniprot_match_by_seq` | array\<struct\> | All UniProt matches (same struct as linker) |
| `uniprot_conflict_status` | array\<struct\> | UniProt API conflict info (if queried) |

- **Key:** `[enst]`
- **Rows:** ~107,413
- **Built by:** `create_linkers.py --build-uniprot-map`

### gencode_version_map.ht

Cross-GENCODE-version transcript map tracking protein sequence changes, CDS changes, and which UniProt releases match each version.

| Field | Type | Description |
|-------|------|-------------|
| `enst` | str | Transcript ID |
| `gene_id` | str | Gene ID (from latest version) |
| `gencode_versions` | struct | Per-version sub-structs with `protein_sequence`, `cds_sequence`, `transcript_version`, `gene_version`, `is_mane_select`, `is_canonical`, `uniprot_releases_matched` |
| `any_diff_protein_sequence` | bool | Protein sequence differs across versions |
| `any_diff_cds_sequence` | bool | CDS sequence differs across versions |
| `any_missing` | bool | Transcript missing in some versions |

- **Key:** `[enst]`
- **Rows:** ~114,283
- **Built by:** `create_linkers.py --build-gencode-version-map`

### alphafold2_sequences.ht

AlphaFold DB v2 human proteome protein sequences with structure coverage annotations. Used to identify which proteins have AlphaFold structures (for `protein_not_in_alphafold` missing reason).

| Field | Type | Description |
|-------|------|-------------|
| `uniprot_id` | str | UniProt accession |
| `db` | str | "sp" or "tr" |
| `entry_name` | str | UniProt entry name |
| `sequence` | str | Protein sequence |
| `aa_len` | int32 | Sequence length |
| `is_isoform` | bool | From isoforms FASTA (vs canonical) |
| `accession` | str | AlphaFold DB accession |
| `af_start` | int32 | AlphaFold structure coverage start |
| `af_end` | int32 | AlphaFold structure coverage end |

- **Key:** `[uniprot_id]`
- **Built by:** `create_linkers.py --build-alphafold2-sequences`

### Partition interval files (`*.he`)

Serialized Hail expressions (`hl.experimental.write_expression()`) containing partition boundary intervals for the base linker, projected to different key groups. Read via `hl.experimental.read_expression()` and passed to `hl.read_table(..., _intervals=...)` for efficient targeted reads of score HTs.

`vsm_base_partitions.he` contains intervals for the full `LINKER_KEY_FIELDS` key. All other `vsm_base_*_partitions.he` files are projections to specific `KEY_GROUPS` (e.g. `variant`, `variant_transcript`, `aa_substitution_uniprot`).

### Intermediate tables (`intermediate/`)

Per-GENCODE-version intermediate tables built from FASTA and GTF files:

- **`gencode_v{VER}_transcripts.ht`** -- nucleotide sequences, CDS/UTR regions, keyed by `enst`
- **`gencode_v{VER}_translations.ht`** -- protein sequences, keyed by `enst`
- **`gencode_v{VER}_cds.ht`** -- joined transcript + translation + GTF CDS intervals with QC flags, keyed by `enst`

Built by `create_linkers.py --build-gencode-tables`. ~107K rows per version.

### RefSeq tables (`refseq/`)

- **`refseq_{DATE}_proteins.ht`** -- RefSeq protein sequences from FASTA, keyed by `np_id` (e.g. "NP_001355183.1"). Used for popEVE NP-to-UniProt sequence matching.
