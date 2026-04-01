# Missense Score Methods Reference

This document describes each variant effect prediction score imported by `data_preprocessing/import_vsm.py`, including input format, identifier versions, key fields, and score directionality.

---

## Score Summary

| Score | Key Group | Proteins / Genes | Variants | UniProt Version | Ensembl / GENCODE | Genome Build | Paper | Software / Data |
|---|---|---|---|---|---|---|---|---|
| ESM1b | uniprot_map_id, aa_pos, aa_ref, aa_alt | 42,286 isoforms | 486,678,080 | 2021_04 (Swiss-Prot) | -- | -- | [Brandes et al. 2023](https://doi.org/10.1038/s41588-023-01465-0) | [GitHub](https://github.com/ntranoslab/esm-variants) |
| MisFit | aa_pos, aa_ref, aa_alt, uniprot_id | 18,662 proteins | 62,950,093 (after dedup) | 2022_02 (Swiss-Prot + TrEMBL) | Ensembl 104 / GENCODE v38 | GRCh38 | [Zhao et al. 2025](https://doi.org/10.1038/s41467-025-59937-2) | [GitHub](https://github.com/ShenLab/MisFit) |
| RaSP | aa_pos, aa_ref, aa_alt, uniprot_id | 20,504 proteins | 227,747,600 | 2021_02 (union, filtered to AlphaFold DB v2) | -- | -- | [Blaabjerg et al. 2023](https://doi.org/10.7554/eLife.82593) | [GitHub](https://github.com/KULL-Centre/_2022_ML-ddG-Blaabjerg) |
| ProteinMPNN | aa_pos, aa_ref, aa_alt, uniprot_id | 20,296 proteins | 221,282,586 | 2021_02 (union, filtered to AlphaFold DB v2) | -- | -- | [Dauparas et al. 2022](https://doi.org/10.1126/science.add2187) | [GitHub](https://github.com/dauparas/ProteinMPNN) |
| CPT | aa_pos, aa_ref, aa_alt, uniprot_entry | 18,602 proteins | 210,583,460 | 2021_02 (primary) + 2022_02 (fallback) | -- | -- | [Jagota et al. 2023](https://doi.org/10.1186/s13059-023-03024-6) | [GitHub](https://github.com/songlab-cal/CPT); [Zenodo](https://zenodo.org/records/8140323) |
| popEVE | NP, aa_pos, aa_ref, aa_alt | 18,313 NP accessions | 184,997,718 | 2021_02 (primary) + 2025_10 (fallback), sequence matching | -- | -- | [Frazer et al. 2025](https://doi.org/10.1038/s41588-025-02400-1) | [GitHub](https://github.com/debbiemarkslab/popEVE); [Web](https://pop.evemodel.org) |
| AlphaMissense (canonical) | uniprot_id, aa_pos, aa_ref, aa_alt | 20,516 proteins | 216,175,351 | 2021_02 | -- | -- | [Cheng et al. 2023](https://doi.org/10.1126/science.adg7492) | [GitHub](https://github.com/google-deepmind/alphamissense); [Zenodo](https://zenodo.org/records/10813168) |
| AlphaMissense (isoforms) | enst, aa_pos, aa_ref, aa_alt | 63,035 transcripts | 421,312,320 | 2021_02 (primary) + 2025_10 (fallback), sequence matching | Ensembl 98 / GENCODE v32 | -- | [Cheng et al. 2023](https://doi.org/10.1126/science.adg7492) | [GitHub](https://github.com/google-deepmind/alphamissense); [Zenodo](https://zenodo.org/records/10813168) |
| PrimateAI-3D | enst, aa_pos, aa_ref, aa_alt | 19,068 transcripts | 63,302,208 | 2021_02 (primary) + 2025_10 (fallback), GENCODE v35 sequence matching | Ensembl 101 / GENCODE v35 | -- | [Gao et al. 2023](https://doi.org/10.1126/science.abn8197) | [GitHub](https://github.com/Illumina/PrimateAI-3D); [Web](https://primateai3d.basespace.illumina.com/) |
| gMVP (standalone) | enst, aa_pos, aa_ref, aa_alt | -- | 65,009,313 (after dedup) | -- | -- | GRCh38 | [Li et al. 2022](https://doi.org/10.1038/s41467-022-34025-5) | [gMVP pre-computed scores](https://doi.org/10.1038/s41467-022-34025-5) |
| PolyPhen-2 v2.2.2 | locus, alleles, enst | 107,354 transcripts | 273,297,643 | -- | Ensembl 105 / GENCODE 39 (VEP v105) | GRCh38 | [Adzhubei et al. 2010](https://doi.org/10.1038/nmeth0410-248); [Adzhubei et al. 2013](https://doi.org/10.1002/0471142905.hg0720s76) | [Web](http://genetics.bwh.harvard.edu/pph2/) |
| SIFT v5.2.2 | locus, alleles, enst | 103,767 transcripts | 270,062,117 | -- | Ensembl 105 / GENCODE 39 (VEP v105) | GRCh38 | [Ng & Henikoff 2003](https://doi.org/10.1093/nar/gkg509); [Kumar et al. 2009](https://doi.org/10.1038/nprot.2009.86) | [Web](https://sift.bii.a-star.edu.sg/sift4g/) |
| REVEL | locus, alleles, aa_ref, aa_alt | -- | -- | -- | Scores: GENCODE v9 / Ensembl 64 (GRCh37); ENST column dropped (undocumented version) | GRCh37 native; GRCh38 via liftOver | [Ioannidis et al. 2016](https://doi.org/10.1016/j.ajhg.2016.08.016) | [Web](https://sites.google.com/site/revelgenomics/); [Zenodo](https://zenodo.org/records/7072866) |
| MPC | locus, alleles, enst | 18,245 transcripts | 70,313,598 | -- | gnomAD v4.1.1 annotation pipeline (VEP v105 / Ensembl 105 / GENCODE 39) | GRCh38 (native; gnomAD v4.1.1) | [Samocha et al. 2017](https://doi.org/10.1101/148353) | [GitHub](https://github.com/broadinstitute/regional_missense_constraint) |
| CADD v1.7 | locus, alleles | -- | -- | -- | Ensembl 110 / GENCODE 44 (VEP v110) | GRCh38 | [Kircher et al. 2014](https://doi.org/10.1038/ng.2892); [Schubach et al. 2024](https://doi.org/10.1093/nar/gkad989) | [Web](https://cadd.gs.washington.edu/); [GitHub](https://github.com/kircherlab/CADD-scripts) |
| GPN-MSA | locus, alleles | -- | 8,804,242,314 | -- | Ensembl 109 / GENCODE 43 | GRCh38 | [Benegas et al. 2025](https://doi.org/10.1038/s41587-024-02511-w) | [GitHub](https://github.com/songlab-cal/gpn); [HuggingFace](https://huggingface.co/datasets/songlab/gpn-msa-hg38-scores) |
| phyloP | locus | -- | 2,852,623,265 | -- | -- | GRCh38 | [Pollard et al. 2010](https://doi.org/10.1101/gr.097857.109); [Zoonomia Consortium 2020](https://doi.org/10.1038/s41586-020-2876-6); [Christmas et al. 2023](https://doi.org/10.1126/science.abn3943) | [PHAST](http://compgen.cshl.edu/phast/); [Cactus 241-way](https://hgdownload.cse.ucsc.edu/goldenPath/hg38/cactus241way/) |
| dbNSFP4 variant (PrimateAI, M-CAP) | locus, alleles | -- | -- | -- | -- | GRCh38 (via dbNSFP 4.4a) | [Sundaram 2018](https://doi.org/10.1038/s41588-018-0167-z); [Jagadeesh 2016](https://doi.org/10.1038/ng.3703) | [dbNSFP](https://sites.google.com/site/jpaborern/dbnsfp) |
| dbNSFP4 transcript (MVP, gMVP) | locus, alleles, enst | -- | -- | -- | GENCODE v29 / Ensembl 94 (dbNSFP 4.4a) | GRCh38 (via dbNSFP 4.4a) | [Qi 2021](https://doi.org/10.1093/nar/gkaa1113); [Li 2022](https://doi.org/10.1038/s41467-022-34025-5) | [dbNSFP](https://sites.google.com/site/jpaborern/dbnsfp) |

## Pipeline Status

| Score | Key | Import | Map | Validate |
|-------|-----|--------|-----|----------|
| ESM1b | `uniprot_map_id, aa_pos, aa_ref, aa_alt` | Parse bare UniProt accessions, resolve to canonical isoform IDs via 2021_04 sprot | `map_bare_uniprot`: join to UniProt 2021_04 sprot canonical isoforms by `uniprot_id` | UniProt mapping + coverage + sequence match |
| MisFit | `uniprot_id, aa_pos, aa_ref, aa_alt` | Parse V1.5 SNV file; prepend "chr" to `Chrom`; dedup on protein-level key | `map_bare_uniprot`: join to UniProt 2021_04 sprot+trembl union by `uniprot_id` | UniProt mapping + coverage + sequence match; GENCODE v38 cross-check |
| RaSP | `uniprot_id, aa_pos, aa_ref, aa_alt` | Read pre-computed AlphaFold predictions HT | `map_bare_uniprot`: join to UniProt 2021_02 union filtered to AF DB v2 IDs | UniProt mapping + coverage + sequence match |
| ProteinMPNN | `uniprot_id, aa_pos, aa_ref, aa_alt` | Read pre-computed HT; rename `uniprot` → `uniprot_id` | `map_bare_uniprot`: join to UniProt 2021_02 union filtered to AF DB v2 IDs | UniProt mapping + coverage + sequence match |
| CPT | `uniprot_entry, aa_pos, aa_ref, aa_alt` | Parse per-protein CSVs; resolve entry names to accession IDs via 2022_02 sprot+trembl | `map_bare_uniprot`: join to UniProt 2021_02 (primary) + 2022_02 (fallback) | UniProt mapping + coverage + sequence match; entry_name lookup |
| popEVE | `NP, aa_pos, aa_ref, aa_alt` | Parse popEVE scores; includes EVE and ESM-1v subscores | `map_refseq_np`: match NP accessions to UniProt via 2021_02 (primary) + 2025_10 (fallback) sequence matching | Coverage + sequence match |
| AM (canonical) | `uniprot_id, aa_pos, aa_ref, aa_alt` | Parse protein-level AA substitutions file | `map_bare_uniprot`: join to UniProt 2021_02 by `uniprot_id` | UniProt mapping + coverage + sequence match |
| AM (isoforms) | `enst, aa_pos, aa_ref, aa_alt` | Parse isoform AA substitutions file; strip ENST version suffix | `map_am_isoforms`: match GENCODE v32 ENSTs to UniProt 2021_02 (primary) + 2025_10 (fallback) via sequence | Coverage + sequence match |
| PrimateAI-3D | `enst, aa_pos, aa_ref, aa_alt` | Parse tab-separated scores; dedup on protein-level key | `map_transcript_aa`: match GENCODE v35 ENSTs to UniProt 2021_02 (primary) + 2025_10 (fallback) via sequence | Coverage + sequence match |
| gMVP | `enst, aa_pos, aa_ref, aa_alt` | Parse gMVP scores; dedup on transcript+AA key | No mapping | -- |
| PolyPhen-2 | `locus, alleles, enst` | Extract from VEP v105 context HT | No mapping (already on GENCODE v39) | -- |
| SIFT | `locus, alleles, enst` | Extract from VEP v105 context HT | No mapping (already on GENCODE v39) | -- |
| MPC | `locus, alleles, enst` | Read gnomAD v4.1.1 MPC HT; rename `transcript` → `enst` | No mapping (already on GENCODE v39) | -- |
| REVEL | `locus, alleles, aa_ref, aa_alt` | Parse CSV; use GRCh38 liftOver coords; drop transcript IDs; dedup on AA change (86 ties) | No mapping (amino-acid-level, no transcript) | -- |
| CADD | `locus, alleles` | Parse whole-genome SNV TSV | No mapping (locus-only) | -- |
| GPN-MSA | `locus, alleles` | Parse headerless TSV | No mapping (locus-only) | -- |
| phyloP | `locus` | Read pre-computed phyloP HT | No mapping (locus-only) | -- |
| dbNSFP4 variant | `locus, alleles` | Read pre-built dbNSFP 4.4a HT | No mapping (locus-only) | -- |
| dbNSFP4 transcript | `locus, alleles, enst` | Read pre-built dbNSFP 4.4a HT | Deferred | Deferred |

---

## Scores Keyed by Protein Identifiers

### ESM1b

#### Import

- **Score field:** `esm1b`
- **Imported key:** `[aa_pos, aa_ref, aa_alt, uniprot]`
- **Directionality:** Higher = less deleterious
- **Input format:** Tab-separated, one file per UniProt entry (e.g. `O75030_LLR.txt.bgz`)

  ```
  aa_alt    aa_pos    aa_ref    esm_score    uniprot
  A         1         M         -7.342       O75030
  ```

- **UniProt version:** 2021_04 release (Nov 2021), Swiss-Prot only (no TrEMBL). The paper states sequences were taken "in February 2022", which is consistent with the 2021_04 release being the latest available at that time (2022_01 was released Feb 23, 2022). The specific release version and Swiss-Prot restriction were determined from examining the precomputed data, not stated explicitly in the paper.
- **Isoform handling:** Includes all isoforms. The raw `uniprot` field uses bare accessions for canonical isoforms (e.g. `O75030`) and full isoform IDs for non-canonical isoforms (e.g. `O75030-2`). UniProt resolution is deferred to the mapping step. ~1.8 million variants across ~9,000 genes were identified as "isoform-sensitive" (damaging in certain isoforms while neutral in others).
- **Genome build:** None (purely protein-level score, no genomic coordinates)
- **Position:** 1-based amino acid position
- **Source:** `gs://missense-scoring/esm1b-650m-brandes/proc/*.txt.bgz`

#### Mapping

- **Mapped key:** `[uniprot_map_id, aa_pos, aa_ref, aa_alt]`
- **Function:** `map_esm1b()` in `genetics_gym/utils/mapping.py`
- **UniProt HT:** 2021_04 Swiss-Prot isoform mapping HT (from `make_uniprot_isoform_mapping`), keyed to match ESM1b's raw `uniprot` field format: bare accession for canonical isoforms, full isoform ID for non-canonical.
- **Fields added:**
  - `uniprot_map_id`: the UniProt HT `id` field (e.g. `"O75030-1"`), used as lookup key for validation
  - `uniprot_id`: bare UniProt accession (e.g. `"O75030"`)
  - `uniprot_isoform`: resolved isoform ID (e.g. `"O75030-1"`)
  - `original_uniprot_isoform_id`: the original raw `uniprot` value before mapping
- **Output:** `gs://gnomad-julia/genetics_gym/mapped_vsm/esm1b.ht`

#### Validation

- **Function:** `validate_esm1b_uniprot_mapping()` in `genetics_gym/utils/validation.py`
- **Method:** Groups mapped ESM1b HT by `uniprot_map_id`, aggregates `max(aa_pos)`, then looks up each entry in the 2021_04 sprot HT (keyed by `id`) to compare sequence lengths.
- **Results (2021_04 sprot, after duplicate ID filtering):**
  - Total isoforms in sprot HT: 42,351
  - ESM1b proteins (unique `uniprot_map_id`): 42,286
  - Resolved bare → isoform ID: 10,614
  - Found in UniProt HT: 42,286 (100%)
  - Sequence length match: 42,286 (100%)
  - Sequence length mismatch: 0
  - Not found in UniProt HT: 0
  - UniProt isoforms missing from ESM1b (anti-join): 65 (65/42,351 = 0.15%) — includes single-isoform entries without isoform FASTA data (e.g. P0DOX2–P0DOX8 immunoglobulin light chains), multi-isoform proteins entirely absent (e.g. P49895 with 7 isoforms, Q16881 with 7 isoforms), and individual non-canonical isoforms (e.g. O00468-2, Q7RTX1-4)

#### Method

- **Score type:** Log-likelihood ratio (LLR): `log P(variant_aa | context) - log P(wildtype_aa | context)`. More negative values indicate the variant is much less likely than the wild type, suggesting a damaging effect.
- **Model:** `esm1b_t33_650M_UR50S` — 33-layer Transformer, ~650M parameters, trained on UniRef50 (~250M protein sequences). Max sequence length is 1,022 amino acids; longer sequences use a sliding window approach with sigmoid-weighted averaging.
- **Coverage:** 42,336 human protein isoforms, ~450 million missense variant predictions.

### MisFit

#### Import

- **Score fields:** `MisFit_D`, `MisFit_S`
- **Key:** `[uniprot_id, aa_pos, aa_ref, aa_alt]`
- **Directionality:** Higher = more deleterious (both fields)
- **Input format (V1.5):** Single tab-separated file `MisFit_V1.5_SNV.txt.gz` with genomic coordinates and all mapping embedded. Supersedes the old per-protein-file format.

  ```
  Chrom  Pos  Ref  Alt  UniprotID  Symbol  GeneID  TranscriptID  Ensembl_protein_position  Uniprot_position  AA_ref  AA_alt  MisFit_D  MisFit_S
  1      925952  C  T  Q8NH21  OR4F5  79501  ENST00000332831  69  69  T  I  0.123  0.000456
  ```

  Note: `Chrom` has no `chr` prefix (e.g. `"1"`, not `"chr1"`). All identifier mapping is embedded — no separate mapping file is needed.

- **UniProt version:** V1.5 file embeds `UniprotID` directly. We resolve bare UniProt accessions to canonical isoform IDs (`uniprot_isoform`) via the UniProt **2022_02** release (Swiss-Prot + TrEMBL union), using `isoform_canonical` entries. All MisFit entries are canonical isoforms; the isoform ID is looked up from the canonical HT and falls back to the bare accession if not found. Version sweep across releases: 2021_02 (18,547 matched), 2021_03 (18,550), 2021_04 (18,575), 2022_01 (18,631), **2022_02 (18,636)**, 2025_10 (18,494 — worse due to continued sequence updates). 2022_02 is the best-matching release.
- **Deduplication:** Multiple genomic variants can map to the same amino acid substitution (synonymous codon positions, splice region variants). Confirmed that all 6.4M duplicate (aa_pos, aa_ref, aa_alt, uniprot_id) tuples have identical MisFit_D and MisFit_S values. Deduplicated to protein-level key during import, reducing rows from 70,271,717 to 62,950,093.
- **Ensembl version:** Ensembl 104 / GENCODE v38 (May 2021), on GRCh38. Confirmed by the repo's `variant/list/README.md` ("Ensembl 104 and Gencode v38 of assembly GRCh38"), `get_geneset.R` reading `ensembl_104_transcripts.txt`, and Ensembl REST API calls to `may2021.rest.ensembl.org`. The `TranscriptID` column in V1.5 provides the ENST directly. All rows are annotated with `ensembl_version = "104"`.
- **ID mapping:** V1.5 embeds `UniprotID`, `TranscriptID`, `GeneID`, `Symbol`, and both `Ensembl_protein_position` and `Uniprot_position`. No separate mapping file or sequence alignment step required for import.
- **Genome build:** GRCh38
- **Position:** 1-based amino acid position (`Uniprot_position` column; UniProt numbering)
- **Source:** `gs://missense-scoring/misfit_2025/MisFit_V1.5_SNV.txt.gz`
- **Previous source (old format):** `gs://missense-scoring/misfit/raw/MisFit_by_Uniprot/*.txt.gz` (one file per UniProt entry; superseded by V1.5)

#### Method

- **Score types:**
  - `MisFit_D` (Molecular Damage): The estimated molecular-level damage effect of a missense variant, range 0--1 (sigmoid-transformed). Gene-independent — designed to be comparable across genes, analogous to DMS functional readouts.
  - `MisFit_S` (Selection Coefficient): The estimated heterozygous selection coefficient at the population level, range ~10^-6 to 1. Gene-dependent — derived from both variant-level damage and gene-level constraint (`s_gene`).
- **Model:** Two-stage probabilistic graphical model. Stage 1 uses a Transformer (1 layer, 8 attention heads) over ESM-2 embeddings (650M parameter protein language model) plus AlphaFold2 v2 structural features (atom coordinates, secondary structure) to estimate molecular damage `d`. Stage 2 refines with observed allele counts via variational inference to produce selection coefficients `s`. Allele counts follow a Poisson-Inverse-Gaussian distribution parameterized by selection coefficient, mutation rate, and sample size.
- **Training data:** 236,017 individuals of European ancestry: 145,103 UKBB exomes (Nov 2020), 56,885 gnomAD v2.1.1 exomes (non-Finnish European), 34,029 gnomAD v3.1.2 genomes (non-Finnish European).
- **Gene selection:** 18,708 protein-coding genes, one protein sequence per gene selected from Ensembl v104 (GENCODE v38) in priority order: (1) UniProt canonical isoform; (2) MANE Select transcript; (3) Ensembl canonical transcript (usually the longest). Among them, 18,605 have available population sequencing data for missense variants and 16,623 for protein-truncating variants.
- **Coverage:** All possible missense variants from single nucleotide substitutions in coding regions (18,662 proteins in imported HT; 46 fewer than the 18,708 reported, likely filtered during scoring).

#### MisFit Preprocessing Pipeline

The MisFit pipeline ([ShenLab/MisFit](https://github.com/ShenLab/MisFit/tree/9c071a30ccf69752b9f00fd65bb8bc63ef5dcb3a)) proceeds in the following order:

1. **Gene selection** (`variant/list/get_geneset.R`): Select one transcript per gene from Ensembl v104. Priority: MANE Select → Ensembl canonical. Outputs `geneset.txt` with 19,349 genes (GeneID, TranscriptID, ProteinID, Symbol, Strand, Chrom). Note: this script does *not* implement the UniProt canonical isoform as first priority — only MANE Select then Ensembl canonical.

2. **CDS interval extraction** (`variant/list/get_cds_pos.py`): Parse GENCODE v38 GFF3 for CDS features of selected transcripts, extending coordinates by ±2bp to capture splice donor/acceptor sites. Strips "chr" prefix, converts "M" → "MT".

3. **SNV enumeration** (`variant/list/get_ref_context.py`): For each CDS position, extract trinucleotide context from the GRCh38 reference genome (Ensembl v104 VEP cache FASTA) and enumerate all 3 possible alternate alleles. Handles overlapping CDS intervals to avoid duplicate positions. Produces ~100M variant records.

4. **AlphaFold2 protein inventory** (`variant/prot/fetch_uniprotid.py`): List all UniProt IDs that have AF2 structure files (`AF-{id}-F1-model_v2.pdb.gz`).

5. **UniProt → Ensembl mapping** (`variant/prot/map_uniprot_ensembl.py`): Map AF2 UniProt IDs to Ensembl transcript IDs via `HUMAN_9606_idmapping.dat.gz` (`Ensembl_TRS` entries), stripping version suffixes.

6. **Gene-UniProt join** (script not in repo, creates `geneset_uniprot.txt`): Join `geneset.txt` (transcript per gene) with UniProt IDs. This is where transcript–protein misassignment can occur — see below.

7. **AF2 feature extraction** (`variant/prot/process_cif.py`): Parse AF2 mmCIF structure files. For each protein fragment, extract per-residue backbone atom coordinates (N, CA, C), amino acid identity (`refAA`), and secondary structure annotations. Proteins >2700 aa are split into overlapping fragments (1400 aa windows, 200 aa stride). Outputs per-fragment coordinate tables.

8. **Sequence validation** (`variant/prot/check_refseq.py`): For each protein, compare the AF2 structure's `refAA` sequence against the UniProt FASTA sequence at the expected fragment offset. Proteins with mismatches are flagged to `seq_inconsistent.txt`.

9. **Re-fragment inconsistent proteins** (`variant/prot/add_seq.py`): Re-split flagged proteins into AF2-compatible fragments using the same 2700 aa max / 1400 aa window / 200 aa stride scheme, for re-prediction with updated sequences.

10. **Population genetics model** (`pop_model_2/`): Simulate variant frequency spectra and fit Poisson-Inverse-Gaussian distribution parameters.

11. **Feature building** (`model/model_wgene/build_feature.py`): Construct per-variant input features (ESM-2 embeddings, AF2 structural coordinates, secondary structure, MSA data) indexed by UniProt ID.

12. **Model training** (`model/model_wgene/train_model.py`): Train the probabilistic graphical model.

13. **Score output** (`model/model_wgene/output_model.py`, `output_post_model.py`): Generate per-protein MisFit_D and MisFit_S scores. Model outputs are per UniProt ID; the final SNV file combines these with transcript/gene metadata from `geneset_uniprot.txt`.

#### Transcript–Protein Misassignment

The transcript selection (step 1) and protein selection (step 6) are independent processes joined only by gene name. The R script selects a transcript per gene (MANE Select → Ensembl canonical), while the protein pipeline independently fetches AlphaFold2 structures per UniProt ID and maps them to Ensembl transcripts via the UniProt ID mapping file (`HUMAN_9606_idmapping.dat.gz`). For most genes these agree, but for ~23 genes the scored protein and the selected transcript encode different proteins.

**Key detail:** MisFit uses AlphaFold2 structure sequences (extracted from CIF files), not UniProt sequences directly. The AF2 DB v2 human proteome used UniProt ~2021_02 sequences. UniProt entries may have been updated since then, so the AF2 structure sequence is the ground truth for what was actually scored.

**Example — MYOCOS (ENST00000637303 / A0A1B0GUC4):**

| Source | ID | Length | Notes |
|--------|----|--------|-------|
| Selected transcript (step 1) | ENST00000637303 | 107 aa | GENCODE v38/Ensembl v104 |
| AF2 structure (scored protein) | A0A1B0GTE5 | 80 aa | Separate AF2 entry at time of scoring |
| AF2 structure (not scored) | A0A1B0GUC4 | 108 aa | Different AF2 entry for same gene |
| A0A1B0GUC4's MANE Select transcript | ENST00000637642 | 80 aa | Encodes the 80 aa isoform |
| V1.5 output UniProt ID | A0A1B0GUC4 | — | Because A0A1B0GTE5 was merged into it in 2024_01 |

**What happened:**
1. `get_geneset.R` selected ENST00000637303 (107 aa) for MYOCOS
2. `fetch_uniprotid.py` found two AF2 structures: A0A1B0GUC4 (108 aa) and A0A1B0GTE5 (80 aa)
3. `map_uniprot_ensembl.py` used an older `HUMAN_9606_idmapping.dat.gz` that mapped A0A1B0GTE5 → ENST00000637303 (UniSave version 25 of A0A1B0GUC4 confirms ENST00000637303 was listed as an Ensembl cross-reference when the sequence was 80 aa, with A0A1B0GTE5 as a secondary accession)
4. MisFit scored A0A1B0GTE5's 80 aa AF2 structure but paired it with ENST00000637303 (107 aa) in the output
5. In UniProt release 2024_01, A0A1B0GTE5 was merged into A0A1B0GUC4, so the V1.5 output lists A0A1B0GUC4 as the UniProt ID

The `aa_ref` values at positions 2–78 match ENST00000637642's sequence exactly, confirming the scores were computed on the 80 aa protein. Positions 1 and 80 are absent likely because position 1 (Met) is a start codon (substitutions are start-loss, not missense) and position 80 (terminal residue) may similarly lack scoreable missense variants.

**Note:** A0AAA9Y3V5 (TrEMBL, 107 aa) now maps to ENST00000637303 in current UniProt, but it was not added until release 2024_03 and is irrelevant to the original MisFit scoring.

For the 26 proteins with `seq_len_match = False` (max_aa_pos not matching UniProt 2022_02 canonical sequence length), most or all are cases of this transcript–protein misassignment. The actual protein scored was a different (shorter) isoform than the one currently associated with the UniProt ID, and `max_aa_pos` reflects coverage of the *scored* protein minus terminal residues. GENCODE v38 validation shows 3 of the 26 match the v38 translation length, and the remaining 23 have `max_aa_pos` less than both UniProt and GENCODE v38 lengths. Of the 26, 1 (J3QSS5) has been deleted from UniProt ("Deleted from sequence source (ENSEMBL)" in 2023_01), and the rest are active with sequence length differences.

#### Mapping

- **Function:** `map_misfit` in `genetics_gym/utils/mapping.py`
- **UniProt version:** 2022_02 (sprot + trembl union)
- **Mapping strategy:** MisFit uses bare UniProt accessions. `map_misfit` calls `map_bare_uniprot` to resolve each accession to a canonical `uniprot_isoform` ID, then annotates each protein with a `seq_len_match` boolean comparing `max(aa_pos)` against the canonical sequence length.
- **Added fields:** `uniprot_map_id`, `uniprot_isoform`, `seq_len_match`
- **Sequence length matching:**
  - Total proteins: 18,662
  - Matched (`seq_len_match = True`): 18,636
  - Mismatched (`seq_len_match = False`): 26
  - Not found: 0

#### Validation

- **Function:** `validate_misfit_uniprot_mapping` in `genetics_gym/utils/validation.py`
- **Results (UniProt 2022_02):**
  - Total proteins: 18,662
  - Resolved bare → isoform ID: 10,168
  - Found in UniProt HT: 18,662 (100%)
  - Sequence length match: 18,636 (99.9%)
  - Sequence length mismatch: 26
  - Not found: 0
  - GENCODE v38 found (by enst): 18,662 (100%)
  - GENCODE v38 length match: 18,553
- **Reverse coverage (UniProt 2022_02 canonical):**
  - Total canonical proteins: 204,858
  - Present in MisFit: 18,662 (9.1%)
  - Missing from MisFit: 186,339 (expected — MisFit scores only one protein per gene for ~18.7K genes)
- **Mismatches:** The 26 sequence length mismatches are mostly transcript–protein misassignment cases (see above). 1 (J3QSS5) was deleted from UniProt in 2023_01. 3 match GENCODE v38 translation length (O14492, P10826, Q05C16). The remaining 22 have `max_aa_pos` differing from both UniProt and GENCODE v38 lengths. All 26 have `seq_len_match = False` in the mapped HT.

### RaSP

#### Import

- **Score field:** `rasp_score`
- **Key:** `[uniprot_id, aa_pos, aa_ref, aa_alt]`
- **Directionality:** Higher = more deleterious (positive ddG = destabilizing)
- **Input format:** Hail Table with AlphaFold2 structure predictions

  ```
  Key: [uniprot, variant]
  Fields: pdbid, wt_nlf, mt_nlf, score_ml_fermi, score_ml, b_factors
  ```

- **UniProt version:** AlphaFold2 DB v2 (Dec 2021), UP000005640_9606 (human proteome), UniProt **2021_02**. The human proteome structures were first released in AlphaFold DB v1 (July 2021) using sequences from UniProt 2021_02 (confirmed by Tunyasuvunakool et al. 2021: "Sequences for the human reference proteome were obtained from UniProt release 2021_02"). AlphaFold DB v2 added Swiss-Prot entries but did not change the UniProt release for existing proteomes; UniProt 2021_04 was not adopted until AlphaFold DB v4 (July 2022).
- **Score used:** `score_ml` (renamed to `rasp_score`). `score_ml_fermi` is the Fermi-transformed intermediate; `b_factors` likely corresponds to AlphaFold2 pLDDT confidence scores.
- **Variant parsing:** `variant` field format is e.g. `M1A` - first char is ref, middle digits are position, last char is alt
- **Genome build:** None (purely protein structure-level score, no genomic coordinates)
- **Position:** 1-based amino acid position
- **Source:** `gs://nnfc-fdp-konrad-public/RaSP/rasp_preds_alphafold_UP000005640_9606_HUMAN_v2.ht`

#### Method

- **Score type:** Predicted change in thermodynamic stability (ddG / Delta-Delta-G) in kcal/mol. Trained on Rosetta `cartesian_ddg` calculations (not experimental ddG directly), enabling a larger and less biased training set. The Fermi switching function focuses training on the ddG range [-1, 7] kcal/mol.
- **Model:** Two-stage architecture: (1) A self-supervised 3D CNN encodes each residue's local atomic environment (voxelized sphere, 6 atom-type channels) into a 100-dimensional representation, trained to predict wild-type amino acid identity from 2,336 high-resolution crystal structures. (2) A supervised fully-connected neural network (3 layers: 128, 64, 16 nodes) takes the 3D CNN representation plus one-hot amino acid labels to predict ddG. ~480--1,036x faster than Rosetta cartesian_ddg.
- **Coverage:** ~230 million unique variant predictions across 23,391 human protein structures (all possible single amino acid substitutions, 19 alternatives per position).

#### Mapping

- **Function:** `map_bare_uniprot` in `genetics_gym/utils/mapping.py`
- **UniProt version:** 2021_02 (Swiss-Prot + TrEMBL union, filtered to AlphaFold DB v2 proteins)
- **Mapping strategy:** RaSP uses bare UniProt accessions from the AlphaFold2 DB v2 human proteome. The UniProt union HT is filtered to proteins present in the AlphaFold DB v2 ID list (`all_af_v2_uniprot.txt`) before mapping. `map_bare_uniprot` then filters to canonical isoforms, keys by `uniprot_id`, and resolves each accession to a canonical `uniprot_isoform` ID (e.g. "Q99972" → "Q99972-1").
- **Added fields:** `uniprot_map_id`, `uniprot_isoform`

#### Validation

- **Function:** `validate_rasp_uniprot_mapping` in `genetics_gym/utils/validation.py`
- **Results:**
  - Total proteins: 20,504
  - Found in UniProt HT: 20,504 (100%)
  - Sequence length match: 20,499 (99.98%)
  - Sequence length mismatch: 5 (Q04741, Q8WXI7, Q8WYJ6, Q8WZ42, Q9Y2G2)
  - Not found: 0
- **Reverse coverage (AlphaFold DB v2 ∩ UniProt 2021_02 canonical):**
  - Total canonical proteins: 20,504
  - Present in RaSP: 20,504 (100%)
  - Missing from RaSP: 0
- **Coverage:**
  - Total variants: 227,747,600
  - Missing scores: 0
  - Incomplete proteins: 0
  - Score range: -3.9553 to 14.4043 (predicted ΔΔG in kcal/mol, not bounded to [0,1])
- **Mismatches:** The 5 sequence length mismatches have two distinct causes:
  - **Truncated AF v2 structures (2):** Q8WXI7 (14,507 aa, max_aa_pos=1,400) and Q8WZ42 (34,350 aa, max_aa_pos=1,400) — giant proteins where AF v2 only modeled the first 1,400 residues.
  - **Sequence updated in later UniProt release (3):** Q04741, Q8WYJ6, and Q9Y2G2 — all had their canonical sequence updated in UniProt 2021_03, after the 2021_02 release used by AF v2/RaSP.

### ProteinMPNN

#### Import

- **Score field:** `proteinmpnn_llr`
- **Key:** `[uniprot_id, aa_pos, aa_ref, aa_alt]`
- **Directionality:** Higher = less deleterious
- **Input format:** Hail Table

  ```
  Key: [uniprot, aa_pos, aa_ref, aa_alt]
  Fields: AF_structure_name, ref_log_p, alt_log_p, proteinmpnn_llr
  ```

- **UniProt version:** AlphaFold2 DB v2 (Dec 2021), UniProt 2021_02. An AF2-to-UniProt isoform mapping (`af2db_uniprot_final.ht`) is used to annotate `uniprot_isoform`.
- **Genome build:** None (purely protein structure-level score, no genomic coordinates)
- **Position:** 1-based amino acid position
- **Source:** `gs://missense-scoring/mpnn-outputs/AF_total_variants.ht`

#### Method

- **Score type:** Log-likelihood ratio (LLR) from an inverse folding model: `proteinmpnn_llr = alt_log_p - ref_log_p`, where `ref_log_p = log P(wildtype_aa | backbone_structure, sequence_context)` and `alt_log_p = log P(mutant_aa | backbone_structure, sequence_context)`. A very negative LLR means the mutant amino acid is strongly disfavored by the structural context, indicating a likely deleterious variant.
- **Model:** ProteinMPNN is a graph neural network for protein sequence design (inverse folding). Architecture: 3 encoder + 3 decoder layers, 128 hidden dimensions, message passing on a k-nearest-neighbor graph (k=48) of residues based on C-alpha distances. Input features include distances between N, C-alpha, C, O, and virtual C-beta atoms, plus relative orientations as quaternions. The decoder is order-agnostic autoregressive (randomly sampled decoding order). 52.4% native sequence recovery on test set.
- **Training data:** Protein assemblies from the PDB as of Aug 2, 2021 (X-ray or cryo-EM, <3.5 A resolution, <10,000 residues), clustered at 30% sequence identity (25,361 clusters). Trained on experimental structures but applied to AlphaFold2-predicted structures for variant scoring.
- **Variant scoring approach:** ProteinMPNN was designed for protein design but is repurposed for variant effect prediction: for each position, the model computes conditional probabilities over all 20 amino acids given the AlphaFold2 backbone structure and wildtype sequence context. The LLR between mutant and wildtype probabilities measures structural compatibility of the substitution.
- **Coverage:** All possible single amino acid substitutions across the AlphaFold2 DB v2 human proteome (~23,000 proteins).

#### Mapping

- **Function:** `map_proteinmpnn` in `genetics_gym/utils/mapping.py`
- **UniProt version:** 2021_02 (sprot + trembl union), with 2021_03 fallback
- **Mapping strategy:** ProteinMPNN uses bare UniProt accessions from AlphaFold2 DB v2. The UniProt HT is filtered to AlphaFold DB v2 proteins before mapping. `map_bare_uniprot` filters the UniProt HT to canonical isoforms, keys by `uniprot_id`, and resolves each accession to a canonical `uniprot_isoform` ID (e.g. "Q99972" → "Q99972-1"). After mapping, `_annotate_version_matched` groups by `uniprot_id`, computes the max amino acid position, and compares against sequence lengths from both 2021_02 and 2021_03 to determine which version matches.
- **Added fields:** `uniprot_map_id`, `uniprot_isoform`, `uniprot_version_matched`
- **Version matching results:**
  - Total proteins: 20,296
  - Matched 2021_02: 20,293
  - Matched 2021_03: 3 (Q04741, Q8WYJ6, Q9Y2G2)
  - Unmatched: 0

#### Validation

- **Function:** `validate_proteinmpnn_uniprot_mapping` in `genetics_gym/utils/validation.py`
- **Results:**
  - Total proteins: 20,296
  - Found in UniProt HT: 20,296 (100%)
  - Sequence length match: 20,293 (99.99%)
  - Sequence length mismatch: 3 (Q04741, Q8WYJ6, Q9Y2G2)
  - Not found: 0
- **Reverse coverage (AlphaFold DB v2 ∩ UniProt 2021_02 canonical):**
  - Total canonical proteins: 20,504
  - Present in ProteinMPNN: 20,296 (98.99%)
  - Missing from ProteinMPNN: 208
    - seq_len > 1,400 aa: 208 (100%)
    - seq_len <= 1,400 aa: 0
- **208 missing AF v2 proteins:** All 208 missing proteins have UniProt sequences longer than 1,400 amino acids. AlphaFold DB v2 truncates predicted structures at ~1,400 residues for very large proteins, and ProteinMPNN requires structural input — so these proteins were excluded from scoring. None overlap with RaSP's missing set (RaSP covers all 20,504 AF v2 proteins, including the 2 giant proteins Q8WXI7/Q8WZ42 which RaSP scored with truncated structures at max_aa_pos=1,400).
- **Mismatches:** The 3 mismatches (Q04741, Q8WYJ6, Q9Y2G2) are the same proteins that appear in RaSP's 5 mismatches — both use AF v2 / UniProt 2021_02. All three had their canonical sequences updated between UniProt 2021_02 and 2021_03, and AF v2 used the longer pre-update sequences. The `uniprot_version_matched` column records `"2021_03"` for these three proteins. The 2 RaSP-only mismatches (Q8WXI7=MUC16 14,507 aa, Q8WZ42=Titin 34,350 aa) are among the 208 missing from ProteinMPNN due to the >1,400 aa truncation.

### CPT

#### Import

- **Score field:** `cpt1_score`
- **Key:** `[uniprot_entry, aa_pos, aa_ref, aa_alt]`
- **Directionality:** Higher = more deleterious
- **Input format:** CSV, one file per UniProt entry name (e.g. `TYRO_HUMAN.csv.gz`)

  ```
  mutant,CPT1_score
  M1A,0.266730204583536
  ```

- **UniProt version:** The paper states "downloaded May 2022", but sequence length analysis shows the protein set best matches UniProt 2021_02 (only 3 mismatches vs 11 with 2022_02). This is likely because CPT uses ESM-1v features, which were trained on UniProt 2021_02. 74 entry names were added after 2021_02 and are resolved via 2022_02 fallback. Uses UniProt entry names (e.g. `TYRO_HUMAN`), not accession IDs.
- **Genome build:** None (purely protein-level score, no genomic coordinates)
- **Variant parsing:** `mutant` field format is e.g. `M1A`
- **Position:** 1-based amino acid position
- **Source:** `gs://missense-scoring/cpt_all/*.csv.gz`

#### Method

- **Score type:** Logistic regression ensemble output — probability of pathogenicity, range [0, 1]. Training labels were binarized from DMS functional assays: top 40% of variants labeled "functionally normal", bottom 40% labeled "functionally abnormal" (middle 20% excluded). The "1" in CPT-1 is a version designator; no CPT-2 exists.
- **Model:** Cross-Protein Transfer (CPT) learning. An ensemble of 5 per-protein logistic regression models (one per training protein), averaged at test time. The transfer learning mechanism: models are trained on DMS data from 5 proteins but use protein-general features that generalize to any unseen protein. Feature scaling uses global statistics pooled across all training proteins.
- **Features (9 total):** EVE score, ESM-1v score, 100-vertebrate wildtype frequency (UCSC multiz), 100-vertebrate mutant frequency, vanilla ProteinMPNN score (on AlphaFold2 structures), structure-conditioned wildtype frequency, structure-conditioned mutant frequency, Cruciani amino acid property differences, VHSE amino acid scale differences.
- **Training data:** Deep mutational scanning (DMS) data from 5 proteins measuring relative yeast fitness: CALM1, MTHFR, SUMO1, UBC9, TPK1 (all from the same research group). Evaluated on 24,155 ClinVar variants across 1,298 genes.
- **Coverage:** 18,602 human proteins — 3,045 in the EVE set (full model with direct EVE features) and 15,557 in the no-EVE set (with imputed EVE features). All possible single amino acid substitutions per protein.

#### Mapping

- **Function:** `map_cpt` in `genetics_gym/utils/mapping.py`
- **UniProt version:** 2021_02 (primary, sprot + trembl union), 2022_02 (fallback)
- **Mapping strategy:** CPT files are named by UniProt entry name (e.g. `TYRO_HUMAN.csv.gz`). `map_cpt` resolves entry names to canonical isoforms, trying 2021_02 first and falling back to 2022_02 for entry names not found in the primary. After resolution, `_annotate_version_matched` compares each protein's max scored position against canonical sequence lengths from both releases.
- **Added fields:** `uniprot_map_id`, `uniprot_id`, `uniprot_isoform`, `entry_name_source`, `uniprot_version_matched`
- **Mapping results:**
  - Total proteins: 18,602
  - Entry name from 2021_02: 18,528
  - Entry name from 2022_02: 74 (entry names added after 2021_02)
  - Seq len matched 2021_02: 18,599
  - Seq len matched 2022_02: 3 (Q04741, Q8WYJ6, Q9Y2G2)
  - Seq len unmatched: 0
- **UniProt version investigation:** CPT's paper states "downloaded May 2022", which falls between UniProt 2022_01 (Feb 2022) and 2022_02 (May 25, 2022). Testing revealed CPT's sequences best match 2021_02: only 3 mismatches (vs 11 with 2022_02 as primary). The 74 entry names not in 2021_02 were added progressively (6 in 2021_04, 35 in 2022_01, all 74 by 2022_02). CPT uses ESM-1v as one of its 9 features — ESM-1v was trained on UniProt 2021_02, which likely explains why CPT's protein set aligns with that release despite the later download date.

#### Validation

- **Function:** `validate_cpt_uniprot_mapping` in `genetics_gym/utils/validation.py`
- **Results (against primary 2021_02):**
  - Total proteins: 18,602
  - Found in UniProt HT: 18,528 (99.6%)
  - Sequence length match: 18,525
  - Sequence length mismatch: 3 (Q04741/EMX1, Q8WYJ6/SEPT1, Q9Y2G2/CARD8 — same trio as RaSP/ProteinMPNN, sequences updated in 2021_03)
  - Not found in UniProt HT: 74 (entry names resolved via 2022_02 fallback; accessions exist in 2021_02 under different entry names)
- **Reverse coverage (UniProt 2021_02 canonical):**
  - Total canonical proteins: 196,206
  - Present in CPT: 18,528
  - Missing from CPT: 177,678
  - CPT covers ~90% of human genes as claimed in the paper. The denominator includes TrEMBL entries; against Swiss-Prot canonical alone (~20K proteins), 18,602 is close to 90%.
- **Mismatches:** The 3 sequence length mismatches (Q04741, Q8WYJ6, Q9Y2G2) are the same proteins seen in RaSP and ProteinMPNN — all had their canonical sequences updated between UniProt 2021_02 and 2021_03. The `uniprot_version_matched` column records `"2022_02"` for these (2022_02 has the same updated sequences as 2021_03+).

### popEVE

#### Import

- **Score fields:** `popEVE`, `EVE`, `ESM_1v`
- **Additional fields:** `NP` (RefSeq protein ID), `popped_EVE`, `popped_ESM_1v`, `gap frequency`
- **Key:** `[NP, aa_pos, aa_ref, aa_alt]`
- **Directionality:** popEVE: higher = less deleterious; EVE: higher = more deleterious; ESM_1v: higher = less deleterious
- **Input format:** CSV, one file per RefSeq NP accession (e.g. `NP_001310535.1.csv`)

  ```
  mutant,gap frequency,popEVE,popped EVE,popped ESM-1v,EVE,ESM-1v
  M1A,0.751,-3.308,-2.907,-3.709,6.216,-3.254
  ```

- **ID system:** Uses RefSeq NP accessions (not UniProt). The NP ID is extracted from the filename. Specific NCBI/RefSeq annotation version is not stated in the paper.
- **Genome build:** None for scores (purely protein-level); GRCh38 used for UK Biobank variant annotation via VEP RefSeq
- **Variant parsing:** `mutant` field format is e.g. `M1A`
- **Position:** 1-based amino acid position
- **Source:** `gs://missense-scoring/popEVE_ukbb_20250312/*.csv`

#### Method

- **Score types:**
  - `EVE`: Evolutionary index from a Bayesian Variational Autoencoder (VAE) trained on a multiple sequence alignment per protein family. A log-likelihood ratio: `ELBO(variant) - ELBO(reference)`. Higher = more deleterious.
  - `ESM_1v`: Log-probability score from ESM-1v, a 650M-parameter masked protein language model trained on UniRef90. The score used is the **ensemble mean of all 5 ESM-1v model variants** (trained with different random seeds). Higher = less deleterious.
  - `popped_EVE`, `popped_ESM_1v`: Population-calibrated scores — the **posterior mean of individual Gaussian Process classifiers** trained on each evolutionary score separately. Each GP learns the relationship between the evolutionary score and whether a variant has been observed in the UK Biobank. "Popped" is shorthand for "population-calibrated."
  - `popEVE`: The **mean of available GP posterior means**: `popEVE = (popped_EVE + popped_ESM_1v) / Q`, where Q is the number of evolutionary models with predictions for that substitution (1 or 2).
  - `gap frequency`: Fraction of sequences in the multiple sequence alignment with a gap at that position. Higher gap frequency means less evolutionary information available.
- **Model:** Sparse Variational Gaussian Process Classification (GPyTorch). One GP trained per protein per evolutionary model. Architecture: `ZeroMean` prior, `ScaleKernel(RBFKernel())` with initial lengthscale 0.2, 20 inducing points uniformly spaced in [0, 1]. Likelihood: custom Polya-Gamma data augmentation (Wenzel et al. 2019). Training: 6,000 epochs with NGD optimizer (lr=0.1) for variational parameters and Adam (lr=0.05) for hyperparameters. Input scores are min/max normalized to [0, 1]. ~4 minutes per model on AWS p3.2xlarge.
- **Training data:** UK Biobank 500k exome release (~454,787 participants, Backman et al. 2021). Binary labels: variant "seen" (observed in any individual) or "not seen" — a rare variant in a single person is treated the same as a common variant. Variants were annotated using VEP GRCh38 RefSeq.
- **MSA source:** UniRef100 downloaded **March 2022**, used to build MSAs via the EVCouplings pipeline (Jackhmmer). This is a newer download than the original EVE paper (April 2020).
- **Coverage:** ~18,395 genes implied by the Bonferroni correction denominator in the paper. All 19 possible amino acid substitutions at each position per protein.
- **Severity threshold:** -5.056 on the popEVE scale, where variants below this have "99.99% probability of being highly deleterious" (determined by a label-free two-component Gaussian mixture model).

#### Mapping

- **Function:** `map_popeve` in `genetics_gym/utils/mapping.py`
- **Strategy:** Sequence reconstruction + matching. Since popEVE uses RefSeq NP accessions (not UniProt IDs), we reconstruct protein sequences from per-position `aa_ref` values (grouped by NP, sorted by `aa_pos`), then match against UniProt release sequences.
- **UniProt versions:** 2021_02 (primary) + 2025_10 (fallback). 2021_02 matches the AlphaFold DB v2 proteome; 2025_10 recovers 264 additional NPs whose sequences entered UniProt after 2021_02. Together they cover every NP that matches any of our five tested releases. All positions are consecutive (no gaps) across all 18,313 NPs.
- **Mapping results:**
  - Total NPs: 18,313
  - Matched 2021_02: 17,765
  - Matched 2025_10: 264
  - Unmatched: 284
- **Data corrections:** 3 NP accessions have a known data error where `aa_ref` at position 1 is `L` instead of `M` (methionine). Verified against RefSeq protein FASTA (2026-03-10 download): the actual RefSeq sequences have `M` at position 1 and match UniProt. These are corrected at mapping time and flagged with `aa_ref_corrected=True`:
  - `NP_001091974.1` → A0A5H1ZRQ2 (probable ATP-dependent RNA helicase DDX17 isoform 3)
  - `NP_001230115.1` → P11309 (serine/threonine-protein kinase pim-1)
  - `NP_951038.1` → Q9P1T7 (solute carrier organic anion transporter family member 3A1)
- **Added fields:**
  - `uniprot_id`: bare UniProt accession matched by sequence (or missing)
  - `uniprot_isoform`: resolved isoform ID (e.g. "Q9P1T7-1")
  - `uniprot_version_matched`: `"2021_02"` or `"2025_10"` depending on which release matched
  - `aa_ref_corrected`: True only at position 1 rows of the 3 corrected NPs
  - `no_uniprot_match`: True if the NP's sequence could not be matched to any UniProt entry

##### UniProt version match matrix

Each NP's reconstructed sequence was tested against all five available UniProt releases. The table below shows the distinct match patterns across all 18,313 NPs (grouped by which subset of releases each sequence matches):

| Match pattern | Count |
|---------------|-------|
| 2021_02,2021_03,2021_04,2022_02,2025_10 | ~17,736 |
| 2022_02,2025_10 | ~121 |
| 2025_10 | ~109 |
| 2021_02,2021_03,2021_04,2025_10 | ~26 |
| 2021_02,2021_03,2021_04,2022_02 | ~16 |
| other patterns | ~19 |
| none | ~286 |

2021_02 was chosen as primary because it matches the AlphaFold DB v2 human proteome release. 2025_10 is the fallback, providing the best complementary coverage: every NP that matches any release also matches at least one of 2021_02 or 2025_10. Actual totals: 18,029 matched (17,765 primary + 264 fallback), 284 unmatched.

##### Unmatched NP breakdown (~286 total)

| Category | Count | Detail |
|----------|-------|--------|
| RefSeq-only isoforms | ~283 | Sequences present in RefSeq FASTA but absent from all UniProt releases tested. These are genuine RefSeq splice variants with no UniProt equivalent. |
| Retired NP accessions | 4 | NP_001264137.1, NP_001265273.1, NP_001338902.1, NP_055792.1 — not present in current RefSeq (2026-03-10). |
| popEVE data errors (corrected) | 3 | L→M at position 1. Corrected by `map_popeve`; match UniProt after correction. These are no longer unmatched. |

Of the ~286 remaining unmatched, 7 have matching GENCODE v39 translation sequences (could potentially be mapped via the GENCODE-UniProt linker in a future step).

#### Validation

**Coverage validation:**

| Metric | Value |
|--------|-------|
| Total proteins (NP IDs) | 18,313 |
| Total variants | 184,997,718 |
| Proteins with missing score | 18 |
| Global max aa_pos | 2,302 |

**Sequence validation (UniProt 2021_02, all isoforms):**

| Metric | Value |
|--------|-------|
| Total proteins (NP IDs) | 18,313 |
| Matched in UniProt | 17,765 (97.0%) |
| — of which canonical | 15,705 |
| — of which non-canonical | 2,060 |
| Not matched | 548 |

Note: The sequence validation uses the 2021_02-only reconstructed sequence match (single-version). The mapping pipeline uses 2021_02 primary + 2025_10 fallback, achieving 18,029 total matches (17,765 + 264). The 548 unmatched in sequence validation includes 264 NPs that are recovered by the 2025_10 fallback in the mapping step.

---

## Scores Keyed by Genomic Coordinates + Transcript

### AlphaMissense (canonical)

#### Import

- **Score field:** `AM_score`
- **Additional fields:** `consequence`
- **Key:** `[uniprot_id, aa_pos, aa_ref, aa_alt]`
- **Directionality:** Higher = more deleterious
- **Input format:** Tab-separated, with header, `#` comment lines (bgzip-compressed)

  ```
  uniprot_id    protein_variant    am_pathogenicity    am_class
  A0A087X1C5   A2C                0.5495              ambiguous
  ```

  `protein_variant` encodes the substitution as `{aa_ref}{aa_pos}{aa_alt}` (e.g. `A2C`). Parsed into `aa_ref`, `aa_pos`, `aa_alt` fields at import.

- **UniProt version:** 2021_02 (confirmed by Zenodo data release metadata).
- **Ensembl version:** None — the protein-level file (`AlphaMissense_aa_substitutions.tsv.gz`) contains no transcript IDs or genomic coordinates.
- **Genome build:** None (purely protein-level).
- **Position:** 1-based amino acid position.
- **Source:** `gs://dm_alphamissense/AlphaMissense_aa_substitutions.tsv.gz`

  Note: The genomic-coordinates file (`AlphaMissense_hg38.tsv.gz`) was not used because its transcript IDs are GENCODE v32, incompatible with the v39-based linker tables in this project.

#### Method

- **Score type:** Calibrated pathogenicity probability, range [0, 1]. A score of 0.8 means approximately 8 out of 10 variants with that score are expected to be clinically pathogenic. Raw model outputs are calibrated using logistic regression on a held-out set of 1,263 pathogenic + 1,263 benign ClinVar variants.
- **Classification:** Three discrete categories with thresholds set to achieve 90% precision on ClinVar for both benign and pathogenic classes: `likely_benign` (< 0.34), `ambiguous` (0.34--0.564), `likely_pathogenic` (> 0.564).
- **Model:** AlphaMissense is an adaptation of the AlphaFold2 architecture. It uses the same Evoformer stack (48 blocks, non-shared weights) that processes MSA representations and pair representations, with minor architectural differences. The reference protein sequence is cropped to L = 256 residues, with up to N = 50 variants sampled per sequence and MSAs of up to 2,048 sequences. Instead of predicting 3D structures, it outputs a scalar pathogenicity score. It uses AlphaFold Database structures for spatial cropping but does NOT predict structural changes upon mutation.
- **Training:** Two-stage approach. Stage 1: structure pretraining (same as AlphaFold2, with higher weights on masked MSA reconstruction loss). Stage 2: variant fine-tuning with weak labels from population frequency data — benign labels from variants commonly observed in human and primate populations, pathogenic labels from variants never or rarely observed. Self-distillation filters noisy labels: a preliminary model filters out unobserved variants predicted to be likely benign, then the model is retrained on the filtered dataset. ClinVar is NOT used in training, only for calibration and model selection.
- **MSA source:** Jackhmmer searches against UniRef90, MGnify (mgy_clusters_2022_05), and Small BFD (same as AlphaFold2 "reduced_dbs" preset).
- **Coverage:** All 216 million possible single amino acid substitutions across ~20,000 UniProt canonical isoforms (superset of the 71 million SNV-reachable variants in the genomic file). Classification breakdown: ~57% likely_benign, ~32% likely_pathogenic, ~11% ambiguous.

#### Mapping

Uses `map_bare_uniprot` with UniProt 2021_02 (Swiss-Prot + TrEMBL union). Resolves bare `uniprot_id` accessions to canonical isoform IDs (`uniprot_isoform`) and adds `uniprot_map_id` for downstream linker joins.

#### Validation

- **Function:** `validate_am_canonical_uniprot_mapping()` in `genetics_gym/utils/validation.py`
- **Method:** Groups mapped HT by `uniprot_id`, aggregates `max(aa_pos)`, then compares against UniProt 2021_02 canonical sequence lengths. Also performs anti-join to check reverse coverage.
- **Results (2021_02 canonical):**
  - Total proteins in AM canonical: 20,516
  - Found in UniProt HT: 20,516 (100%)
  - Sequence length match: 20,515 (99.995%)
  - Sequence length mismatch: 1 (`D6REC4` — max_aa_pos=292 vs uniprot_seq_len=459). This is not a mapping error: D6REC4 is a TrEMBL entry (no isoform annotation) and AlphaMissense only scored a single variant for this protein (M292V). The `max_aa_pos` reflects incomplete scoring coverage, not a wrong sequence version. The UniProt 2021_02 sequence length (459) is correct; the protein was later extended to 714 aa in 2022_01.
  - Not found in UniProt HT: 0
  - Total canonical proteins in UniProt: 196,206
  - Missing from AM canonical (anti-join): 175,690

### AlphaMissense (isoforms)

#### Import

- **Score field:** `AM_score`
- **Additional fields:** `enst_orig` (versioned transcript ID), `am_class`
- **Key:** `[enst, aa_pos, aa_ref, aa_alt]`
- **Directionality:** Higher = more deleterious
- **Input format:** Tab-separated with `#` comment header (bgzip-compressed, tabix-compatible)

  ```
  transcript_id         protein_variant    am_pathogenicity    am_class
  ENST00000000442.11    M1A                0.2808              likely_benign
  ```

- **UniProt version:** 2021_02 (confirmed by Zenodo data release metadata). Note: previous documentation listed 2021_04, but the Zenodo record explicitly states "UniProt release 2021_02." The isoform files do not contain UniProt IDs — only Ensembl transcript IDs.
- **Ensembl version:** GENCODE v32 (GRCh38). Versioned ENST IDs (e.g. `ENST00000000442.11`) are stored in `enst_orig`; the version suffix is stripped for the `enst` key field.
- **Genome build:** None for isoform files (keyed by transcript + amino acid substitution, no genomic coordinates). hg38 genomic coordinates available in a separate isoform file (`AlphaMissense_isoforms_hg38.tsv.gz`), but the imported file is the protein-level version.
- **Variant parsing:** `protein_variant` field format is e.g. `M1A`
- **Position:** 1-based amino acid position
- **Source:** `gs://dm_alphamissense/AlphaMissense_isoforms_aa_substitutions.tsv.gz`

#### Method

- **Score type:** Same calibrated pathogenicity probability as AlphaMissense (canonical); see that section for model, training, and classification details.
- **AlphaFold DB usage:** The pipeline (`pipeline_missense.py`) fetches AlphaFold DB v4 structures (`AF-{protein_id}-F1-model_v4.cif`) for spatial cropping around the variant position. For isoform transcripts that lack a corresponding AFDB structure, the code falls back to contiguous cropping (a sequence window centered on the variant) instead of 3D spatial cropping.
- **Coverage:** ~60,000 non-canonical transcript isoforms, ~421 million amino acid substitutions. Note: isoform predictions are described as "NOT thoroughly evaluated" in the Zenodo release and should be used with caution.

#### Mapping

- **Function:** `map_am_isoforms` in `genetics_gym/utils/mapping.py`
- **Strategy:** Sequence reconstruction + matching. Protein sequences are reconstructed from per-position `aa_ref` values (grouped by ENST, sorted by `aa_pos`), then matched against UniProt release sequences. Unlike PrimateAI-3D, AM isoforms scores position 1 (start methionine), so reconstruction produces complete sequences with a high match rate (~98.3% against 2021_02 alone).
- **UniProt versions:** 2021_02 (primary, confirmed by Zenodo metadata) + 2025_10 (fallback).
- **Mapping results:**
  - Total ENSTs: 63,035
  - Matched 2021_02: 61,984
  - Matched 2025_10: 498
  - Unmatched: 553

##### UniProt version match matrix

Each ENST's reconstructed sequence was tested against all five available UniProt releases:

| Match pattern | Count |
|---------------|-------|
| 2021_02,2021_03,2021_04,2022_02,2025_10 | 59,230 |
| 2021_02,2021_03,2021_04,2022_02 | 1,296 |
| 2021_02,2021_03,2021_04 | 948 |
| none | 552 |
| 2021_02 | 240 |
| 2021_02,2021_03 | 228 |
| 2022_02,2025_10 | 206 |
| 2025_10 | 172 |
| 2021_04,2022_02,2025_10 | 84 |
| 2021_03,2021_04,2022_02,2025_10 | 36 |
| 2021_02,2021_03,2021_04,2025_10 | 19 |
| other patterns | 24 |

2021_02 was chosen as primary because it matches the AlphaFold DB proteome used by AlphaMissense. 2025_10 is the fallback, recovering 498 additional ENSTs. Together they cover 62,482 of 63,035 ENSTs (99.1%). The 552 unmatched ENSTs have sequences not present in any of the five tested UniProt releases.

##### AlphaFold DB sequence comparison

Reconstructed AM isoform sequences were compared against the AlphaFold2 human proteome FASTA (`UP000005640_9606.fasta.gz` + `UP000005640_9606_additional.fasta.gz`, filtered to human OX=9606). The combined AF2 sequences HT contains 105,633 entries (20,648 canonical + 84,985 isoforms).

| Metric | Count |
|--------|-------|
| Exact sequence match in AF2 | 59,449 (94.3%) |
| No sequence match in AF2 | 3,586 |

Of the 3,586 unmatched:
- Most correspond to GENCODE v32 translations that matched a TrEMBL (unreviewed) UniProt entry. TrEMBL proteins are not included in the AF2 reference proteome FASTAs, which only contain SwissProt (reviewed) entries and their isoforms.
- 8 have a UniProt isoform ID that exists in AF2 but with a different sequence length (e.g. GENCODE v32 sequence diverged from the current UniProt isoform).
- Some canonical isoform matches (e.g. `Q4VXU2-1`) don't appear in AF2 because AF2 stores canonical entries under bare accessions (`Q4VXU2`) without the `-1` suffix, and the sequences may differ in length.

This confirms that AM isoform scoring used contiguous cropping (no 3D structure) for the ~6% of transcripts without a matching AF2 entry, consistent with the pipeline's fallback behavior.

- **Added fields:**
  - `uniprot_id`: bare UniProt accession matched by sequence (or missing)
  - `uniprot_isoform`: resolved isoform ID (e.g. "Q9P1T7-1")
  - `uniprot_version_matched`: `"2021_02"` or `"2025_10"` depending on which release matched
  - `no_uniprot_match`: True if the ENST's reconstructed sequence could not be matched to any UniProt entry

#### Validation

**Coverage validation:**

| Metric | Value |
|--------|-------|
| Total transcripts (ENST) | 63,035 |
| Total variants | 421,312,320 |
| With missing score | 0 |
| Incomplete | 0 |
| Score out of range [0, 1] | 0 |
| Global score range | 0.0006–1.0000 |

**Sequence validation (UniProt 2021_02, all isoforms):**

| Metric | Value |
|--------|-------|
| Total transcripts (ENST) | 63,035 |
| Matched in UniProt | 61,984 (98.3%) |
| — of which canonical | 47,509 |
| — of which non-canonical | 14,475 |
| Not matched | 1,051 |

Note: The sequence validation uses the 2021_02-only reconstructed sequence match. The mapping pipeline uses 2021_02 primary + 2025_10 fallback, achieving 62,482 total matches (61,984 + 498). The 1,051 unmatched in sequence validation includes 498 ENSTs recovered by 2025_10 fallback.

### PrimateAI-3D

#### Import

- **Score fields:** `score_PAI3D`, `percentile_PAI3D`
- **Key:** `[enst, aa_pos, aa_ref, aa_alt]`
- **Directionality:** Higher = more deleterious
- **Input format:** Tab-separated .txt.gz, 12 columns:

  ```
  chr, pos, non_flipped_ref, non_flipped_alt, gene_name,
  change_position_1based, ref_aa, alt_aa, score_PAI3D,
  percentile_PAI3D, refseq, prediction
  ```

  Fields used: `gene_name` (versioned ENST) → `enst` (version stripped); `change_position_1based` → `aa_pos`; `ref_aa` → `aa_ref`; `alt_aa` → `aa_alt`; `score_PAI3D` and `percentile_PAI3D` kept as-is. Genomic fields (`chr`, `pos`, `non_flipped_ref`, `non_flipped_alt`), `refseq`, and `prediction` are dropped.

- **Deduplication:** Multiple genomic SNVs can encode the same amino acid change (e.g. two different single-nucleotide changes in the same codon). Of 63,302,208 unique (enst, aa_pos, aa_ref, aa_alt) tuples, 903 have minor score differences across genomic duplicates (e.g. 0.796 vs 0.797, typically differing by ~0.001). This is expected: PAI3D uses trinucleotide context as a model feature, so different codons encoding the same AA change can produce slightly different scores. Deduplicated by taking the max score per AA substitution (70,667,466 raw rows → 63,302,208 after dedup).
- **Ensembl version:** Versioned ENST IDs are present in the source (e.g. `ENST00000335137.4`), but the specific Ensembl/GENCODE version is not stated in the paper, GitHub, or Illumina documentation. The Illumina Connected Annotations docs note that "some transcript IDs defined in the data file are obsolete, retired, or updated." The version could potentially be determined by cross-referencing versioned ENST IDs against GENCODE releases.
- **Transcript IDs:** `gene_name` column contains versioned ENST IDs; the version suffix is stripped for the `enst` key field.
- **Genome build:** GRCh38 (hg38) in the source file; not retained in the imported HT (keyed at the amino-acid level only).
- **Position:** 1-based amino acid position (`change_position_1based` column).
- **Source:** `gs://gnomad-julia/genetics_gym/resources/PrimateAI-3D.hg38.txt.gz`

#### Method

- **Score type:** Pathogenicity probability, range [0, 1]. Higher scores indicate greater likelihood of pathogenicity. Classification threshold of 0.821 was selected in the paper to equal the expected excess de novo mutations in the DDD cohort. Both `score_PAI3D` and `percentile_PAI3D` (overall genome-wide percentile rank) are imported. The file also includes `per_gene_percentile_PAI3D` (gene-specific percentile) and `prediction` (discrete pathogenic/benign classification), which are not imported.
- **Model:** Semi-supervised 3D convolutional neural network (3D-CNN). Protein structures are voxelized into a 7x7x7 grid at 2 Angstrom resolution, centered on the C-alpha atom of the target residue. Each voxel encodes distance metrics to nearest C-alpha/C-beta atoms, AlphaFold pLDDT confidence scores, and evolutionary amino acid frequency profiles across 592 species. The network uses repeated 3x3x3 valid-padded 3D convolutions producing a 64-dimensional vector mapped to a 20-length output (one per amino acid). Multi-objective training with three loss functions: (1) benign variant discrimination — MSE loss distinguishing 4.5M benign variants from matched controls sampled by trinucleotide mutation rate; (2) 3D fill-in-the-blank — target residue atoms are removed and the network predicts the masked amino acid from surrounding 3D context; (3) language model ranking — per-gene variant ranking using a transformer and a variational autoencoder, averaged.
- **Predecessor:** Successor to the original PrimateAI (Sundaram et al., *Nature Genetics* 2018), which used a 1D deep residual neural network on 51-AA flanking sequences with ~380K variants from 6 primate species. PrimateAI-3D's "3D" refers to the use of voxelized 3D protein structure as input, enabled by AlphaFold.
- **Training data:** 4.5 million unique common missense variants of likely benign consequence. Of these, 4.3 million are from 809 individuals across 233 primate species (703 individuals from 211 species newly sequenced; 106 from 22 species from prior studies including the Great Ape Genome Project). The remainder are common human variants (allele frequency > 0.1%) from gnomAD, TOPMed, and UK Biobank. Primate common variants were shown to be benign in humans ~99% of the time. Controls were randomly selected unobserved variants matched by trinucleotide mutation rate.
- **Protein structures:** AlphaFold DB (June 2021, corresponding to AlphaFold DB v1, UniProt 2021_02) for 19,000+ human proteins. For ~341 proteins lacking AlphaFold coverage, structures were generated via homology modeling using HHpred and Modeller (~13.5% of total). PDB structures are not used directly.
- **MSA source:** Merged from three sources: UCSC Multiz100 (341 vertebrate species), Zoonomia project (mammalian), and UniProt databases (251 additional species with >=75% coverage of human proteins). Total: 592 species in the combined MSA used as voxel features.
- **Coverage:** All possible missense substitutions across 19,000+ genes with available protein structures. ClinVar benchmark: mean AUC = 0.940.

#### Mapping

- **Function:** `map_pai3d` in `genetics_gym/utils/mapping.py`
- **Strategy:** GENCODE v35 translation sequence matching. Since PrimateAI-3D does not score position 1 (start methionine) for most transcripts, reconstructing sequences from scored positions produces incomplete sequences. Instead, full translation sequences from GENCODE v35 (the release matching PAI3D's Ensembl 101 transcript IDs) are matched against UniProt release sequences.
- **UniProt versions:** 2021_02 (primary) + 2025_10 (fallback). 2021_02 matches the AlphaFold DB v1 proteome used for PrimateAI-3D's 3D-CNN input structures. 2025_10 recovers ~181 additional ENSTs. Together they cover every ENST that matches any of our five tested releases.
- **GENCODE v35 coverage:** Of 19,068 PAI3D ENSTs, 18,964 are found in GENCODE v35 translations (104 not found — these may be from Ensembl-only transcripts not in GENCODE, or retired/updated IDs).
- **Mapping results:**
  - Total ENSTs in translations: 18,964
  - Matched 2021_02: 18,758
  - Matched 2025_10: 181
  - Unmatched: 25 (in GENCODE v35 but no UniProt sequence match)
  - Not in GENCODE v35: 104
- **Added fields:**
  - `uniprot_id`: bare UniProt accession matched by sequence (or missing)
  - `uniprot_isoform`: resolved isoform ID (e.g. "Q9P1T7-1")
  - `uniprot_version_matched`: `"2021_02"` or `"2025_10"` depending on which release matched
  - `no_uniprot_match`: True if the ENST's translation sequence could not be matched to any UniProt entry (includes ENSTs not found in GENCODE v35)

##### UniProt version match matrix

Each GENCODE v35 translation sequence (for PAI3D ENSTs) was tested against all five available UniProt releases:

| Match pattern | Count |
|---------------|-------|
| 2021_02,2021_03,2021_04,2022_02,2025_10 | ~18,649 |
| 2022_02,2025_10 | ~101 |
| 2025_10 | ~68 |
| 2021_02,2021_03,2021_04,2022_02 | ~61 |
| 2021_02,2021_03,2021_04 | ~38 |
| 2021_02,2021_03,2021_04,2025_10 | ~9 |
| other patterns | ~13 |
| none | ~25 |

Actual totals: 18,939 matched (18,758 primary + 181 fallback), 25 unmatched (in GENCODE v35 but no UniProt match in any release), plus 104 ENSTs not in GENCODE v35.

#### Validation

**Coverage validation:**

| Metric | Value |
|--------|-------|
| Total transcripts (ENST) | 19,068 |
| Total variants | 63,302,208 |
| With missing score | 0 |
| Incomplete | 19,068 (PAI3D does not cover all 19 substitutions per position) |
| Score out of range [0, 1] | 0 |
| Global score range | 0.0534–0.9988 |
| Global max aa_pos | 8,525 |

**Sequence validation (UniProt 2021_02, all isoforms, reconstructed from scored positions):**

| Metric | Value |
|--------|-------|
| Total transcripts (ENST) | 19,068 |
| Matched in UniProt | 36 (0.19%) |
| — of which canonical | 35 |
| — of which non-canonical | 1 |
| Not matched | 19,032 |

The very low reconstructed-sequence match rate is expected: PrimateAI-3D does not score position 1 (start methionine) for most transcripts, so reconstructed sequences are missing the first residue and rarely match any UniProt entry. This is why `map_pai3d` uses GENCODE v35 translation sequences (which include the full protein) rather than reconstructed sequences.

### gMVP (standalone)

#### Import

- **Score field:** `gmvp_score`
- **Key:** `[enst, aa_pos, aa_ref, aa_alt]`
- **Directionality:** Higher = more deleterious
- **Input format:** Comma-separated .csv.gz (regular gzip, not block gzip — requires `force=True`), 15 columns:

  ```
  chrom,pos,ref,alt,gene_symbol,gene_id,transcript_id,protein_position,ref_aa,alt_aa,ref_codon,alt_codon,context,gMVP,gMVP_rankscore
  ```

  Fields used: `transcript_id` → `enst`; `protein_position` → `aa_pos`; `ref_aa` → `aa_ref`; `alt_aa` → `aa_alt`; `gMVP` → `gmvp_score`. Genomic fields, codon fields, `context`, `gene_symbol`, `gene_id`, and `gMVP_rankscore` are dropped.

- **Deduplication:** Multiple genomic variants can encode the same amino acid change (synonymous codon positions). Confirmed that all duplicate (enst, aa_pos, aa_ref, aa_alt) tuples have identical gMVP scores (65,009,313 unique AA substitutions from 72,616,186 raw rows, 0 score conflicts). Deduplicated with `distinct()` after keying at the AA level.
- **Ensembl version:** Not documented in the paper or data files. The Ensembl transcript IDs are unversioned in the raw file.
- **Genome build:** GRCh38 (hg38) in the source file; not retained in the imported HT (keyed at the amino-acid level only).
- **Position:** 1-based amino acid position (`protein_position` column).
- **Source:** `gs://gnomad-julia/genetics_gym/resources/raw_vsm/gMVP/gMVP.2021-02-28.csv.gz`
- **Original download:** [gMVP pre-computed scores](https://doi.org/10.1038/s41467-022-34025-5) (Supplementary Data)

#### Method

- **gMVP** ([Li et al. 2022](https://doi.org/10.1038/s41467-022-34025-5)): Graph-based Missense Variant Pathogenicity prediction. Extends MVP by incorporating 3D protein structure context via graph neural networks over AlphaFold2-predicted structures. The model uses a graph attention network where each residue is a node with features from evolutionary conservation, protein context, and structural environment. Edges connect residues within a distance threshold in 3D space. Higher scores indicate greater likelihood of pathogenicity.

#### Mapping

No mapping step — gMVP is keyed by Ensembl transcript ID (`enst`), not UniProt accession.

### REVEL

#### Import

- **Score field:** `revel`
- **Key:** `[locus, alleles, aa_ref, aa_alt]`
- **Directionality:** Higher = more deleterious
- **Version:** May 2021 update. Update history: original (2016, 7 columns, hg19 only) → Feb 2020 (added `grch38_pos` via liftOver) → Apr 2021 (quality fix: GRCh38 positions set to missing for ambiguous liftOvers or changed reference alleles) → May 2021 (added `Ensembl_transcriptid` column).
- **Input format:** CSV with GRCh37 and GRCh38 positions

  ```
  chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid
  1,35142,35142,G,A,T,M,0.027,ENST00000417324
  ```

- **Ensembl version:** Scores were originally computed using GENCODE v9 / Ensembl 64 (GRCh37, May 2011), via dbNSFP v2.x which was built on that gene set. The `Ensembl_transcriptid` column was added in the May 2021 update — the specific Ensembl version used to assign these transcript IDs is not documented anywhere (the REVEL website, paper, and Zenodo record are all silent on this). The IDs are unversioned (e.g. `ENST00000417324`), making programmatic verification difficult.
- **Filtering:** Rows where `grch38_pos == "."` are excluded (no valid GRCh38 liftover).
- **Transcript IDs:** The `Ensembl_transcriptid` column is dropped at import — it only enumerates which transcripts share a given amino acid change and is from an undocumented Ensembl version. REVEL is treated as an amino-acid-change-level score keyed by (locus, alleles, aa_ref, aa_alt). 3,931,463 / 77,489,039 (~5.1%) of (locus, alleles) pairs have multiple distinct REVEL scores because different transcripts produce different amino acid changes at the same genomic position. Deduplicated on (locus, alleles, aa_ref, aa_alt); 86 of ~81M groups had slightly different scores for the same AA change (one value kept arbitrarily).
- **Genome build:** GRCh37 (hg19) native; GRCh38 coordinates via liftOver (added Feb 2020). The import pipeline uses `grch38_pos`.
- **Position:** 1-based genomic positions
- **Source:** `gs://missense-scoring/revel_with_transcript_ids`

#### Method

- **Score type:** Proportion of trees in a Random Forest that classified the variant as pathogenic, range [0, 1]. Higher scores indicate greater likelihood of being disease-causing. Example threshold: score > 0.5 yields 75.4% sensitivity and 89.1% specificity. REVEL scores differ across transcripts when a genomic variant produces different amino acid changes in different reading frames (~5.1% of locus/alleles pairs).
- **Model:** Random Forest classifier (R `randomForest` package). 1,000 binary classification trees; 4 features randomly selected as candidates per split. Balanced bootstrap samples with equal numbers (n = 6,182) of disease and neutral variants per sample. Out-of-bag (OOB) error estimation for validation.
- **Component scores (13 tools, 18 individual scores):**
  - *Functional prediction (10 scores from 9 tools):* MutPred (newly computed), FATHMM v2.3, VEST 3.0, PolyPhen-2 HDIV, PolyPhen-2 HVAR, SIFT, PROVEAN v1.1, MutationAssessor, MutationTaster, LRT — sourced from dbNSFP v2.7 (Sep 2014) and v2.9 (Feb 2015), except MutPred which was computed using UniProt canonical sequences (Ensembl canonical otherwise).
  - *Conservation (8 scores from 4 tools):* GERP++ (1), SiPhy (1), phyloP (3: primates, placental mammals, vertebrates), phastCons (3: primates, placental mammals, vertebrates) — all from dbNSFP v2.7.
  - For tools with multi-isoform scores (PolyPhen-2, FATHMM, PROVEAN), the average across all isoforms was used.
- **Training data:** Positive labels: 6,182 missense disease mutations from HGMD v2015.2, added after Aug 1, 2012 (to avoid overlap with component tool training data). Negative labels: 123,706 rare neutral missense variants (allele frequency 0.1%--1%) from ESP, ARIC, and 1000 Genomes. All variants from sources used to train component tools were explicitly excluded to prevent circularity.
- **Coverage:** All possible human missense variants based on GENCODE v9 gene annotations. The model has not been retrained since the original 2016 paper; updates are to the data file format only.

### PolyPhen

#### Import

- **Score field:** `polyphen_score`
- **Additional fields:** `ensg`, `gene_symbol`
- **Key:** `[locus, alleles, enst]`
- **Directionality:** Higher = more deleterious
- **Input format:** Extracted from VEP `transcript_consequences` in the gnomAD context table
- **VEP version:** v105 (Ensembl 105, Dec 2021, GENCODE 39, GRCh38)
- **Ensembl version:** Ensembl 105 / GENCODE 39 (GRCh38)
- **Filtering:** Only ENST transcripts with a defined polyphen_score
- **gnomAD note:** PolyPhen annotations were removed from gnomAD v4.0+ release Hail Tables' VEP struct, but the context table (`grch38_context_vep_annotated.v105.ht`) still contains them.
- **Genome build:** GRCh38
- **Position:** 1-based genomic positions
- **Source:** `gs://gcp-public-data--gnomad/resources/context/grch38_context_vep_annotated.v105.ht`

#### Method

- **Score type:** Naive Bayes posterior probability that a substitution is damaging, range [0, 1]. The score represents P(damaging | features), where features are automatically extracted from sequence alignments and protein structures. The **HumVar** model is the default in Ensembl VEP (both HumDiv and HumVar are precomputed and stored, but HumVar is returned by default).
- **Classification (HumVar thresholds):** `benign` (<= 0.446), `possibly_damaging` (0.446--0.908], `probably_damaging` (> 0.908), `unknown` (insufficient data). Thresholds correspond to 10%/20% false positive rate cutoffs on the HumVar training set. HumDiv thresholds differ: `benign` (< 0.453), `possibly_damaging` (0.453--0.957), `probably_damaging` (>= 0.957) at 5%/10% FPR.
- **Model:** PolyPhen-2 (**Polymorphism Phenotyping v2**), version 2.2.2, release 405c (the version bundled in all Ensembl releases prior to 109; VEP v105 predates the upgrade to v2.2.3 in Ensembl 109). Naive Bayes classifier with 11 features: 8 sequence-based and 3 structure-based.
- **Sequence features (8):** PSIC profile score (wild-type), delta PSIC score (wt - mt, approximating log-likelihood ratio of the substitution), sequence identity to closest homolog with the variant allele, congruency of mutant allele to MSA, CpG context (transition/transversion, CpG retention/creation/removal), alignment depth (number of aligned sequences), delta side-chain volume, Pfam domain annotation. The MSA is built by BLAST against UniRef100, filtered to 30--94% sequence identity with minimum 75-residue alignment length.
- **Structure features (3):** Normalized solvent accessible surface area (from DSSP), change in hydrophobic propensity of accessible surface, normalized crystallographic B-factor (conformational mobility). Applied only when a PDB structure with >= 50% sequence identity is available.
- **Databases (in VEP v105):** UniRef100 release 2013_10; PDB snapshot 2013-11-22; DSSP snapshot 2013-11-22. These are the database versions frozen for PolyPhen-2 v2.2.2 as bundled in Ensembl; they do NOT correspond to the Ensembl 105 release date (Dec 2021).
- **Training data (HumVar):** Positive labels: 13,032 human disease-causing mutations from UniProtKB. Negative labels: 8,946 common human nsSNPs (MAF > 1%) without annotated disease involvement. HumVar is recommended for diagnostics of Mendelian diseases.
- **Training data (HumDiv):** Positive labels: 3,155 damaging alleles with known molecular function effects causing human Mendelian diseases. Negative labels: 6,321 differences between human proteins and closely related mammalian homologs (assumed non-damaging). HumDiv is recommended for evaluating rare alleles in complex phenotypes and natural selection analyses. Performance: 92% TPR at 20% FPR.
- **VEP integration:** Scores are NOT computed on the fly. Ensembl precomputes PolyPhen-2 predictions for every possible single amino acid substitution in the entire Ensembl human proteome, stored as compressed matrices. VEP performs a lookup in this precomputed matrix. Ensembl notes that "results are heavily dependent on sequence conservation estimates derived from protein sequence alignments, and Ensembl releases are not synchronized with updates to the SIFT and PolyPhen web servers, so differences are to be expected."
- **Coverage:** Predictions precomputed for all possible single amino acid substitutions across the Ensembl human proteome. Predictions from at least one tool (SIFT or PolyPhen-2) are available for over 95% of human proteins. Some variants receive "unknown" when there are insufficient sequence homologs.

### SIFT

#### Import

- **Score field:** `sift_score`
- **Additional fields:** `ensg`, `gene_symbol`
- **Key:** `[locus, alleles, enst]`
- **Directionality:** Higher = less deleterious (lower scores predict damaging effect)
- **Input format:** Extracted from VEP `transcript_consequences` in the gnomAD context table (same source as PolyPhen)
- **VEP version:** v105 (Ensembl 105, Dec 2021, GENCODE 39, GRCh38)
- **Ensembl version:** Ensembl 105 / GENCODE 39 (GRCh38)
- **Filtering:** Only ENST transcripts with a defined sift_score
- **gnomAD note:** Like PolyPhen, SIFT annotations were removed from gnomAD v4.0+ release Hail Tables but are retained in the context table.
- **Genome build:** GRCh38
- **Position:** 1-based genomic positions
- **Source:** `gs://gcp-public-data--gnomad/resources/context/grch38_context_vep_annotated.v105.ht`

#### Method

- **Score type:** Normalized probability that the amino acid substitution is tolerated, range [0, 1]. Computed from position-specific amino acid probabilities derived from a multiple sequence alignment, using Dirichlet mixture priors as pseudocounts. The probability of each amino acid at a position is normalized by dividing by the maximum probability (the consensus amino acid), so a score of 1.0 means the substituted amino acid is as probable as the most likely amino acid at that position.
- **Classification (in VEP):** Four categories based on the score and MSA quality: `deleterious` (score < 0.05, median info <= 3.25), `deleterious_low_confidence` (score < 0.05, median info > 3.25), `tolerated` (score >= 0.05, median info <= 3.25), `tolerated_low_confidence` (score >= 0.05, median info > 3.25). The median sequence information content measures MSA diversity; values > 3.25 indicate the alignment may be too shallow for reliable predictions.
- **Model:** SIFT (**Sorting Intolerant From Tolerant**), version 5.2.2 (the version bundled in all Ensembl releases prior to 109; updated to 6.2.1 in Ensembl 109). SIFT is **not trained in a supervised sense** — it is a purely unsupervised, sequence-conservation-based method with no labeled training set. It relies entirely on evolutionary conservation patterns from multiple sequence alignments, Dirichlet mixture priors (Bayesian statistical framework), and BLOSUM62 substitution matrix rankings for diversity weighting.
- **MSA construction:** PSI-BLAST (2 iterations, E-value 0.0001) against UniRef90 to find homologs. Sequences exceeding 90% identity to each other are grouped into consensus sequences. Sequences are progressively added until a target median conservation of 3.0 is reached. Sequences >90% identical to the query are removed before probability calculation to prevent trivially accurate predictions. The alignment is filtered to 30–90% identity range to balance conservation signal.
- **Database (in VEP v105):** UniRef90 release 2014_11. This is frozen for SIFT v5.2.2 as bundled in Ensembl; it does NOT correspond to the Ensembl 105 release date (Dec 2021). When SIFT was updated to 6.2.1 in Ensembl 109, the database was updated to UniRef90 2022_01, and ~4.99% of variants predicted deleterious by v5.2.2 were reclassified as tolerated.
- **Key difference from PolyPhen-2:** SIFT is **sequence-only** — it uses no protein structure information. It is also unsupervised (no labeled training data), while PolyPhen-2 is a supervised classifier. SIFT's directionality is inverted relative to PolyPhen: lower SIFT = more damaging, higher PolyPhen = more damaging.
- **SIFT vs SIFT4G:** VEP v105 uses the original SIFT (v5.2.2), not SIFT4G. SIFT4G (Vaser et al. 2016) replaces PSI-BLAST with GPU-accelerated heuristic Smith-Waterman for ~80x faster homolog search but uses the **identical** core scoring algorithm (Dirichlet mixtures, normalization, 0.05 threshold).
- **VEP integration:** Same mechanism as PolyPhen — scores are precomputed for every possible single amino acid substitution in the Ensembl human proteome and stored as compressed matrices. VEP performs a lookup, not on-the-fly computation. Ensembl precomputes SIFT for 12 species; the gnomAD context table contains human predictions.
- **Coverage:** Predictions precomputed for all possible single amino acid substitutions across the Ensembl human proteome. SIFT may fail when no homologs are found in UniRef90 or when alignment diversity is insufficient. Predictions from at least one tool (SIFT or PolyPhen-2) are available for over 95% of human proteins.

### MPC

#### Import

- **Score field:** `mpc`
- **Key:** `[locus, alleles, enst]` — **transcript-level** (one row per variant × transcript)
- **Directionality:** Higher = more deleterious
- **Input format:** Pre-existing Hail Table; read with `hl.read_table`. `parse_mpc` renames the `transcript` field → `enst` for consistency with other scores. Native HT schema: `locus (GRCh38), alleles, transcript (str), mpc (float64)`.
- **gnomAD version:** gnomAD v4.1.1; computed for the Regional Missense Constraint (RMC) 2026 paper
- **Ensembl version:** gnomAD v4.1.1 annotation pipeline (VEP v105 / Ensembl 105 / GENCODE 39; consistent with gnomAD v4.x)
- **Genome build:** GRCh38 (native; no liftover)
- **Source:** `gs://gcp-public-data--gnomad/papers/2026-rmc/gnomad_v4.1.1_mpc.ht`
- **Previous source (v2.1.1 rebuild, liftover):** `gs://asc-v17/mpc_gnomad_2.1.1/mpc_grch38_deduped_with_outliers_2024-04-30.ht`

#### Method

- **Score type:** Composite deleteriousness metric, range 0–5. Computed as `-log10(n_less / gnomad_var_count)`, where `n_less` is the count of common gnomAD variants (AF > 0.1%) with logistic regression fitted scores lower than the variant of interest. Higher values indicate the variant is more extreme relative to common (presumably benign) variation. Thresholds: MPC >= 2 shows 5.79x enrichment in neurodevelopmental disorder cases vs. controls; 72% of de novo missense variants in controls have MPC < 1.
- **Model:** Logistic regression with the formula: `pop_v_path ~ oe + misbad + oe:misbad + polyphen + oe:polyphen`. Three main features plus two interaction terms:
  1. **O/E (oe):** Regional observed/expected missense variant ratio (gamma, γ). The fraction of expected rare missense variation actually observed in a sub-genic region. γ ≤ 0.6 = constrained; γ > 0.8 = unconstrained. Capped at 1.0. Expected counts modeled from sequence context, mutation rates (`mu_snp`), and human-macaque divergence, regressed on rare synonymous variants. ~15% of genes show evidence of regional variability in missense constraint.
  2. **Missense badness (misbad):** Measures the increased deleteriousness of a specific amino acid substitution in constrained regions. Computed by tabulating all possible single-nucleotide amino acid substitutions, calculating the rate of observed substitutions (MAF < 0.1%) in constrained vs. unconstrained regions, then normalizing fold-differences with synonymous changes as floor (= 0) and nonsense as ceiling (= 1). Correlates with BLOSUM (r = -0.64) and Grantham (r = 0.52).
  3. **PolyPhen-2 (polyphen):** PolyPhen-2 predicted probability score. The specific model (HumDiv vs. HumVar) is not explicitly stated in the paper or code; likely PolyPhen-2 HumDiv given the ExAC/gnomAD VEP pipeline default.
  - BLOSUM and Grantham scores were tested but did not significantly improve the model and are excluded.
- **Training labels:** Positive (pathogenic): 402 ClinVar pathogenic/likely pathogenic missense variants in severe haploinsufficient genes (ClinVar July 9, 2015 release, for original ExAC version). Negative (benign): 82,932 common missense variants (MAF > 1%) from ExAC/gnomAD.
- **Regional breakpoint algorithm:** Exon-based segmentation with amino acid-level refinement. A likelihood ratio test (Poisson model) identifies breakpoints where chi-squared ≥ 10.8 (p < ~0.001) for single breaks, ≥ 13.8 for multiple breaks. Boundaries are refined by testing all amino acid boundaries halfway through bordering exons. Minimum of 16 expected missense variants per section (`MIN_EXP_MIS`). Constrained regions (γ ≤ 0.6) contain 89% of ClinVar pathogenic missense variants despite representing only 14% of coding sequence.
- **Coverage:** All possible missense variants in canonical transcripts. Original ExAC version: 17,915 canonical transcripts. The gnomAD v2.1.1 rebuild covers a comparable set.
- **Version history:** Originally computed on ExAC (60,706 exomes, GRCh37, GENCODE v19/Ensembl 75, VEP v81). The GitHub repo (`broadinstitute/regional_missense_constraint`) has been updated to support gnomAD v2.1.1 and v4.1, with GRCh38 support. We now use the gnomAD **v4.1.1** file (`gnomad_v4.1.1_mpc.ht`) from the 2026 RMC paper (`gs://gcp-public-data--gnomad/papers/2026-rmc/`). This is transcript-level (keyed by locus, alleles, transcript), GRCh38 native. The previous file (`mpc_grch38_deduped_with_outliers_2024-04-30.ht`) was a gnomAD v2.1.1 rebuild lifted from GRCh37, variant-level only.
- **Publication status:** Samocha et al. 2017 remains a bioRxiv preprint only (doi:10.1101/148353). It has not been formally published in a peer-reviewed journal as of March 2026, though it is widely cited (>500 citations). The gnomAD constraint methodology it underlies has been further developed in subsequent gnomAD papers.
- **Relationship to gnomAD constraint:** MPC builds on the same observed/expected framework used for gnomAD's gene-level constraint metrics (pLI, LOEUF/oe_mis), but adds sub-genic regional resolution, amino acid substitution identity (missense badness), and PolyPhen-2 prediction. Gene-level pLI/LOEUF measures overall intolerance; MPC provides variant-level deleteriousness within constrained regions.

---

## Scores Keyed by Genomic Coordinates Only

### CADD

#### Import

- **Score field:** `cadd_score`
- **Key:** `[locus, alleles]`
- **Directionality:** Higher = more deleterious
- **Version:** CADD GRCh38-v1.7 (January 2024). Key additions over v1.6: ESM-1v protein language model, RegSeq regulatory CNN, Zoonomia 241-mammal conservation, Roulette mutability scores, APARENT2 polyadenylation, Ensembl v95 → v110 (GENCODE 44).
- **Input format:** Tab-separated with `##` comment header, 6 columns (`#Chrom`, `Pos`, `Ref`, `Alt`, `RawScore`, `PHRED`). No transcript or gene information in the source file.

  ```
  ##CADD GRCh38-v1.7 ...
  #Chrom  Pos    Ref  Alt  RawScore  PHRED
  1       10001  T    A    0.767991  7.993
  ```

- **Score used:** `RawScore` (renamed to `cadd_score`). Rows with undefined scores are filtered out.
- **Row count:** 8,812,917,339 rows (all possible SNVs across the human reference genome). Each `(locus, alleles)` pair is unique — one score per variant, no duplicates.
- **Ensembl/VEP version:** Ensembl v110 (July 2023). History: v1.0 used Ensembl v68; v1.5/v1.6 used v95; v1.7 uses v110. v1.7 may be the last version to support GRCh37.
- **Genome build:** GRCh38 (also available for GRCh37; GRCh38 covers ~79M more bases)
- **Source:** `gs://genetics-gym-not-public/Trisha/whole_genome_SNVs.tsv.gz`
- **CDS transcript annotation:** Each variant is annotated with `cds_transcripts`: an array of GENCODE v44 transcripts whose CDS exons overlap that locus (`enst`, `ensg`, `gene_symbol`). Built from `gs://gnomad-julia/genetics_gym/resources/gencode.v44.annotation.gtf.gz` via `build_gencode_cds_overlap_ht()`. The annotation table covers 35,853,740 unique CDS loci. Variants outside any CDS exon have `cds_transcripts = missing`.
- **Validation:** None needed — each `(locus, alleles)` is unique in the source, so annotation is a simple locus-level join with no deduplication concerns.

#### Method

- **Score type:** Raw C-score — direct output of the logistic regression model, representing the likelihood of a variant being simulated (deleterious proxy) vs. observed (neutral proxy). Higher values = more deleterious. No bounded range. The PHRED-scaled score (not used here) ranks against all ~9 billion possible SNVs: a PHRED of 10 = top 10% most deleterious, 20 = top 1%, 30 = top 0.1%.
- **Model:** L2-regularized logistic regression (scikit-learn), trained on 10 independent models with different random samples of simulated variants; final score is the average (all pairwise correlations >0.99). Originally SVM (v1.0), switched to logistic regression in v1.1+. Not a neural network or gradient boosting model at its core, though it integrates deep learning model outputs (ESM-1v, SpliceAI, MMSplice, RegSeq CNN) as input features.
- **Training paradigm:** Contrasts ~14.7M human-lineage derived fixed variants (proxy-neutral, from EPO 6-primate alignments, derived allele frequency ≥95%) against ~14.7M simulated de novo mutations (proxy-deleterious, generated via GTR-based model with CpG-specific asymmetric rates, locally estimated at 1 Mb scale). ClinVar and HGMD are NOT used in training — only for benchmarking/validation. The name "Depletion" refers to the observation that deleterious variant classes (e.g., nonsense ~20-fold, missense ~2-fold) are depleted in observed vs. simulated sets.
- **Annotations/features (v1.7):** ~120 distinct annotation tracks expanding to ~1,100 model features through categorical one-hot encoding and consequence interaction terms. Major categories:
  - *Conservation:* PhyloP and PhastCons (primate/mammalian/vertebrate), GERP++, background selection score, Zoonomia 241-mammal phyloP/phastCons/UCE/RoCC (NEW in v1.7)
  - *VEP-derived:* Consequence type (16 categories), gene/transcript info, cDNA/CDS/protein positions, domain annotations, splice distances, amino acid properties (Grantham), PolyPhen-2, SIFT
  - *Protein language model:* ESM-1v scores for missense, inframe indels, frameshift (NEW in v1.7)
  - *Splice prediction:* SpliceAI (4 scores), MMSplice (4 scores), dbscSNV (2 scores)
  - *Regulatory/epigenomic:* ChromHMM states (127-cell and 48-cell models), ENCODE histone marks (H3K27Ac, H3K4Me1, H3K4Me3), DNase, open chromatin, expression
  - *Regulatory CNN:* RegSeq custom CNN trained on DNase-seq from 7 ENCODE cell lines (NEW in v1.7)
  - *TF binding:* Overlapping motifs, ChIP-seq peaks, ReMap TF/cell line overlaps
  - *Mutability:* Roulette mutation rate, extended sequence context, methylation (NEW in v1.7)
  - *miRNA/UTR:* mirSVR, TargetScan, APARENT2 polyadenylation (NEW in v1.7)
  - *Sequence context:* GC/CpG content, nucleotide combination, transversion indicator
  - *Variant density:* SNV frequency in 100/1000/10000 bp windows
- **Transcript handling:** Not transcript-specific. Uses VEP with `--per_gene` to return one representative transcript per gene. Multiple annotation lines per variant are possible if the variant overlaps multiple genes. Pre-computed whole-genome scores provide a single score per position per allele.
- **Coverage:** Pre-scored for all ~8.6–9 billion possible SNVs across the human reference genome (3 alt alleles × ~3 billion positions). Indels up to 50 bp supported but not exhaustively pre-scored (gnomAD v4.0 indels available as pre-scored sets). Whole-genome SNV file: ~81 GB (GRCh38 v1.7).
- **Missing value handling:** Missing annotations imputed to genome-wide averages or zero; Boolean "undefined" indicator variables signal when values are absent (e.g., SIFT/PolyPhen only defined for coding variants).

### dbNSFP4 variant-level (PrimateAI, M-CAP)

#### Import

- **Score fields:** `primateai_score`, `mcap_score`
- **Additional fields:** `PrimateAI_pred` (`D`/`T`), `mcap_pred` (`D`/`T`)
- **Key:** `[locus, alleles]`
- **Directionality:** Higher = more deleterious (both scores)
- **Input format:** dbNSFP 4.4a combined Hail Table. Both scores are variant-level (single float per variant, not per-transcript).

  ```
  #chr  pos(1-based)  ref  alt  ...  PrimateAI_score  PrimateAI_pred  M-CAP_score  M-CAP_pred
  1     65565         A    C    ...  0.842            D               0.034        T
  ```

- **Genome build:** GRCh38 (native coordinates in dbNSFP `#chr` / `pos(1-based)` columns)
- **Source:** `gs://gnomad-julia/genetics_gym/resources/raw_vsm/dbNSFP4/dbNSFP_combined.ht`

#### Method

- **PrimateAI** ([Sundaram et al. 2018](https://doi.org/10.1038/s41588-018-0167-z)): Deep residual neural network trained on common variants in non-human primate species. Variants common in primates are presumed benign. This is the original PrimateAI, distinct from PrimateAI-3D (Gao et al. 2023) which is imported separately as `pai3d`.
- **M-CAP** ([Jagadeesh et al. 2016](https://doi.org/10.1038/ng.3703)): Mendelian Clinically Applicable Pathogenicity score. Gradient boosting tree ensemble combining 9 existing pathogenicity scores (SIFT, PolyPhen-2, CADD, etc.) with conservation and allele frequency features. Recommended threshold: 0.025 (controls FPR at ≤5%).

### dbNSFP4 transcript-level (MVP, gMVP)

#### Import

- **Score fields:** `mvp_score`, `gmvp_score`
- **Key:** `[locus, alleles, enst]`
- **Directionality:** Higher = more deleterious (both scores)
- **Ensembl version:** GENCODE v29 / Ensembl 94 (from dbNSFP 4.4a)
- **Input format:** dbNSFP 4.4a combined Hail Table. Both scores are semicolon-delimited (one value per `Ensembl_transcriptid` entry). During import, transcript and score arrays are paired, exploded to one row per transcript, and converted to float64.

  ```
  #chr  pos(1-based)  ref  alt  ...  MVP_score      gMVP_score     Ensembl_transcriptid
  1     65565         A    C    ...  0.123;0.456    0.789;0.321    ENST00000641515;ENST00000123456
  ```

- **Genome build:** GRCh38 (native coordinates in dbNSFP `#chr` / `pos(1-based)` columns)
- **Source:** `gs://gnomad-julia/genetics_gym/resources/raw_vsm/dbNSFP4/dbNSFP_combined.ht`

#### Method

- **MVP** ([Qi et al. 2021](https://doi.org/10.1093/nar/gkaa1113)): Missense Variant Pathogenicity prediction. Deep residual network combining evolutionary conservation, protein context, and gene constraint features. Transcript-level predictions.
- **gMVP** ([Li et al. 2022](https://doi.org/10.1038/s41467-022-34025-5)): Graph-based extension of MVP incorporating 3D protein structure via graph neural networks over AlphaFold2-predicted structures. Transcript-level predictions.

### GPN-MSA

#### Import

- **Score field:** `gpn_msa_score`
- **Key:** `[locus, alleles]`
- **Directionality:** Higher = less deleterious. The score is `log P(alt | context, MSA) - log P(ref | context, MSA)`, so more negative values mean the alternate allele is less likely than the reference, indicating a damaging substitution. **Note:** `constants.py` currently has `HIGHER_IS_LESS_DELETERIOUS = False` for `gpn_msa`, matching `genetics_gym_cleaned`. However, based on the paper and score definition (LLR where more negative = more deleterious), the correct value should be `True`. The original `genetics-gym-final` had `True`, which was correct. This discrepancy is flagged in a comment in `constants.py`.
- **Input format:** Tab-separated, no header

  ```
  1    10065    C    A    -0.39
  1    10065    C    G    -2.76
  ```

- **Column mapping:** f0=chrom, f1=pos, f2=ref, f3=alt, f4=score
- **Ensembl version:** Ensembl Release 109 / GENCODE 43 (for the human reference genome sequence only, not gene annotations). GPN-MSA does not use gene annotations; it is a purely genomic/sequence-based model.
- **Genome build:** GRCh38
- **Source:** `gs://missense-scoring/GPN-MSA/scores.tsv.bgz`

#### Method

- **Score type:** Log-likelihood ratio (LLR) of alternate vs. reference allele. Computed by masking the variant position in the input sequence, predicting nucleotide probabilities conditioned on surrounding context AND aligned species sequences, then taking `log P(alt) - log P(ref)`. Scores are averaged across forward and reverse complement strands. No bounded range; practically most scores are negative (reference allele is typically most likely). Synonymous variants center around -3 (alternate ~20x less likely than reference). A suggested hard threshold for deleteriousness is around -7.
- **Model:** GPNRoFormer — a Transformer based on RoFormer (Rotary Position Embeddings), ~86 million parameters. Architecture: 12 hidden layers, 12 attention heads, hidden size 768, intermediate size 3072. Context window of 128 bp. Vocabulary of 6 tokens (A, C, G, T, mask, gap/padding). Successor to the original GPN (Benegas et al. 2023 PNAS), which used a convolutional architecture (ByteNet) on unaligned Arabidopsis sequences.
- **Input representation:** At each position, the model receives: (a) the human nucleotide token, and (b) a concatenated one-hot encoding of nucleotides from 89 non-human vertebrate species at that aligned position (89 species × 5 states [A, C, G, T, gap] = 445 auxiliary features). The 10 closest primate species (chimpanzee to squirrel monkey) are removed from the 100-way alignment to prevent trivially easy predictions.
- **Training:** Self-supervised masked language modeling (MLM) on the human genome — entirely unsupervised with NO labeled data. ClinVar, COSMIC, gnomAD, and other variant databases are NOT used during training. 15% of positions are masked; the model predicts masked human nucleotides conditioned on surrounding context and aligned species. Loss is weighted cross-entropy that downweights repetitive elements and upweights conserved elements (using phyloP and phastCons scores). In non-conserved regions, data augmentation randomly replaces the reference nucleotide (probability q=0.5) to guide neutral scoring. Training data: top 5% most conserved 128 bp windows (by 75th percentile phastCons score) plus random 0.1% of remaining windows. Trained on 4 NVIDIA A100 GPUs for ~30,000 iterations (~3.5–4.75 hours). Held-out: chr21 (validation), chr22 (test).
- **MSA:** UCSC Multiz 100-way vertebrate alignment on hg38. 89 non-human species used (10 closest primates removed). Human reference sequence replaced with Ensembl Release 107 (`Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz`). HuggingFace MSA dataset: `songlab/multiz100way` (89.zarr, ~34 GB compressed).
- **Coverage:** All ~9 billion possible single nucleotide variants genome-wide — both coding and non-coding regions. This is a DNA-level model with no protein annotations. Inference speed: ~5–25 million variants/hour on 4 A100 GPUs.
- **Limitations:** May miss human/primate-specific functional sites due to removal of 10 closest primates. Scores systematically favor the most frequent MSA allele. Does not explicitly model phylogenetic relationships between species. Performance on splice-region variants lags behind CADD. Deprecated in favor of GPN-Star (newer model from the same group).

---

## Scores Keyed by Locus Only

### phyloP

#### Import

- **Score field:** `phylop`
- **Key:** `[locus]`
- **Directionality:** Higher = more deleterious (higher conservation = mutation more likely damaging). Note: this is a per-position conservation score, not a per-allele pathogenicity prediction. Positive scores indicate evolutionary conservation (constrained sites where mutations are likely damaging); negative scores indicate acceleration (faster-than-neutral evolution).
- **Input format:** Pre-existing Hail Table from gnomAD v4.0 in-silico predictors; read directly with `hl.read_table` (no parse function)
- **gnomAD version:** v4.0 (the phyloP score is distributed as part of gnomAD's in-silico predictor annotations)
- **Genome build:** GRCh38 (Zoonomia uses GRCh38/hg38 as the human reference)
- **Source:** `gs://gnomad/v4.0/annotations/in_silico_predictors/gnomad.v4.0.phylop.grch38.ht`

#### Method

- **Score type:** Per-position conservation score (not allele-specific). Keyed by `locus` only — every variant at the same genomic position receives the same phyloP score regardless of the alternative allele.
- **Method:** phyloP (phylogenetic p-values) uses a likelihood ratio test (LRT) to compare a neutral model against an alternative model at each nucleotide position, then reports −log₁₀(p-value) with sign: positive for conservation (slower-than-neutral substitution rate), negative for acceleration (faster-than-neutral). The implementation uses CONACC mode, which tests for both conservation and acceleration in a single two-sided test.
- **Alignment:** Zoonomia 241-way mammalian Progressive Cactus alignment. This is a reference-free whole-genome alignment of 241 placental mammal species produced by the Zoonomia Consortium. The Cactus aligner constructs an alignment graph rather than a traditional reference-based MSA, enabling more accurate representation of structural rearrangements. Note: this is NOT the UCSC 100-way vertebrate phyloP (phyloP100way) — it is the newer, mammal-specific 241-way alignment.
- **Software:** PHAST v1.5 (Phylogenetic Analysis with Space/Time models). The neutral substitution model is REV (general time-reversible), fitted on ancestral repeats (assumed to be neutrally evolving) from each species.
- **Score range:** −20 to 9.28. The score is capped by the significance floor of the LRT. Highly conserved positions cluster near the upper bound; accelerated positions have negative scores.
- **Coverage:** The Zoonomia alignment covers the vast majority of the human genome. Christmas et al. 2023 identified ~101 million bases as significantly constrained at FDR < 5%, representing ~3.3% of the genome. The gnomAD v4.0 Hail Table provides pre-computed scores for all positions covered by the alignment.
- **Note on interpretation for missense variants:** phyloP measures evolutionary conservation at the DNA level, not protein-level variant effects. A high phyloP score at a codon position indicates the site is conserved across 241 mammals, suggesting functional importance — but it does not distinguish between different amino acid substitutions at that position. For missense variant prioritization, phyloP is complementary to protein-level scores (e.g., ESM1b, AlphaMissense) that capture substitution-specific effects.

---

## Score Directionality Quick Reference

| Score | Field(s) | Higher = Less Deleterious? |
|---|---|---|
| ESM1b | `esm1b` | Yes |
| MisFit | `MisFit_D`, `MisFit_S` | No |
| popEVE | `popEVE` | Yes |
| popEVE | `EVE` | No |
| popEVE | `ESM_1v` | Yes |
| RaSP | `rasp_score` | No |
| ProteinMPNN | `proteinmpnn_llr` | Yes |
| CPT | `cpt1_score` | No |
| AlphaMissense | `AM_score` | No |
| PrimateAI-3D | `score_PAI3D` | No |
| gMVP (standalone) | `gmvp_score` | No |
| REVEL | `revel` | No |
| PolyPhen | `polyphen_score` | No |
| SIFT | `sift_score` | Yes |
| CADD | `cadd_score` | No |
| GPN-MSA | `gpn_msa_score` | Yes (but `constants.py` currently has `False` — see GPN-MSA section for details) |
| MPC | `mpc` | No |
| phyloP | `phylop` | No (per-position conservation; positive = conserved = likely damaging; not allele-specific) |

---

## UniProt Isoform Mapping Tables

Built by `data_preprocessing/create_linkers.py --build-uniprot-map`. Each release produces a sprot HT and a trembl HT. All are written to `gs://gnomad-julia/genetics_gym/resources/uniprot/`. Rows without a sequence (e.g. single-isoform entries missing isoform FASTA data) are filtered out, and cross-reference duplicate rows (where `id.split("-")[0] != uniprot_id`) are removed.

| Release | sprot | trembl | union | sprot canonical | sprot non-canonical | trembl canonical | union canonical | in AF v2 | in AF v4 |
|---------|-------|--------|-------|-----------------|---------------------|------------------|-----------------|----------|----------|
| 2021_02 | 42,380 | 175,811 | 218,191 | 20,395 | 21,985 | 175,811 | 196,206 | 20,504 | 20,504 |
| 2021_03 | 42,366 | 181,869 | 224,235 | 20,386 | 21,980 | 181,869 | 202,255 | 20,491 | 20,491 |
| 2021_04 | 42,351 | 183,431 | 225,782 | 20,375 | 21,976 | 183,431 | 203,806 | 20,469 | 20,469 |
| 2022_01 | 42,362 | 183,904 | 226,266 | 20,376 | 21,986 | 183,904 | 204,280 | 20,454 | 20,454 |
| 2022_02 | 42,378 | 184,615 | 226,993 | 20,386 | 21,992 | 184,615 | 205,001 | 20,450 | 20,450 |
| 2025_10 | 42,532 | 184,808 | 227,340 | 20,420 | 22,112 | 184,808 | 205,228 | 20,385 | 20,385 |

Notes:
- TrEMBL rows are all canonical (one entry per protein, no isoform annotations).
- "in AF v2" / "in AF v4" = union canonical proteins also present in the AlphaFold DB v2/v4 human proteome ID lists. The AF v2 and v4 counts are identical, suggesting the same human proteome ID set.
- Swiss-Prot has ~20,400 canonical + ~22,000 non-canonical isoforms across releases.

#### Duplicate ID filtering

Cross-reference duplicate rows occur when the same isoform sequence is shared across multiple `uniprot_id` accessions (merged/demerged entries, readthrough proteins, gene fusions). These are filtered by `ht.id.split("-")[0] == ht.uniprot_id`, which keeps exactly one row per isoform ID. Examples of duplicates (from 2021_04 sprot, pre-filter):

| Isoform ID | Copies | UniProt accessions | Entry names |
|------------|--------|--------------------|-------------|
| `P0CAP1-11` | 3 | Q6EEV4, P0CAP2, P0CAP1 | GL1AD_HUMAN, GRL1A_HUMAN, MYZAP_HUMAN |
| `P63092-2` | 3 | P63092, O95467, Q5JWF2 | GNAS2_HUMAN, GNAS3_HUMAN, GNAS1_HUMAN |
| `G9CGD6-2` | 3 | G9CGD6, Q6P9H4, Q8WWN9 | CNIPF_HUMAN, CNKR3_HUMAN, ICEF1_HUMAN |
| `Q5R372-2` through `-9` | 2 each | Q5R372 + O95278 | SH3R2_HUMAN + SH3R1_HUMAN |
| `P39880-2` through `-6`, `-9` | 2 each | P39880 + P42167 | CUX1_HUMAN + CUX2_HUMAN |

In 2021_04 sprot: 102 IDs appeared in multiple rows (10 with 3 copies, 92 with 2 copies = 112 extra rows). After filtering: 42,463 → 42,351 rows.

---

## References

1. **ESM1b:** Brandes N, Goldman G, Wang CH, Ye CJ, Ntranos V. Genome-wide prediction of disease variant effects with a deep protein language model. *Nature Genetics* 55, 1512--1522 (2023). [doi:10.1038/s41588-023-01465-0](https://doi.org/10.1038/s41588-023-01465-0)
2. **MisFit:** Zhao Y, Lan T, Zhong G, Hagen J, Pan H, Chung WK, Shen Y. A probabilistic graphical model for estimating selection coefficients of nonsynonymous variants from human population sequence data. *Nature Communications* 16, 4670 (2025). [doi:10.1038/s41467-025-59937-2](https://doi.org/10.1038/s41467-025-59937-2)
3. **RaSP:** Blaabjerg LM, Kassem MM, Good LL, Jonsson N, Cagiada M, Johansson KE, Lindorff-Larsen K, et al. Rapid protein stability prediction using deep learning representations. *eLife* 12:e82593 (2023). [doi:10.7554/eLife.82593](https://doi.org/10.7554/eLife.82593)
4. **ProteinMPNN:** Dauparas J, Anishchenko I, Bennett N, Baek M, et al. Robust deep learning-based protein sequence design using ProteinMPNN. *Science* 378, 49--56 (2022). [doi:10.1126/science.add2187](https://doi.org/10.1126/science.add2187)
5. **CPT:** Jagota M, Ye C, Albors C, Rastogi R, Koehl A, Ioannidis N, Song YS. Cross-protein transfer learning substantially improves disease variant prediction. *Genome Biology* 24, 182 (2023). [doi:10.1186/s13059-023-03024-6](https://doi.org/10.1186/s13059-023-03024-6)
6. **popEVE:** Frazer J, Notin P, Dias M, Gomez A, Min JK, Brock K, Gal Y, Marks DS. Proteome-wide model for human disease genetics. *Nature Genetics* (2025). [doi:10.1038/s41588-025-02400-1](https://doi.org/10.1038/s41588-025-02400-1)
7. **AlphaMissense:** Cheng J, Novati G, Pan J, Bycroft C, Zemgulyte A, et al. Accurate proteome-wide missense variant effect prediction with AlphaMissense. *Science* 381, eadg7492 (2023). [doi:10.1126/science.adg7492](https://doi.org/10.1126/science.adg7492)
8. **PrimateAI-3D:** Gao H, Hamp T, Ede J, Schraiber JG, McRae J, Singer-Berk M, et al. The landscape of tolerated genetic variation in humans and primates. *Science* 380, eabn8197 (2023). [doi:10.1126/science.abn8197](https://doi.org/10.1126/science.abn8197)
9. **REVEL:** Ioannidis NM, Rothstein JH, Pejaver V, Middha S, McDonnell SK, Baheti S, et al. REVEL: An ensemble method for predicting the pathogenicity of rare missense variants. *American Journal of Human Genetics* 99(4), 877--885 (2016). [doi:10.1016/j.ajhg.2016.08.016](https://doi.org/10.1016/j.ajhg.2016.08.016)
10. **PolyPhen-2:** Adzhubei IA, Schmidt S, Peshkin L, Ramensky VE, Gerasimova A, Bork P, Kondrashov AS, Sunyaev SR. A method and server for predicting damaging missense mutations. *Nature Methods* 7, 248--249 (2010). [doi:10.1038/nmeth0410-248](https://doi.org/10.1038/nmeth0410-248). See also: Adzhubei I, Jordan DM, Sunyaev SR. Predicting functional effect of human missense mutations using PolyPhen-2. *Current Protocols in Human Genetics* Ch. 7, Unit 7.20 (2013). [doi:10.1002/0471142905.hg0720s76](https://doi.org/10.1002/0471142905.hg0720s76)
11. **SIFT:** Ng PC, Henikoff S. SIFT: Predicting amino acid changes that affect protein function. *Nucleic Acids Research* 31(13), 3812--3814 (2003). [doi:10.1093/nar/gkg509](https://doi.org/10.1093/nar/gkg509). See also: Kumar P, Henikoff S, Ng PC. Predicting the effects of coding non-synonymous variants on protein function using the SIFT algorithm. *Nature Protocols* 4, 1073--1081 (2009). [doi:10.1038/nprot.2009.86](https://doi.org/10.1038/nprot.2009.86)
12. **CADD:** Kircher M, Witten DM, Jain P, O'Roak BJ, Cooper GM, Shendure J. A general framework for estimating the relative pathogenicity of human genetic variants. *Nature Genetics* 46, 310--315 (2014). [doi:10.1038/ng.2892](https://doi.org/10.1038/ng.2892). See also: Rentzsch P, Witten D, Cooper GM, Shendure J, Kircher M. CADD: predicting the deleteriousness of variants throughout the human genome. *Nucleic Acids Research* 47(D1), D886--D894 (2019). [doi:10.1093/nar/gky1016](https://doi.org/10.1093/nar/gky1016); Rentzsch P, Schubach M, Shendure J, Kircher M. CADD-Splice — improving genome-wide variant effect prediction using deep learning-derived splice scores. *Genome Medicine* 13, 31 (2021). [doi:10.1186/s13073-021-00835-9](https://doi.org/10.1186/s13073-021-00835-9); Schubach M, Maass T, Nazaretyan L, Roner S, Kircher M. CADD v1.7: using protein language models, regulatory CNNs and other nucleotide-level scores to improve genome-wide variant predictions. *Nucleic Acids Research* 52(D1), D1143--D1154 (2024). [doi:10.1093/nar/gkad989](https://doi.org/10.1093/nar/gkad989)
13. **GPN-MSA:** Benegas G, Albors C, Aw AJ, Ye C, Song YS. A DNA language model based on multispecies alignment predicts the effects of genome-wide variants. *Nature Biotechnology* 43(12), 1960--1965 (2025). [doi:10.1038/s41587-024-02511-w](https://doi.org/10.1038/s41587-024-02511-w). See also (original GPN): Benegas G, Batra SS, Song YS. DNA language models are powerful predictors of genome-wide variant effects. *PNAS* 120(44), e2311219120 (2023). [doi:10.1073/pnas.2311219120](https://doi.org/10.1073/pnas.2311219120)
14. **MPC:** Samocha KE, Kosmicki JA, Karczewski KJ, O'Donnell-Luria AH, Pierce-Hoffman E, MacArthur DG, Neale BM, Daly MJ. Regional missense constraint improves variant deleteriousness prediction. *bioRxiv* (2017; not peer-reviewed as of March 2026). [doi:10.1101/148353](https://doi.org/10.1101/148353)
15. **phyloP:** Pollard KS, Hubisz MJ, Rosenbloom KR, Siepel A. Detection of nonneutral substitution rates on mammalian phylogenies. *Genome Research* 20, 110--121 (2010). [doi:10.1101/gr.097857.109](https://doi.org/10.1101/gr.097857.109). See also (Zoonomia alignment): Zoonomia Consortium. A comparative genomics multitool for scientific discovery and conservation. *Nature* 587, 240--245 (2020). [doi:10.1038/s41586-020-2876-6](https://doi.org/10.1038/s41586-020-2876-6); Christmas MJ, Kaplow IM, Genereux DP, et al. Evolutionary constraint and innovation across hundreds of placental mammals. *Science* 380(6643), eabn3943 (2023). [doi:10.1126/science.abn3943](https://doi.org/10.1126/science.abn3943)

---

## Missing Score Reasons

The `missing_reasons` struct on the combined output has one field per score.
Each field is **missing** (`NA`) when the score is present, an **empty set** (`{}`)
when the score is missing with no identified reason, or a **set of strings**
explaining why the score is absent.

### UniProt mapping reasons (protein-keyed scores only)

These apply to scores joined via UniProt ID (AlphaMissense, ESM1b, MisFit,
RaSP, ProteinMPNN, CPT, popEVE, PAI3D, gMVP).

| Reason | Description |
|--------|-------------|
| `no_uniprot_match` | The transcript's CDS protein sequence was not found in any UniProt release. No UniProt ID could be resolved. |
| `protein_not_in_uniprot_at_score_release` | The protein exists in later UniProt releases but was not present in the release the score used (e.g., 2021_02 for AlphaMissense). The protein was added to UniProt after the score was built. |
| `gencode_version_sequence_change` | The transcript's protein sequence changed between an older GENCODE version (where it matched the score's UniProt release) and v39 (where it no longer matches). The score was built on the older sequence. |
| `trembl_in_score_release` | The protein is TrEMBL-only (unreviewed) in the score's UniProt release, but has SwissProt entries in at least one other release. Indicates a sprot/trembl status change across releases. |
| `all_trembl_and_only_sprot_scored` | The protein is in TrEMBL (unreviewed) across all UniProt releases and was never in SwissProt. Most scores only cover SwissProt (reviewed) proteins. |
| `only_canonical_isoform_scored` | The best UniProt match for this transcript is a non-canonical isoform (e.g., Q96HA4-4), but the canonical isoform of the same gene (e.g., Q96HA4-1) IS in the score. The score covers the canonical protein but not this isoform. |
| `uniprot_isoform_not_scored` | The best match is a non-canonical isoform; other non-canonical isoforms of this gene are scored, but not this one. |
| `gene_not_scored` | The best match is a non-canonical isoform and no isoforms of this gene appear in the score at all. |
| `uniprot_id_conflict` | Multiple distinct UniProt IDs share the same protein sequence for this transcript (e.g., a SwissProt entry and a TrEMBL entry, or entries from different genes). The resolved best match is canonical and reviewed, but the score has no row for it. |

### AlphaFold2 dependency reason

Applies to: AlphaMissense, RaSP, ProteinMPNN.

| Reason | Description |
|--------|-------------|
| `protein_not_in_alphafold` | The matched protein's UniProt accession is not in the AlphaFold2 database. These scores depend on AF2 structures for prediction and cannot cover proteins that AF2 did not model. |

### Transcript-level reasons

| Reason | Applies to | Description |
|--------|-----------|-------------|
| `non_canonical_transcript` | MPC | The transcript is not the Ensembl canonical transcript. MPC was only computed for canonical transcripts. |
| `position_1_not_scored` | PAI3D | The variant is at amino acid position 1 (start methionine). PAI3D does not score position 1 for most transcripts. |

### Notes

- Multiple reasons can appear in the same set (e.g., `{"all_trembl_and_only_sprot_scored", "protein_not_in_alphafold"}`).
- An empty set `{}` means the score is missing but none of the above reasons apply. This may indicate a gap in the score's source data.
- Variant-keyed scores (CADD, GPN-MSA, REVEL, dbNSFP4 variant-level, phyloP) and transcript-keyed scores without specific filters (PolyPhen, SIFT) currently produce an empty set when missing, as there is no programmatic way to determine why the source data lacks the variant.
