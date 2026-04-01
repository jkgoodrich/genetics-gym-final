"""Constants for processing missense scores."""

########################################################################################
# Linker version constants
########################################################################################

LINKER_VEP_VERSION = "105"
"""The VEP version used for the missense transcript linker."""

LINKER_GENCODE_VERSION = "v39"
"""The GENCODE version used for the missense transcript linker."""

########################################################################################
# UniProt and GENCODE version constants
########################################################################################

UNIPROT_RELEASES = ["2021_02", "2021_03", "2021_04", "2022_01", "2022_02", "2025_10"]
"""Available UniProt release versions."""

UNIPROT_DBS = ["sprot", "trembl"]
"""Available UniProt database types."""

UNIPROT_DAT_RELEASES = ["2021_02", "2021_03", "2021_04", "2022_01", "2022_02"]
"""Releases that have raw TrEMBL DAT files (may be deleted after extraction)."""

GENCODE_VERSIONS = [
    "v32",
    "v33",
    "v34",
    "v35",
    "v36",
    "v37",
    "v38",
    "v39",
    "v40",
    "v41",
    "v42",
    "v43",
    "v44",
    "v45",
    "v46",
    "v47",
    "v48",
    "v49",
]
"""Available GENCODE versions."""

REFSEQ_RELEASES = ["2026-03-10"]
"""Available RefSeq protein FASTA releases."""

########################################################################################
# Test gene intervals
########################################################################################

TEST_GENE_INTERVALS = {
    "PCSK9": "chr1:55039447-55064852",
    "BRCA1": "chr17:43044295-43170245",
    "TP53": "chr17:7668402-7687538",
}
"""GRCh38 locus intervals for test genes."""

########################################################################################
# Top-level fields
########################################################################################
ENSEMBL_TRANSCRIPT_ID_FIELD = "enst"
"""The Ensembl transcript ID field."""
ENSEMBL_GENE_ID_FIELD = "ensg"
"""The Ensembl gene ID field."""
ENSEMBL_PROTEIN_ID_FIELD = "ensp"
"""The Ensembl protein ID field."""
GENE_SYMBOL_FIELD = "gene_symbol"
"""The gene symbol field."""
AA_POS_FIELD = "aa_pos"
"""The amino acid position field."""
AA_REF_FIELD = "aa_ref"
"""The amino acid reference field."""
AA_ALT_FIELD = "aa_alt"
"""The amino acid alternative field."""
UNIPROT_ENTRY_FIELD = "uniprot_entry"
"""The UniProt entry field."""
UNIPROT_ID_FIELD = "uniprot_id"
"""The UniProt ID field."""
UNIPROT_ISOFORM_FIELD = "uniprot_isoform"
"""The UniProt isoform field."""
UNIPROT_MAP_ID_FIELD = "uniprot_map_id"
"""The UniProt mapping ID field (isoform-level ID from the UniProt HT ``id`` field)."""

########################################################################################
# Key field groups
########################################################################################
LOCUS_KEY_FIELDS = ["locus"]
"""The locus-only key fields (for position-level scores like phyloP)."""
VARIANT_KEY_FIELDS = ["locus", "alleles"]
"""The variant key fields."""
VARIANT_TRANSCRIPT_KEY_FIELDS = [*VARIANT_KEY_FIELDS, ENSEMBL_TRANSCRIPT_ID_FIELD]
"""The variant transcript key fields."""
AA_SUBSTITUTION_KEY_FIELDS = [AA_POS_FIELD, AA_REF_FIELD, AA_ALT_FIELD]
"""The amino acid substitution key fields."""
AA_SUBSTITUTION_UNIPROT_ENTRY_KEY_FIELDS = [
    *AA_SUBSTITUTION_KEY_FIELDS,
    UNIPROT_ENTRY_FIELD,
]
"""The amino acid substitution UniProt entry key fields."""
AA_SUBSTITUTION_UNIPROT_KEY_FIELDS = [UNIPROT_ID_FIELD, *AA_SUBSTITUTION_KEY_FIELDS]
"""The amino acid substitution UniProt key fields."""
AA_SUBSTITUTION_UNIPROT_MAP_KEY_FIELDS = [
    UNIPROT_MAP_ID_FIELD,
    *AA_SUBSTITUTION_KEY_FIELDS,
]
"""The amino acid substitution UniProt map ID key fields."""
AA_SUBSTITUTION_UNIPROT_ISOFORM_KEY_FIELDS = [
    *AA_SUBSTITUTION_KEY_FIELDS,
    UNIPROT_ISOFORM_FIELD,
]
"""The amino acid substitution UniProt isoform key fields."""
AA_SUBSTITUTION_TRANSCRIPT_KEY_FIELDS = [
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    *AA_SUBSTITUTION_KEY_FIELDS,
]
"""The amino acid substitution UniProt transcript key fields."""
VARIANT_UNIPROT_TRANSCRIPT_KEY_FIELDS = [
    *VARIANT_KEY_FIELDS,
    UNIPROT_ID_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
]
"""The variant UniProt transcript key fields."""
AA_SUBSTITUTION_UNIPROT_TRANSCRIPT_KEY_FIELDS = [
    *AA_SUBSTITUTION_KEY_FIELDS,
    UNIPROT_ID_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
]
"""The amino acid substitution UniProt and transcript key fields."""
AA_ALT_UNIPROT_TRANSCRIPT_KEY_FIELDS = [
    AA_POS_FIELD,
    AA_ALT_FIELD,
    UNIPROT_ID_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
]
"""The amino acid substitution alt UniProt and transcript key fields."""
VARIANT_AA_KEY_FIELDS = [*VARIANT_KEY_FIELDS, AA_REF_FIELD, AA_ALT_FIELD]
"""The variant + amino acid ref/alt key fields (for REVEL)."""
LINKER_KEY_FIELDS = [
    *VARIANT_KEY_FIELDS,
    *AA_SUBSTITUTION_KEY_FIELDS,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
]
"""The linker key fields.

UniProt IDs are NOT in the key — they are resolved per-score at combine time
from the ``uniprot_match_by_seq`` array field using ``SCORE_UNIPROT_VERSIONS``.
"""

KEY_GROUPS = {
    "locus": LOCUS_KEY_FIELDS,
    "variant": VARIANT_KEY_FIELDS,
    "variant_transcript": VARIANT_TRANSCRIPT_KEY_FIELDS,
    "variant_uniprot_transcript": VARIANT_UNIPROT_TRANSCRIPT_KEY_FIELDS,
    "aa_substitution": AA_SUBSTITUTION_KEY_FIELDS,
    "aa_substitution_transcript": AA_SUBSTITUTION_TRANSCRIPT_KEY_FIELDS,
    "aa_substitution_uniprot_entry": AA_SUBSTITUTION_UNIPROT_ENTRY_KEY_FIELDS,
    "aa_substitution_uniprot": AA_SUBSTITUTION_UNIPROT_KEY_FIELDS,
    "aa_substitution_uniprot_map": AA_SUBSTITUTION_UNIPROT_MAP_KEY_FIELDS,
    "aa_substitution_uniprot_isoform": AA_SUBSTITUTION_UNIPROT_ISOFORM_KEY_FIELDS,
    "aa_substitution_uniprot_transcript": AA_SUBSTITUTION_UNIPROT_TRANSCRIPT_KEY_FIELDS,
    "aa_substitution_alt_uniprot_transcript": AA_ALT_UNIPROT_TRANSCRIPT_KEY_FIELDS,
    "variant_aa": VARIANT_AA_KEY_FIELDS,
}
"""The table key groups."""

########################################################################################
# Score fields
########################################################################################

ESM1B_SCORE_FIELD = "esm1b"
"""The ESM1B score field."""
MISFIT_D_SCORE_FIELD = "MisFit_D"
"""The MisFit D score field."""
MISFIT_S_SCORE_FIELD = "MisFit_S"
"""The MisFit S score field."""
POPEVE_SCORE_FIELD = "popEVE"
"""The popEVE score field."""
EVE_SCORE_FIELD = "EVE"
"""The EVE score field."""
ESM_1V_SCORE_FIELD = "ESM_1v"
"""The ESM-1v score field."""
MPC_SCORE_FIELD = "mpc"
"""The MPC score field."""
RASP_SCORE_FIELD = "rasp_score"
"""The RaSP score field."""
REVEL_SCORE_FIELD = "revel"
"""The REVEL score field."""
CPT1_SCORE_FIELD = "cpt1_score"
"""The CPT1 score field."""
PROTEINMPNN_LLR_SCORE_FIELD = "proteinmpnn_llr"
"""The ProteinMPNN LLR score field."""
PAI3D_SCORE_FIELD = "score_PAI3D"
"""The PAI3D score field."""
POLYPHEN_SCORE_FIELD = "polyphen_score"
"""The PolyPhen score field."""
CADD_SCORE_FIELD = "cadd_score"
"""The CADD score field."""
GPN_MSA_SCORE_FIELD = "gpn_msa_score"
"""The GPN-MSA score field."""
AM_SCORE_FIELD = "AM_score"
"""The AlphaMissense score field."""
AM_CANONICAL_SCORE_FIELD = "AM_score"
"""The AlphaMissense canonical score field."""
SIFT_SCORE_FIELD = "sift_score"
"""The SIFT score field."""
PHYLOP_SCORE_FIELD = "phylop"
"""The phyloP score field."""
MCAP_SCORE_FIELD = "mcap_score"
"""The M-CAP score field."""
MVP_SCORE_FIELD = "mvp_score"
"""The MVP score field."""
GMVP_SCORE_FIELD = "gmvp_score"
"""The gMVP score field."""
PRIMATEAI_SCORE_FIELD = "primateai_score"
"""The PrimateAI score field (original PrimateAI, not PrimateAI-3D)."""

SCORE_FIELDS = {
    "esm1b": [ESM1B_SCORE_FIELD],
    "misfit": [MISFIT_D_SCORE_FIELD, MISFIT_S_SCORE_FIELD],
    "popeve": [POPEVE_SCORE_FIELD, EVE_SCORE_FIELD, ESM_1V_SCORE_FIELD],
    "mpc": [MPC_SCORE_FIELD],
    "rasp": [RASP_SCORE_FIELD],
    "revel": [REVEL_SCORE_FIELD],
    "cpt": [CPT1_SCORE_FIELD],
    "proteinmpnn": [PROTEINMPNN_LLR_SCORE_FIELD],
    "pai3d": [PAI3D_SCORE_FIELD],
    "polyphen": [POLYPHEN_SCORE_FIELD],
    "cadd": [CADD_SCORE_FIELD],
    "gpn_msa": [GPN_MSA_SCORE_FIELD],
    "am_isos": [AM_SCORE_FIELD],
    "am_canonical": [AM_SCORE_FIELD],
    "alphamissense": [AM_SCORE_FIELD],
    "sift": [SIFT_SCORE_FIELD],
    "phylop": [PHYLOP_SCORE_FIELD],
    "dbnsfp4_variant": [PRIMATEAI_SCORE_FIELD, MCAP_SCORE_FIELD],
    "dbnsfp4_transcript": [MVP_SCORE_FIELD, GMVP_SCORE_FIELD],
    "gmvp": [GMVP_SCORE_FIELD],
}
"""The score fields in each score resource."""

SCORE_KEY_GROUPS = {
    "esm1b": "aa_substitution_uniprot_isoform",
    "misfit": "aa_substitution_uniprot",
    # TODO: This score includes a UniProt ID, likely the canonical UniProt isoform
    # where there are isoforms. AlphaFold2 (at the time this was done) used the
    # UniProt 2021_02 release (human proteome structures in AlphaFold DB v1/v2).
    "rasp": "aa_substitution_uniprot",
    "popeve": "aa_substitution",
    # CPT filenames use UniProt entry names (e.g. TYRO_HUMAN.csv.gz). parse_cpt
    # resolves entry names to accession IDs via 2022_02 sprot + trembl (closest
    # available release to CPT's May 2022 download).
    "cpt": "aa_substitution_uniprot",
    "proteinmpnn": "aa_substitution_uniprot",
    # v4.1.1 MPC HT (gs://gcp-public-data--gnomad/papers/2026-rmc/) is transcript-level.
    "mpc": "variant_transcript",
    # AlphaMissense uses UniProt 2021_02 (confirmed by Zenodo metadata), GENCODE v32
    # (GRCh38). Isoforms keyed by transcript + aa substitution (no UniProt ID);
    # canonical uses protein-level file, keyed by uniprot_id + aa substitution.
    "am_isos": "aa_substitution_transcript",
    "am_canonical": "aa_substitution_uniprot",
    "pai3d": "aa_substitution_transcript",
    "polyphen": "variant_transcript",
    "revel": "variant_aa",
    "cadd": "variant",
    "gpn_msa": "variant",
    "sift": "variant_transcript",
    "phylop": "locus",
    # dbNSFP 4.4a uses GENCODE v29 / Ensembl 94 for Ensembl_transcriptid.
    "dbnsfp4_variant": "variant",
    "dbnsfp4_transcript": "variant_transcript",
    "gmvp": "aa_substitution_transcript",
}
"""The key group for each score resource."""

COMBINE_KEY_GROUPS = {
    # All protein-keyed mapped scores combine by uniprot_map_id (isoform-level
    # ID from the UniProt HT). Scores whose on-disk key differs are re-keyed
    # at combine time via _REKEY_MAP in combining.py.
    "esm1b": "aa_substitution_uniprot_map",
    "cpt": "aa_substitution_uniprot_map",
    "popeve": "aa_substitution_uniprot_map",
    "misfit": "aa_substitution_uniprot_map",
    "rasp": "aa_substitution_uniprot_map",
    "proteinmpnn": "aa_substitution_uniprot_map",
    # am_canonical and am_isos are unioned into a single "alphamissense" HT
    # before combining, keyed by (uniprot_map_id, aa_pos, aa_ref, aa_alt).
    # Canonical values take priority where both have scores for the same key.
    "alphamissense": "aa_substitution_uniprot_map",
    "pai3d": "aa_substitution_uniprot_map",
    "gmvp": "aa_substitution_uniprot_map",
    # Imported-only scores (no mapping step):
    "mpc": "variant_transcript",
    "polyphen": "variant_transcript",
    "sift": "variant_transcript",
    "revel": "variant_aa",
    "cadd": "variant",
    "gpn_msa": "variant",
    "dbnsfp4_variant": "variant",
    "phylop": "locus",
}
"""Key group used for each score at combine time.

Differs from SCORE_KEY_GROUPS for scores whose mapped HT key doesn't match
the linker fields (e.g. ESM1B uses uniprot_map_id, CPT uses uniprot_entry,
popEVE uses NP — all re-keyed to uniprot_map_id for the combine join).
"""

SCORE_UNIPROT_VERSIONS = {
    "esm1b": {"release": "2021_04", "db": "sprot"},
    "misfit": {"release": "2022_02", "db": None},
    "rasp": {"release": "2021_02", "db": None},
    "cpt": {"release": "2021_02", "db": None},
    "proteinmpnn": {"release": "2021_02", "db": None},
    "popeve": {"release": "2021_02", "db": None},
    "pai3d": {"release": "2021_02", "db": None},
    "am_canonical": {"release": "2021_02", "db": None},
    "am_isos": {"release": "2021_02", "db": None},
    "alphamissense": {"release": "2021_02", "db": None},
    "gmvp": {"release": "2021_02", "db": None},
}
"""UniProt release and database(s) used by each score."""

HIGHER_IS_LESS_DELETERIOUS = {
    "esm1b": {ESM1B_SCORE_FIELD: True},
    "misfit": {MISFIT_D_SCORE_FIELD: False, MISFIT_S_SCORE_FIELD: False},
    "popeve": {
        POPEVE_SCORE_FIELD: True,
        EVE_SCORE_FIELD: False,
        ESM_1V_SCORE_FIELD: True,
    },
    "mpc": {MPC_SCORE_FIELD: False},
    "rasp": {RASP_SCORE_FIELD: False},
    "revel": {REVEL_SCORE_FIELD: False},
    "cpt": {CPT1_SCORE_FIELD: False},
    "proteinmpnn": {PROTEINMPNN_LLR_SCORE_FIELD: True},
    "pai3d": {PAI3D_SCORE_FIELD: False},
    "polyphen": {POLYPHEN_SCORE_FIELD: False},
    "cadd": {CADD_SCORE_FIELD: False},
    # NOTE (genetics-gym-final difference): genetics-gym-final had this as True,
    # but genetics_gym_cleaned has it as False.
    "gpn_msa": {GPN_MSA_SCORE_FIELD: False},
    "am_isos": {AM_SCORE_FIELD: False},
    "am_canonical": {AM_SCORE_FIELD: False},
    "alphamissense": {AM_SCORE_FIELD: False},
    # SIFT: scores range 0-1, lower scores predict damaging effect (< 0.05 is damaging).
    # Higher score = more tolerated = less deleterious.
    "sift": {SIFT_SCORE_FIELD: True},
    # phyloP: higher scores indicate more conservation, meaning a mutation is more
    # likely to be deleterious. Higher score = more deleterious.
    "phylop": {PHYLOP_SCORE_FIELD: False},
    # dbNSFP4: all four scores have higher = more deleterious.
    "dbnsfp4_variant": {
        PRIMATEAI_SCORE_FIELD: False,
        MCAP_SCORE_FIELD: False,
    },
    "dbnsfp4_transcript": {
        MVP_SCORE_FIELD: False,
        GMVP_SCORE_FIELD: False,
    },
    "gmvp": {GMVP_SCORE_FIELD: False},
}
"""Whether higher scores are less deleterious for each score."""

CANONICAL_TRANSCRIPT_ONLY_SCORES = {"mpc"}
"""Scores that only cover Ensembl canonical transcripts."""

SCORES_REQUIRING_AF2 = {"alphamissense", "rasp", "proteinmpnn"}
"""Scores that depend on AlphaFold2 structures and may not cover proteins AF2 didn't model."""

SCORES_NOT_SCORING_POSITION_1 = {"pai3d"}
"""Scores that do not score amino acid position 1 (start methionine)."""

SCORE_GENCODE_VERSIONS = {
    "alphamissense": "v32",
    "am_canonical": "v32",
    "am_isos": "v32",
    "pai3d": "v35",
}
"""GENCODE version used by each score for sequence change detection."""
