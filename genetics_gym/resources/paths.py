"""GCS paths for genetics gym resources and outputs."""

########################################################################################
# Base paths
########################################################################################

MISSENSE_SCORE_BASE = "gs://missense-scoring/"
"""Base GCS path for missense score files."""

UNIPROT_BASE = "gs://gnomad-julia/genetics_gym/resources/uniprot"
"""Base GCS path for UniProt resource files."""

GENCODE_INPUT_BASE = "gs://gnomad-julia/genetics_gym/resources/gencode"
"""Base GCS path for GENCODE input files (FASTA, GTF)."""

GENCODE_LINKER_BASE = "gs://gnomad-julia/genetics_gym/linkers"
"""Base GCS path for GENCODE linker output HTs."""

GENCODE_INTERMEDIATE_BASE = f"{GENCODE_LINKER_BASE}/intermediate"
"""Base GCS path for intermediate GENCODE HTs."""

REFSEQ_INPUT_BASE = "gs://gnomad-julia/genetics_gym/resources/refseq"
"""Base GCS path for RefSeq protein FASTA files."""

REFSEQ_LINKER_BASE = f"{GENCODE_LINKER_BASE}/refseq"
"""Base GCS path for RefSeq linker output HTs."""

########################################################################################
# Missense score resource paths
########################################################################################

ESM1B_PATH = f"{MISSENSE_SCORE_BASE}/esm1b-650m-brandes/proc/*.txt.bgz"
"""GCS path for ESM-1b score files."""

MISFIT_PATH = f"{MISSENSE_SCORE_BASE}/misfit_2025/MisFit_V1.5_SNV.txt.gz"
"""GCS path for MisFit V1.5 SNV scores."""

MISFIT_MAPPING_PATH = f"{MISSENSE_SCORE_BASE}/misfit_2025/MisFit_V1.5_S_gene.txt"
"""GCS path for MisFit V1.5 gene-level scores."""

POPEVE_PATH = f"{MISSENSE_SCORE_BASE}/popEVE_ukbb_20250312/*.csv"
"""GCS path for popEVE score files."""

REVEL_PATH = f"{MISSENSE_SCORE_BASE}/revel_with_transcript_ids"
"""GCS path for REVEL scores with transcript IDs."""

CPT_PATH = f"{MISSENSE_SCORE_BASE}/cpt_all/*.csv.gz"
"""GCS path for CPT score files."""

GPN_MSA_PATH = f"{MISSENSE_SCORE_BASE}/GPN-MSA/scores.tsv.bgz"
"""GCS path for GPN-MSA scores."""

PROTEINMPNN_HT_PATH = f"{MISSENSE_SCORE_BASE}/mpnn-outputs/AF_total_variants.ht"
"""ProteinMPNN AlphaFold variants TableResource."""

AM_ISOFORMS_PATH = (
    "gs://dm_alphamissense/AlphaMissense_isoforms_aa_substitutions.tsv.gz"
)
"""GCS path for AlphaMissense isoform-level scores."""

AM_AA_SUBSTITUTIONS_PATH = "gs://dm_alphamissense/AlphaMissense_aa_substitutions.tsv.gz"
"""GCS path for AlphaMissense protein-level amino acid substitution scores."""

MPC_HT_PATH = "gs://gcp-public-data--gnomad/papers/2026-rmc/gnomad_v4.1.1_mpc.ht"
"""MPC v4.1.1 TableResource."""

RASP_HT_PATH = (
    "gs://nnfc-fdp-konrad-public/RaSP/rasp_preds_alphafold_UP000005640_9606_HUMAN_v2.ht"
)
"""RaSP AlphaFold predictions TableResource."""

PHYLOP_HT_PATH = (
    "gs://gnomad/v4.0/annotations/in_silico_predictors/gnomad.v4.0.phylop.grch38.ht"
)
"""phyloP conservation scores TableResource."""

PRIMATEAI3D_PATH = "gs://gnomad-julia/genetics_gym/resources/PrimateAI-3D.hg38.txt.gz"
"""GCS path for PrimateAI-3D scores."""

AF2_INPUT_BASE = "gs://gnomad-julia/genetics_gym/resources/alphafold2"
"""Base GCS path for AlphaFold DB input FASTA files."""

AF2_SEQUENCES_HT_PATH = f"{GENCODE_LINKER_BASE}/alphafold2_sequences.ht"
"""Output path for the combined AlphaFold2 sequences Hail Table."""

AF_DB_V2_UNIPROT_IDS_PATH = f"{AF2_INPUT_BASE}/accession_ids.csv"
"""GCS path for AlphaFold DB v2 UniProt accession IDs."""

CADD_PATH = "gs://genetics-gym-not-public/Trisha/whole_genome_SNVs.tsv.gz"
"""GCS path for CADD whole-genome SNV scores."""

DBNSFP_HT_PATH = (
    "gs://gnomad-julia/genetics_gym/resources/raw_vsm/dbNSFP4/dbNSFP_combined.ht"
)
"""GCS path for dbNSFP 4.4a combined Hail Table (all chromosomes)."""

GMVP_PATH = (
    "gs://gnomad-julia/genetics_gym/resources/raw_vsm/gMVP/gMVP.2021-02-28.csv.gz"
)
"""GCS path for gMVP pre-computed scores (hg38, regular gzip)."""


########################################################################################
# Output paths
########################################################################################

IMPORTED_VSM_PATH = "gs://gnomad-julia/genetics_gym/imported_vsm"
"""Base path for checkpoint HTs written by import_vsm.py."""

MAPPED_VSM_PATH = "gs://gnomad-julia/genetics_gym/mapped_vsm"
"""Base path for mapped HTs written by map_vsm.py."""

VSM_VALIDATION_PATH = "gs://gnomad-julia/genetics_gym/vsm_validation"
"""Base path for validation HTs written by validate_vsm.py."""

GENCODE_VERSION_MAP_PATH = f"{GENCODE_LINKER_BASE}/gencode_version_map.ht"
"""Path for the cross-GENCODE-version transcript map HT."""

MISSENSE_TRANSCRIPT_LINKER_PATH = f"{GENCODE_LINKER_BASE}/missense_transcript_linker.ht"
"""Path for the missense variant x transcript linker HT."""

COMBINED_VSM_BASE_PATH = f"{GENCODE_LINKER_BASE}/vsm_base_keyed.ht"
"""Path for the rekeyed base linker HT (keyed by LINKER_KEY_FIELDS)."""

COMBINED_VSM_PARTITIONS_PATH = f"{GENCODE_LINKER_BASE}/vsm_base_partitions.he"
"""Path for the full partition intervals expression."""

COMBINED_VSM_PATH = "gs://gnomad-julia/genetics_gym/vsm_tables/vsm_combined.ht"
"""Path for the final combined VSM HT with all scores annotated."""

TMP_DIR = "gs://gnomad-tmp-4day"
"""Default Hail temporary directory."""

LINKER_TMP_DIR = f"{TMP_DIR}/genetics_gym/linkers"
"""Temporary directory for Hail used by create_linkers.py."""
