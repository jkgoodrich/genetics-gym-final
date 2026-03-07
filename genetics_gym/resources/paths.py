"""GCS paths for genetics gym resources and outputs."""

########################################################################################
# Base paths
########################################################################################

_UNIPROT_BASE = "gs://gnomad-julia/genetics_gym/resources/uniprot"
"""Base GCS path for UniProt resource files."""

_GENCODE_INPUT_BASE = "gs://gnomad-julia/genetics_gym/resources/gencode"
"""Base GCS path for GENCODE input files (FASTA, GTF)."""

_GENCODE_LINKER_BASE = "gs://gnomad-julia/genetics_gym/linkers"
"""Base GCS path for GENCODE linker output HTs."""

_GENCODE_INTERMEDIATE_BASE = f"{_GENCODE_LINKER_BASE}/intermediate"
"""Base GCS path for intermediate GENCODE HTs."""

########################################################################################
# Output paths
########################################################################################

IMPORTED_VSM_PATH = "gs://gnomad-julia/genetics_gym/imported_vsm"
"""Base path for checkpoint HTs written by import_vsm.py."""

VSM_VALIDATION_PATH = "gs://gnomad-julia/genetics_gym/vsm_validation"
"""Base path for validation HTs written by validate_vsm.py."""

MISSENSE_TRANSCRIPT_LINKER_PATH = (
    f"{_GENCODE_LINKER_BASE}/missense_transcript_linker.ht"
)
"""Path for the missense variant x transcript linker HT."""

TMP_DIR = "gs://gnomad-tmp-4day"
"""Default Hail temporary directory."""

LINKER_TMP_DIR = f"{TMP_DIR}/genetics_gym/linkers"
"""Temporary directory for Hail used by create_linkers.py."""
