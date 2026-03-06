"""GCS paths for genetics gym resources and outputs."""

########################################################################################
# Base paths
########################################################################################

_UNIPROT_BASE = "gs://gnomad-julia/genetics_gym/resources"
"""Base GCS path for UniProt resource files."""

_GENCODE_INPUT_BASE = "gs://gnomad-julia/genetics_gym/resources"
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
