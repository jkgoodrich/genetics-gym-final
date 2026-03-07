"""Resources for processing missense scores."""

from gnomad.resources.resource_utils import TableResource

from genetics_gym.resources.constants import (
    GENCODE_VERSIONS,
    UNIPROT_DAT_RELEASES,
    UNIPROT_RELEASES,
)
from genetics_gym.resources.paths import (
    _GENCODE_INPUT_BASE,
    _GENCODE_INTERMEDIATE_BASE,
    _GENCODE_LINKER_BASE,
    _UNIPROT_BASE,
)

########################################################################################
# UniProt resource paths
########################################################################################

# Input path overrides for releases with non-standard file names.
_UNIPROT_INPUT_OVERRIDES = {
    "2025_10": {
        "sprot": (
            f"{_UNIPROT_BASE}/uniprot_sprot-only2025_10/uniprot_sprot_human.xml.gz"
        ),
        "trembl": (
            f"{_UNIPROT_BASE}/uniprot_sprot-only2025_10/uniprot_trembl_human.xml.gz"
        ),
    },
}

# Composite mapping keys (joined releases).
_UNIPROT_COMPOSITE_MAPPINGS = {
    "2021_02/2025_10": f"{_UNIPROT_BASE}/uniprot-2021_02_vs_2025_10.ht",
    "2021_04/2025_10": f"{_UNIPROT_BASE}/uniprot-2021_04_vs_2025_10.ht",
}


def _validate_release(release: str) -> None:
    """Validate a UniProt release string."""
    if release not in UNIPROT_RELEASES:
        raise ValueError(
            f"Release {release!r} not found. Available: {UNIPROT_RELEASES}"
        )


def _validate_db(db: str) -> None:
    """Validate a UniProt database string."""
    if db is None or db not in ("sprot", "trembl"):
        raise ValueError(f"Unknown database {db!r}. Use 'sprot' or 'trembl'.")


def get_uniprot_dat_path(release: str) -> str:
    """Get the GCS path for a TrEMBL DAT file.

    Only available for releases in ``UNIPROT_DAT_RELEASES``.
    """
    _validate_release(release)
    if release not in UNIPROT_DAT_RELEASES:
        raise ValueError(
            f"Release {release!r} does not have DAT files. "
            f"Available: {UNIPROT_DAT_RELEASES}"
        )
    return f"{_UNIPROT_BASE}/uniprot_sprot-only{release}/uniprot_trembl.dat.gz"


def get_uniprot_input_path(release: str, db: str) -> str:
    """Get the GCS input path (XML or DAT) for a UniProt release and database."""
    _validate_release(release)
    _validate_db(db)
    if release in _UNIPROT_INPUT_OVERRIDES:
        return _UNIPROT_INPUT_OVERRIDES[release][db]
    release_dir = f"{_UNIPROT_BASE}/uniprot_sprot-only{release}"
    if db == "sprot":
        return f"{release_dir}/uniprot_sprot.xml.gz"
    return f"{release_dir}/uniprot_trembl_human.dat.gz"


def get_uniprot_isoform_fasta_path(release: str) -> str:
    """Get the GCS path for the UniProt isoform FASTA file."""
    _validate_release(release)
    return (
        f"{_UNIPROT_BASE}/uniprot_sprot-only{release}/uniprot_sprot_varsplic.fasta.gz"
    )


def get_uniprot_mapping(release: str, db: str) -> TableResource:
    """Get the TableResource for a UniProt isoform mapping HT."""
    _validate_release(release)
    _validate_db(db)
    return TableResource(f"{_UNIPROT_BASE}/uniprot_{db}-{release}.ht")


def get_uniprot_composite_mapping(release1: str, release2: str) -> TableResource:
    """Get the TableResource for a joined UniProt isoform mapping HT."""
    key = f"{release1}/{release2}"
    if key not in _UNIPROT_COMPOSITE_MAPPINGS:
        raise ValueError(
            f"Composite mapping {key!r} not found. "
            f"Available: {list(_UNIPROT_COMPOSITE_MAPPINGS.keys())}"
        )
    return TableResource(_UNIPROT_COMPOSITE_MAPPINGS[key])


def get_uniprot_xml_tag_prefix(release: str) -> str:
    """Get the XML namespace tag prefix for a UniProt release.

    :param release: The UniProt release string.
    :return: The XML namespace tag prefix string.
    """
    _validate_release(release)
    if release == "2025_10":
        return "{https://uniprot.org/uniprot}"
    return "{http://uniprot.org/uniprot}"


########################################################################################
# GENCODE resource paths
########################################################################################

_GENCODE_INPUTS = {"transcripts_fasta", "translations_fasta", "gtf"}
"""The GENCODE input data types."""
_GENCODE_INTERMEDIATES = {"transcripts", "translations", "cds"}
"""The GENCODE intermediate data types."""
_GENCODE_LINKERS = {"positions", "uniprot_map", "cds_overlap"}
"""The GENCODE linker data types."""
_GENCODE_RESOURCES = _GENCODE_INTERMEDIATES | _GENCODE_LINKERS
"""The GENCODE resource data types."""


def _validate_gencode_version(version: str) -> None:
    """
    Validate a GENCODE version string.

    :param version: The GENCODE version string.
    :return: None.
    """
    if version not in GENCODE_VERSIONS:
        raise ValueError(
            f"GENCODE version {version!r} not found. " f"Available: {GENCODE_VERSIONS}"
        )


def get_gencode_input_path(version: str, data_type: str) -> str:
    """Get the GCS input path for a GENCODE FASTA or GTF file.

    :param version: The GENCODE version string.
    :param data_type: The GENCODE data type string. One of ``transcripts_fasta``,
        ``translations_fasta``, or ``gtf``.
    :return: The GCS input path for the GENCODE FASTA or GTF file.
    """
    _validate_gencode_version(version)
    if data_type == "transcripts_fasta":
        return f"{_GENCODE_INPUT_BASE}/gencode.{version}.pc_transcripts.fa.gz"
    elif data_type == "translations_fasta":
        return f"{_GENCODE_INPUT_BASE}/gencode.{version}.pc_translations.fa.gz"
    elif data_type == "gtf":
        return f"{_GENCODE_INPUT_BASE}/gencode.{version}.annotation.gtf.gz"
    else:
        raise ValueError(
            f"Data type {data_type!r} not found. Available: {_GENCODE_INPUTS}"
        )


def get_gencode_resource(version: str, data_type: str) -> TableResource:
    """Get the TableResource for a GENCODE output HT.

    :param version: The GENCODE version string.
    :param data_type: The GENCODE data type string. One of ``transcripts``,
        ``translations``, ``cds``, ``positions``, ``uniprot_map``, or ``cds_overlap``.
    :return: The TableResource for the GENCODE output HT.
    """
    _validate_gencode_version(version)
    if data_type in _GENCODE_INTERMEDIATES:
        return TableResource(
            f"{_GENCODE_INTERMEDIATE_BASE}/gencode_{version}_{data_type}.ht"
        )
    elif data_type in _GENCODE_LINKERS:
        return TableResource(f"{_GENCODE_LINKER_BASE}/gencode_{version}_{data_type}.ht")
    else:
        raise ValueError(
            f"Data type {data_type!r} not found. Available: {_GENCODE_RESOURCES}"
        )


########################################################################################
# Linker HT paths
########################################################################################

MISSENSE_TRANSCRIPT_LINKER = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/missense_transcript_linker.ht"
)
"""The missense variant x transcript linker TableResource."""

########################################################################################
# Missense score resource paths
########################################################################################

ESM1B_PATH = "gs://missense-scoring/esm1b-650m-brandes/proc/*.txt.bgz"
"""GCS path for ESM-1b score files."""

ESM1B_UNIPROT_ISOFORM_MAPPING_PATH = (
    "gs://gnomad-julia/genetics_gym/resources/esm1b_uniprot_isoform_mapping.txt"
)
"""GCS path for the ESM-1b UniProt isoform mapping file."""

MISFIT_PATH = "gs://missense-scoring/misfit_2025/MisFit_V1.5_SNV.txt.gz"
"""GCS path for MisFit V1.5 SNV scores."""

MISFIT_MAPPING_PATH = "gs://missense-scoring/misfit_2025/MisFit_V1.5_S_gene.txt"
"""GCS path for MisFit V1.5 gene-level scores."""

POPEVE_PATH = "gs://missense-scoring/popEVE_ukbb_20250312/*.csv"
"""GCS path for popEVE score files."""

REVEL_PATH = "gs://missense-scoring/revel_with_transcript_ids"
"""GCS path for REVEL scores with transcript IDs."""

CPT_PATH = "gs://missense-scoring/cpt_all/*.csv.gz"
"""GCS path for CPT score files."""

PRIMATEAI3D_PATH = "gs://gnomad-julia/genetics_gym/resources/PrimateAI-3D.hg38.txt.gz"
"""GCS path for PrimateAI-3D scores."""

CADD_PATH = "gs://genetics-gym-not-public/Trisha/whole_genome_SNVs.tsv.gz"
"""GCS path for CADD whole-genome SNV scores."""

GPN_MSA_PATH = "gs://missense-scoring/GPN-MSA/scores.tsv.bgz"
"""GCS path for GPN-MSA scores."""

AM_ISOFORMS_PATH = (
    "gs://dm_alphamissense/AlphaMissense_isoforms_aa_substitutions.tsv.gz"
)
"""GCS path for AlphaMissense isoform-level scores."""

# Protein-level file: all possible single-aa substitutions for 20k UniProt
# canonical isoforms (216M variants). UniProt accessions, no genomic coords.
# Columns: uniprot_id, protein_variant, am_pathogenicity, am_class.
AM_AA_SUBSTITUTIONS_PATH = "gs://dm_alphamissense/AlphaMissense_aa_substitutions.tsv.gz"
"""GCS path for AlphaMissense protein-level amino acid substitution scores."""

# NOTE (genetics-gym-final difference): This was named AM_CANONICAL_PATH in
# genetics-gym-final. Renamed to AM_HG38_PATH for consistency with
# genetics_gym_cleaned.
AM_HG38_PATH = "gs://dm_alphamissense/AlphaMissense_hg38.tsv.gz"
"""GCS path for AlphaMissense hg38 genomic-coordinate scores."""

AF2_UNIPROT_ISOFORM_MAPPING = TableResource(
    "gs://genetics-gym-not-public/Emily/af2db_uniprot_final.ht"
)
"""AlphaFold2 UniProt isoform mapping TableResource."""

MPC = TableResource("gs://gcp-public-data--gnomad/papers/2026-rmc/gnomad_v4.1.1_mpc.ht")
"""MPC v4.1.1 TableResource."""

RASP = TableResource(
    "gs://nnfc-fdp-konrad-public/RaSP/rasp_preds_alphafold_UP000005640_9606_HUMAN_v2.ht"
)
"""RaSP AlphaFold predictions TableResource."""

PROTEINMPNN = TableResource("gs://missense-scoring/mpnn-outputs/AF_total_variants.ht")
"""ProteinMPNN AlphaFold variants TableResource."""

PHYLOP = TableResource(
    "gs://gnomad/v4.0/annotations/in_silico_predictors/gnomad.v4.0.phylop.grch38.ht"
)
"""phyloP conservation scores TableResource."""
