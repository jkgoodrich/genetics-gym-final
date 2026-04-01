"""Resources for processing missense scores."""

from typing import Optional

from gnomad.resources.resource_utils import TableResource

from genetics_gym.resources.constants import (
    GENCODE_VERSIONS,
    REFSEQ_RELEASES,
    UNIPROT_DAT_RELEASES,
    UNIPROT_DBS,
    UNIPROT_RELEASES,
)
from genetics_gym.resources.paths import (
    AF2_INPUT_BASE,
    AF2_SEQUENCES_HT_PATH,
    GENCODE_INPUT_BASE,
    GENCODE_INTERMEDIATE_BASE,
    GENCODE_LINKER_BASE,
    GENCODE_VERSION_MAP_PATH,
    MISSENSE_TRANSCRIPT_LINKER_PATH,
    MPC_HT_PATH,
    PHYLOP_HT_PATH,
    PROTEINMPNN_HT_PATH,
    RASP_HT_PATH,
    REFSEQ_INPUT_BASE,
    REFSEQ_LINKER_BASE,
    UNIPROT_BASE,
)

########################################################################################
# UniProt resource paths
########################################################################################

# Input path overrides for releases with non-standard file names.
_UNIPROT_INPUT_OVERRIDES = {
    "2025_10": {
        "sprot": (
            f"{UNIPROT_BASE}/uniprot_sprot-only2025_10/uniprot_sprot_human.xml.gz"
        ),
        "trembl": (
            f"{UNIPROT_BASE}/uniprot_sprot-only2025_10/uniprot_trembl_human.xml.gz"
        ),
    },
}

# Composite mapping keys (joined releases).
_UNIPROT_COMPOSITE_MAPPINGS = {
    "2021_02/2025_10": f"{UNIPROT_BASE}/uniprot-2021_02_vs_2025_10.ht",
    "2021_04/2025_10": f"{UNIPROT_BASE}/uniprot-2021_04_vs_2025_10.ht",
}


def _validate_release(release: str) -> None:
    """Validate a UniProt release string."""
    if release not in UNIPROT_RELEASES:
        raise ValueError(
            f"Release {release!r} not found. Available: {UNIPROT_RELEASES}"
        )


def _validate_db(db: str) -> None:
    """Validate a UniProt database string."""
    if db is None or db not in UNIPROT_DBS:
        raise ValueError(f"Unknown database {db!r}. Available: {UNIPROT_DBS}")


def get_uniprot_dat_path(release: str) -> str:
    """Get the GCS path for a TrEMBL DAT file.

    Only available for releases in ``UNIPROT_DAT_RELEASES``.

    :param release: The UniProt release string.
    :return: The GCS path for the TrEMBL DAT file.
    """
    _validate_release(release)
    if release not in UNIPROT_DAT_RELEASES:
        raise ValueError(
            f"Release {release!r} does not have DAT files. "
            f"Available: {UNIPROT_DAT_RELEASES}"
        )
    return f"{UNIPROT_BASE}/uniprot_sprot-only{release}/uniprot_trembl.dat.gz"


def get_uniprot_input_path(release: str, db: str) -> str:
    """Get the GCS input path (XML or DAT) for a UniProt release and database.

    :param release: The UniProt release string.
    :param db: The UniProt database string. One of ``sprot`` or ``trembl``.
    :return: The GCS input path for the UniProt XML or DAT file.
    """
    _validate_release(release)
    _validate_db(db)
    if release in _UNIPROT_INPUT_OVERRIDES:
        return _UNIPROT_INPUT_OVERRIDES[release][db]
    release_dir = f"{UNIPROT_BASE}/uniprot_sprot-only{release}"
    if db == "sprot":
        return f"{release_dir}/uniprot_sprot.xml.gz"
    return f"{release_dir}/uniprot_trembl_human.dat.gz"


def get_uniprot_isoform_fasta_path(release: str) -> str:
    """Get the GCS path for the UniProt isoform FASTA file.

    :param release: The UniProt release string.
    :return: The GCS path for the UniProt isoform FASTA file.
    """
    _validate_release(release)
    return f"{UNIPROT_BASE}/uniprot_sprot-only{release}/uniprot_sprot_varsplic.fasta.gz"


def get_uniprot_mapping(release: str, db: Optional[str] = None) -> TableResource:
    """Get the TableResource for a UniProt isoform mapping HT.

    :param release: The UniProt release string.
    :param db: The UniProt database string. One of ``sprot`` or ``trembl``.
    :return: The TableResource for the UniProt isoform mapping HT.
    """
    _validate_release(release)
    if db is not None:
        _validate_db(db)
        return TableResource(f"{UNIPROT_BASE}/uniprot_{db}-{release}.ht")

    return TableResource(f"{UNIPROT_BASE}/uniprot-{release}.ht")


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
        return f"{GENCODE_INPUT_BASE}/gencode.{version}.pc_transcripts.fa.gz"
    elif data_type == "translations_fasta":
        return f"{GENCODE_INPUT_BASE}/gencode.{version}.pc_translations.fa.gz"
    elif data_type == "gtf":
        return f"{GENCODE_INPUT_BASE}/gencode.{version}.annotation.gtf.gz"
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
            f"{GENCODE_INTERMEDIATE_BASE}/gencode_{version}_{data_type}.ht"
        )
    elif data_type in _GENCODE_LINKERS:
        return TableResource(f"{GENCODE_LINKER_BASE}/gencode_{version}_{data_type}.ht")
    else:
        raise ValueError(
            f"Data type {data_type!r} not found. Available: {_GENCODE_RESOURCES}"
        )


########################################################################################
# RefSeq resource paths
########################################################################################


def get_refseq_input_path(release: str) -> str:
    """Get the GCS input path pattern for RefSeq protein FASTA files.

    :param release: The RefSeq release date string (e.g. "2026-03-10").
    :return: Glob pattern matching all RefSeq protein FASTA files for the release.
    """
    if release not in REFSEQ_RELEASES:
        raise ValueError(
            f"RefSeq release {release!r} not found. Available: {REFSEQ_RELEASES}"
        )
    return f"{REFSEQ_INPUT_BASE}/{release}/human.*.protein.faa.gz"


def get_refseq_resource(release: str) -> TableResource:
    """Get the TableResource for a RefSeq protein HT.

    :param release: The RefSeq release date string (e.g. "2026-03-10").
    :return: The TableResource for the RefSeq protein HT.
    """
    if release not in REFSEQ_RELEASES:
        raise ValueError(
            f"RefSeq release {release!r} not found. Available: {REFSEQ_RELEASES}"
        )
    return TableResource(f"{REFSEQ_LINKER_BASE}/refseq_{release}_proteins.ht")


########################################################################################
# Linker HT paths
########################################################################################

GENCODE_VERSION_MAP = TableResource(GENCODE_VERSION_MAP_PATH)
"""Cross-GENCODE-version transcript map TableResource."""

MISSENSE_TRANSCRIPT_LINKER = TableResource(MISSENSE_TRANSCRIPT_LINKER_PATH)
"""The missense variant x transcript linker TableResource."""

########################################################################################
# Missense score resources
########################################################################################

AF2_CANONICAL_FASTA_PATH = f"{AF2_INPUT_BASE}/UP000005640_9606.fasta.gz"
"""GCS path for the AlphaFold2 canonical human proteome FASTA."""

AF2_ISOFORM_FASTA_PATH = f"{AF2_INPUT_BASE}/UP000005640_9606_additional.fasta.gz"
"""GCS path for the AlphaFold2 additional isoforms FASTA."""

AF2_ACCESSION_IDS_PATH = f"{AF2_INPUT_BASE}/accession_ids.csv"
"""GCS path for the AlphaFold DB accession IDs CSV (all organisms)."""

AF2_SEQUENCES = TableResource(AF2_SEQUENCES_HT_PATH)
"""Combined AlphaFold2 sequences (canonical + isoforms) TableResource."""

MPC = TableResource(MPC_HT_PATH)
"""MPC v4.1.1 TableResource."""

RASP = TableResource(RASP_HT_PATH)
"""RaSP AlphaFold predictions TableResource."""

PROTEINMPNN = TableResource(PROTEINMPNN_HT_PATH)
"""ProteinMPNN AlphaFold variants TableResource."""

PHYLOP = TableResource(PHYLOP_HT_PATH)
"""phyloP conservation scores TableResource."""
