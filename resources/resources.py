"""Resources for processing missense scores."""

from gnomad.resources.grch38.reference_data import vep_context
from gnomad.resources.resource_utils import ExpressionResource, TableResource

########################################################################################
# UniProt resource paths
########################################################################################

_UNIPROT_BASE = "gs://gnomad-julia/genetics_gym/resources"

UNIPROT_RELEASES = ["2021_02", "2021_03", "2021_04", "2022_01", "2022_02", "2025_10"]

# Releases that have raw TrEMBL DAT files (may be deleted after extraction).
_UNIPROT_DAT_RELEASES = ["2021_02", "2021_03", "2021_04", "2022_01", "2022_02"]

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

_UNIPROT_RESOURCE_TYPES = ["dat", "input", "isoform_fasta", "mapping", "xml_tag_prefix"]


def get_uniprot_resource(resource_type, release, db=None):
    """Look up a UniProt resource path or TableResource by type, release, and db.

    Returns a ``TableResource`` for ``mapping`` keys and a plain string for all
    others. For ``mapping`` with a composite release key (e.g. ``"2021_02/2025_10"``),
    pass the composite string as *release* with no *db*.
    """
    if resource_type not in _UNIPROT_RESOURCE_TYPES:
        raise ValueError(
            f"Unknown resource type {resource_type!r}. "
            f"Available: {_UNIPROT_RESOURCE_TYPES}"
        )

    # Composite mapping keys (joined releases).
    if resource_type == "mapping" and "/" in release:
        if release not in _UNIPROT_COMPOSITE_MAPPINGS:
            raise ValueError(
                f"Composite mapping {release!r} not found. "
                f"Available: {list(_UNIPROT_COMPOSITE_MAPPINGS.keys())}"
            )
        return TableResource(_UNIPROT_COMPOSITE_MAPPINGS[release])

    if release not in UNIPROT_RELEASES:
        raise ValueError(
            f"Release {release!r} not found. Available: {UNIPROT_RELEASES}"
        )

    release_dir = f"{_UNIPROT_BASE}/uniprot_sprot-only{release}"

    if resource_type == "dat":
        if release not in _UNIPROT_DAT_RELEASES:
            raise ValueError(
                f"Release {release!r} does not have DAT files. "
                f"Available: {_UNIPROT_DAT_RELEASES}"
            )
        if db is None or db != "trembl":
            raise ValueError("DAT files are only available for db='trembl'.")
        return f"{release_dir}/uniprot_trembl.dat.gz"

    if resource_type == "input":
        if db is None:
            raise ValueError("Must specify db for 'input' resource type.")
        if db not in ("sprot", "trembl"):
            raise ValueError(f"Unknown database {db!r}. Use 'sprot' or 'trembl'.")
        if release in _UNIPROT_INPUT_OVERRIDES:
            return _UNIPROT_INPUT_OVERRIDES[release][db]
        if db == "sprot":
            return f"{release_dir}/uniprot_sprot.xml.gz"
        return f"{release_dir}/uniprot_trembl_human.dat.gz"

    if resource_type == "isoform_fasta":
        return f"{release_dir}/uniprot_sprot_varsplic.fasta.gz"

    if resource_type == "mapping":
        if db is None:
            raise ValueError("Must specify db for 'mapping' resource type.")
        if db not in ("sprot", "trembl"):
            raise ValueError(f"Unknown database {db!r}. Use 'sprot' or 'trembl'.")
        return TableResource(f"{_UNIPROT_BASE}/uniprot_{db}-{release}.ht")

    # xml_tag_prefix: https for 2025+, http for earlier releases.
    if release == "2025_10":
        return "{https://uniprot.org/uniprot}"
    return "{http://uniprot.org/uniprot}"


########################################################################################
# GENCODE resource paths
########################################################################################

_GENCODE_INPUT_BASE = "gs://gnomad-julia/genetics_gym/resources"
_GENCODE_LINKER_BASE = "gs://gnomad-julia/genetics_gym/linkers"
_GENCODE_INTERMEDIATE_BASE = f"{_GENCODE_LINKER_BASE}/intermediate"

GENCODE_VERSIONS = ["v38", "v39", "v44"]

# Keys that return a TableResource; all others return a plain string path.
_GENCODE_TABLE_RESOURCE_KEYS = {
    "transcripts",
    "translations",
    "cds",
    "positions",
    "uniprot_map",
    "cds_overlap",
}


def get_gencode_resource(version, key):
    """Look up a GENCODE resource path or TableResource by version and key.

    Returns a ``TableResource`` for output HT keys (transcripts, translations,
    cds, positions, uniprot_map, cds_overlap) and a plain string path for input
    keys (transcripts_fasta, translations_fasta, gtf).
    """
    if version not in GENCODE_VERSIONS:
        raise ValueError(
            f"GENCODE version {version!r} not found. " f"Available: {GENCODE_VERSIONS}"
        )
    _paths = {
        "transcripts_fasta": (
            f"{_GENCODE_INPUT_BASE}/gencode.{version}.pc_transcripts.fa.gz"
        ),
        "translations_fasta": (
            f"{_GENCODE_INPUT_BASE}/gencode.{version}.pc_translations.fa.gz"
        ),
        "gtf": f"{_GENCODE_INPUT_BASE}/gencode.{version}.annotation.gtf.gz",
        "transcripts": (
            f"{_GENCODE_INTERMEDIATE_BASE}/gencode_{version}_transcripts.ht"
        ),
        "translations": (
            f"{_GENCODE_INTERMEDIATE_BASE}/gencode_{version}_translations.ht"
        ),
        "cds": f"{_GENCODE_INTERMEDIATE_BASE}/gencode_{version}_cds.ht",
        "positions": f"{_GENCODE_LINKER_BASE}/gencode_{version}_positions.ht",
        "uniprot_map": f"{_GENCODE_LINKER_BASE}/gencode_{version}_uniprot_map.ht",
        "cds_overlap": f"{_GENCODE_LINKER_BASE}/gencode_{version}_cds_overlap.ht",
    }
    if key not in _paths:
        raise ValueError(f"Key {key!r} not found. Available: {list(_paths.keys())}")
    path = _paths[key]
    if key in _GENCODE_TABLE_RESOURCE_KEYS:
        return TableResource(path)
    return path


########################################################################################
# Linker and base HT paths
########################################################################################

BASE_CONTEXT_RAW_HT = TableResource("gs://missense-scoring/mutation/everything_raw.ht")
BASE_CONTEXT_HT = TableResource("gs://missense-scoring/mutation/everything.ht")
BASE = TableResource("gs://gnomad-julia/genetics_gym/linkers/vsm_base_em_gene.ht")
KEYED_BASE = TableResource(
    "gs://gnomad-tmp-4day/genetics_gym/linkers/vsm_base_em_gene_keyed.ht"
)
LINKER_PARTITIONS = ExpressionResource(
    "gs://gnomad-julia/genetics_gym/linkers/vsm_base_em_gene_partitions.he"
)
MISSENSE_TRANSCRIPT_LINKER = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/missense_transcript_linker.ht"
)

# Input tables for base context builder.
COVERAGE_HT = TableResource(
    "gs://gcp-public-data--gnomad/release/4.0/coverage/exomes/"
    "gnomad.exomes.v4.0.coverage.ht"
)
METHYLATION_HT = TableResource(
    "gs://gcp-public-data--gnomad/resources/grch38/methylation_sites/methylation.ht"
)
MUTATION_RATE_HT = TableResource(
    "gs://missense-scoring/mutation/gnomad.v4.0.mutation_rate.ht"
)

########################################################################################
# Missense score resource paths
########################################################################################

ESM1B_PATH = "gs://missense-scoring/esm1b-650m-brandes/proc/*.txt.bgz"
ESM1B_UNIPROT_ISOFORM_MAPPING_PATH = (
    "gs://gnomad-julia/genetics_gym/resources/esm1b_uniprot_isoform_mapping.txt"
)
MISFIT_PATH = "gs://missense-scoring/misfit_2025/MisFit_V1.5_SNV.txt.gz"
MISFIT_MAPPING_PATH = "gs://missense-scoring/misfit_2025/MisFit_V1.5_S_gene.txt"
POPEVE_PATH = "gs://missense-scoring/popEVE_ukbb_20250312/*.csv"
REVEL_PATH = "gs://missense-scoring/revel_with_transcript_ids"
CPT_PATH = "gs://missense-scoring/cpt_all/*.csv.gz"
PRIMATEAI3D_PATH = "gs://gnomad-julia/genetics_gym/resources/PrimateAI-3D.hg38.txt.gz"
VEP_ANNOTATED_CONTEXT = vep_context.versions["105"]
CADD_PATH = "gs://genetics-gym-not-public/Trisha/whole_genome_SNVs.tsv.gz"
GPN_MSA_PATH = "gs://missense-scoring/GPN-MSA/scores.tsv.bgz"
AM_ISOFORMS_PATH = (
    "gs://dm_alphamissense/AlphaMissense_isoforms_aa_substitutions.tsv.gz"
)
# Protein-level file: all possible single-aa substitutions for 20k UniProt
# canonical isoforms (216M variants). UniProt accessions, no genomic coords.
# Columns: uniprot_id, protein_variant, am_pathogenicity, am_class.
AM_AA_SUBSTITUTIONS_PATH = "gs://dm_alphamissense/AlphaMissense_aa_substitutions.tsv.gz"
# NOTE (genetics-gym-final difference): This was named AM_CANONICAL_PATH in
# genetics-gym-final. Renamed to AM_HG38_PATH for consistency with
# genetics_gym_cleaned.
AM_HG38_PATH = "gs://dm_alphamissense/AlphaMissense_hg38.tsv.gz"

AF2_UNIPROT_ISOFORM_MAPPING = TableResource(
    "gs://genetics-gym-not-public/Emily/af2db_uniprot_final.ht"
)
MPC = TableResource("gs://gcp-public-data--gnomad/papers/2026-rmc/gnomad_v4.1.1_mpc.ht")
RASP = TableResource(
    "gs://nnfc-fdp-konrad-public/RaSP/rasp_preds_alphafold_UP000005640_9606_HUMAN_v2.ht"
)
PROTEINMPNN = TableResource("gs://missense-scoring/mpnn-outputs/AF_total_variants.ht")
PHYLOP = TableResource(
    "gs://gnomad/v4.0/annotations/in_silico_predictors/gnomad.v4.0.phylop.grch38.ht"
)
