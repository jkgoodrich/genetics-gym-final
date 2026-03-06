"""Resources for processing missense scores."""

from gnomad.resources.grch38.reference_data import vep_context
from gnomad.resources.resource_utils import ExpressionResource, TableResource

########################################################################################
# UniProt resource paths
########################################################################################

UNIPROT_MAPPING_RESOURCES = {
    "2021_02": {
        "sprot": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2021_02.ht"
        ),
        "trembl": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2021_02.ht"
        ),
    },
    "2021_03": {
        "sprot": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2021_03.ht"
        ),
        "trembl": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2021_03.ht"
        ),
    },
    "2021_04": {
        "sprot": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2021_04.ht"
        ),
        "trembl": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2021_04.ht"
        ),
    },
    "2022_01": {
        "sprot": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2022_01.ht"
        ),
        "trembl": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2022_01.ht"
        ),
    },
    "2022_02": {
        "sprot": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2022_02.ht"
        ),
        "trembl": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2022_02.ht"
        ),
    },
    "2025_10": {
        "sprot": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2025_10.ht"
        ),
        "trembl": TableResource(
            "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2025_10.ht"
        ),
    },
}

########################################################################################
# GENCODE resource paths
########################################################################################

GENCODE_TRANSCRIPTS_FASTA_PATH = (
    "gs://gnomad-julia/proemis3d/resources/gencode.v39.pc_transcripts.fa.gz"
)
GENCODE_TRANSLATIONS_FASTA_PATH = (
    "gs://gnomad-julia/proemis3d/resources/gencode.v39.pc_translations.fa.gz"
)
GENCODE_GTF_PATH = "gs://gcp-public-data--gnomad/resources/grch38/gencode/gencode.v39.annotation.gtf.gz"

# Output paths for GENCODE mapping Hail Tables.
GENCODE_TRANSCRIPTS = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v39_transcripts.ht"
)
GENCODE_TRANSLATIONS = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v39_translations.ht"
)
GENCODE_CDS = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v39_cds.ht"
)
GENCODE_POSITIONS = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/gencode_v39_positions.ht"
)
GENCODE_UNIPROT_MAP = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/gencode_v39_uniprot_map.ht"
)
GENCODE_V39_CDS_OVERLAP = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/gencode_v39_cds_overlap.ht"
)

# GENCODE v38 resources (Ensembl v104, used by MisFit).
GENCODE_V38_TRANSCRIPTS_FASTA_PATH = (
    "gs://gnomad-julia/genetics_gym/resources/gencode.v38.pc_transcripts.fa.gz"
)
GENCODE_V38_TRANSLATIONS_FASTA_PATH = (
    "gs://gnomad-julia/genetics_gym/resources/gencode.v38.pc_translations.fa.gz"
)
GENCODE_V38_GTF_PATH = (
    "gs://gnomad-julia/genetics_gym/resources/gencode.v38.annotation.gtf.gz"
)

# Output paths for GENCODE v38 mapping Hail Tables.
GENCODE_V38_TRANSCRIPTS = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v38_transcripts.ht"
)
GENCODE_V38_TRANSLATIONS = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v38_translations.ht"
)
GENCODE_V38_CDS = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/intermediate/gencode_v38_cds.ht"
)

# GENCODE v44 resources.
GENCODE_V44_GTF_PATH = (
    "gs://gnomad-julia/genetics_gym/resources/gencode.v44.annotation.gtf.gz"
)
GENCODE_V44_CDS_OVERLAP = TableResource(
    "gs://gnomad-julia/genetics_gym/linkers/gencode_v44_cds_overlap.ht"
)

########################################################################################
# Linker and base HT paths
########################################################################################

EVERYTHING_RAW = TableResource("gs://missense-scoring/mutation/everything_raw.ht")
EVERYTHING = TableResource("gs://missense-scoring/mutation/everything.ht")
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
COVERAGE_HT_PATH = (
    "gs://gcp-public-data--gnomad/release/4.0/coverage/exomes/"
    "gnomad.exomes.v4.0.coverage.ht"
)
METHYLATION_HT_PATH = (
    "gs://gcp-public-data--gnomad/resources/grch38/methylation_sites/methylation.ht"
)
MUTATION_RATE_HT_PATH = "gs://missense-scoring/mutation/gnomad.v4.0.mutation_rate.ht"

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
