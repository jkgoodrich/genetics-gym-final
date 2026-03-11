"""Import and parse functions for missense variant scores."""

import logging
from typing import Any, Callable, Dict, List, Optional

import hail as hl
from gnomad.resources.grch38.reference_data import vep_context

from genetics_gym.resources.constants import (
    AA_ALT_FIELD,
    AA_POS_FIELD,
    AA_REF_FIELD,
    ENSEMBL_GENE_ID_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    ESM1B_SCORE_FIELD,
    ESM_1V_SCORE_FIELD,
    EVE_STANDALONE_SCORE_FIELD,
    GENE_SYMBOL_FIELD,
    GMVP_SCORE_FIELD,
    LINKER_VEP_VERSION,
    MCAP_SCORE_FIELD,
    MVP_SCORE_FIELD,
    POLYPHEN_SCORE_FIELD,
    PRIMATEAI_SCORE_FIELD,
    SCORE_FIELDS,
    SIFT_SCORE_FIELD,
    UNIPROT_ID_FIELD,
)
from genetics_gym.resources.paths import (
    AF_DB_V2_UNIPROT_IDS_PATH,
    AM_AA_SUBSTITUTIONS_PATH,
    AM_ISOFORMS_PATH,
    CADD_PATH,
    CPT_PATH,
    DBNSFP_HT_PATH,
    ESM1B_PATH,
    EVE_VCF_PATH,
    GPN_MSA_PATH,
    MISFIT_PATH,
    POPEVE_PATH,
    PRIMATEAI3D_PATH,
    REVEL_PATH,
)
from genetics_gym.resources.resources import (
    MPC,
    PHYLOP,
    PROTEINMPNN,
    RASP,
    get_gencode_resource,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_import")
logger.setLevel(logging.INFO)


def _import_eve_vcfs(path: str, **kwargs) -> hl.Table:
    """Import EVE per-protein VCFs and return a rows table.

    Wrapper around ``hl.import_vcf`` that converts the MatrixTable to a rows
    Table, since ``import_score`` expects a Table.

    :param path: Glob path to EVE VCF files.
    :param kwargs: Additional keyword arguments passed to ``hl.import_vcf``.
    :return: Rows Table from the imported VCFs.
    """
    return hl.import_vcf(path, **kwargs).rows()


def get_af_db_v2_uniprot_ids() -> hl.Table:
    """Load AlphaFold DB v2 UniProt accessions as a keyed Hail Table.

    :return: A Hail Table keyed by ``uniprot_id`` containing the UniProt
        accessions from the AlphaFold DB v2 human proteome.
    """
    ht = hl.import_table(AF_DB_V2_UNIPROT_IDS_PATH, no_header=True)
    return ht.key_by(uniprot_id=ht.f0).select()


def get_scores_config() -> Dict[str, Dict[str, Any]]:
    """
    Get the scores configuration.

    :return: A dictionary of scores configuration.
    """
    return {
        "esm1b": {
            "path": ESM1B_PATH,
            "import_args": {
                "types": {
                    "aa_pos": hl.tint,
                    "aa_ref": hl.tstr,
                    "aa_alt": hl.tstr,
                    "esm_score": hl.tfloat,
                    "uniprot": hl.tstr,
                },
                "force": True,
                "missing": "",
            },
            "parse_func": parse_esm1b,
            "repartition_partitions": 1000,
            "key_by_fields": ["uniprot", AA_POS_FIELD, AA_REF_FIELD, AA_ALT_FIELD],
            "select_fields": [*SCORE_FIELDS["esm1b"]],
            "rename_fields": {"esm_score": ESM1B_SCORE_FIELD},
        },
        "rasp": {
            "path": RASP.path,
            "import_func": hl.read_table,
            "parse_func": parse_rasp,
        },
        "proteinmpnn": {
            "path": PROTEINMPNN.path,
            "import_func": hl.read_table,
            "parse_func": parse_proteinmpnn,
            "rename_fields": {"uniprot": UNIPROT_ID_FIELD},
            "repartition_partitions": 1000,
        },
        "misfit": {
            "path": MISFIT_PATH,
            "import_args": {
                "types": {
                    "Pos": hl.tint,
                    "Uniprot_position": hl.tint,
                    "Ensembl_protein_position": hl.tint,
                    "AA_ref": hl.tstr,
                    "AA_alt": hl.tstr,
                    "MisFit_D": hl.tfloat,
                    "MisFit_S": hl.tfloat,
                },
                "force": True,
                "missing": "",
            },
            "parse_func": parse_misfit,
            "repartition_partitions": 1000,
            "rename_fields": {
                "Uniprot_position": AA_POS_FIELD,
                "AA_ref": AA_REF_FIELD,
                "AA_alt": AA_ALT_FIELD,
            },
            "select_fields": [
                ENSEMBL_TRANSCRIPT_ID_FIELD,
                "ensembl_version",
                *SCORE_FIELDS["misfit"],
            ],
        },
        "am_isos": {
            "path": AM_ISOFORMS_PATH,
            "import_args": {
                "force_bgz": True,
                "no_header": False,
                "comment": "#",
                "min_partitions": 1000,
            },
            "parse_func": parse_am_isoforms,
            "select_fields": [*SCORE_FIELDS["am_isos"], "enst_orig"],
        },
        "popeve": {
            "path": POPEVE_PATH,
            "import_args": {
                "delimiter": ",",
                "source_file_field": "filename",
                "types": {
                    "popEVE": hl.tfloat,
                    "popped EVE": hl.tfloat,
                    "popped ESM-1v": hl.tfloat,
                    "EVE": hl.tfloat,
                    "ESM-1v": hl.tfloat,
                },
                "force": True,
                "missing": "",
            },
            "parse_func": parse_popeve,
            "rename_fields": {
                "popped EVE": "popped_EVE",
                "popped ESM-1v": "popped_ESM_1v",
                "ESM-1v": ESM_1V_SCORE_FIELD,
            },
            "key_by_fields": ["NP", AA_POS_FIELD, AA_REF_FIELD, AA_ALT_FIELD],
            "select_fields": [
                *SCORE_FIELDS["popeve"],
                "popped_EVE",
                "popped_ESM_1v",
            ],
        },
        "cpt": {
            "path": CPT_PATH,
            "import_args": {
                "delimiter": ",",
                "force": True,
                "source_file_field": "filename",
            },
            "parse_func": parse_cpt,
            "key_by_fields": [
                "uniprot_entry",
                AA_POS_FIELD,
                AA_REF_FIELD,
                AA_ALT_FIELD,
            ],
            "select_fields": [
                *SCORE_FIELDS["cpt"],
            ],
            "repartition_partitions": 1000,
        },
        "am_canonical": {
            # Protein-level file: no genomic coordinates, UniProt accessions.
            # Avoids GENCODE v32 transcript IDs (incompatible with v39 linkers).
            "path": AM_AA_SUBSTITUTIONS_PATH,
            "import_args": {
                "force_bgz": True,
                "comment": "#",
                "min_partitions": 1000,
            },
            "parse_func": parse_am_canonical,
            "select_fields": [
                *SCORE_FIELDS["am_canonical"],
                "consequence",
            ],
        },
        "pai3d": {
            "path": PRIMATEAI3D_PATH,
            # Default import_func is hl.import_table (tab-separated), which
            # matches the .txt.gz raw file format.
            # NOTE (genetics-gym-final difference): genetics-gym-final used
            # min_partitions=100 and hl.import_csv on a pre-processed 8-column
            # file. Now uses the full 12-column raw file (tab-separated).
            # File is standard gzip (not BGZF); force=True reads it serially
            # on one core. min_partitions is effectively 1 for non-BGZF gzip.
            "import_args": {"force": True, "min_partitions": 1000},
            "parse_func": parse_pai3d,
            # parse_pai3d handles all field mapping and deduplication internally;
            # no rename_fields needed. percentile_PAI3D is kept as a supplementary field.
            "select_fields": [*SCORE_FIELDS["pai3d"], "percentile_PAI3D"],
        },
        "revel": {
            "path": REVEL_PATH,
            "import_args": {"delimiter": ",", "min_partitions": 1000},
            "parse_func": parse_revel,
        },
        "polyphen": {
            "path": vep_context.versions[LINKER_VEP_VERSION].path,
            "import_func": hl.read_table,
            "parse_func": parse_polyphen,
            "select_fields": [
                ENSEMBL_GENE_ID_FIELD,
                GENE_SYMBOL_FIELD,
                *SCORE_FIELDS["polyphen"],
            ],
        },
        "cadd": {
            "path": CADD_PATH,
            "import_args": {"filter": "##", "force_bgz": True, "min_partitions": 1000},
            "parse_func": parse_cadd,
            "select_fields": ["cds_transcripts", *SCORE_FIELDS["cadd"]],
        },
        "gpn_msa": {
            "path": GPN_MSA_PATH,
            "import_args": {
                "force_bgz": True,
                "no_header": True,
                "min_partitions": 1000,
            },
            "parse_func": parse_gpn_msa,
        },
        "mpc": {
            "path": MPC.path,
            "import_func": hl.read_table,
            "parse_func": parse_mpc,
            "rename_fields": {"transcript": ENSEMBL_TRANSCRIPT_ID_FIELD},
        },
        "sift": {
            "path": vep_context.versions[LINKER_VEP_VERSION].path,
            "import_func": hl.read_table,
            "parse_func": parse_sift,
            "select_fields": [
                ENSEMBL_GENE_ID_FIELD,
                GENE_SYMBOL_FIELD,
                *SCORE_FIELDS["sift"],
            ],
        },
        "phylop": {
            "path": PHYLOP.path,
            "import_func": hl.read_table,
        },
        "eve": {
            "path": EVE_VCF_PATH,
            "import_func": _import_eve_vcfs,
            "import_args": {
                "reference_genome": "GRCh38",
                "contig_recoding": {
                    str(i): f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]
                },
            },
            "parse_func": parse_eve,
            "select_fields": [
                *SCORE_FIELDS["eve"],
                ENSEMBL_TRANSCRIPT_ID_FIELD,
            ],
            "repartition_partitions": 1000,
        },
        "dbnsfp4": {
            "path": DBNSFP_HT_PATH,
            "import_func": hl.read_table,
            "parse_func": parse_dbnsfp4,
            "select_fields": [
                *SCORE_FIELDS["dbnsfp4"],
                "PrimateAI_pred",
                "mcap_pred",
            ],
        },
    }


def import_score(
    path: str,
    import_func: Optional[Callable[[str], hl.Table]] = None,
    import_args: Optional[Dict[str, Any]] = None,
    parse_func: Optional[Callable[[hl.Table], hl.Table]] = None,
    parse_args: Optional[Dict[str, Any]] = None,
    rename_fields: Optional[Dict[str, str]] = None,
    key_by_fields: Optional[List[str]] = None,
    select_fields: Optional[List[str]] = None,
    naive_coalesce_partitions: Optional[int] = None,
    repartition_partitions: Optional[int] = None,
) -> hl.Table:
    """
    Import a score from a path and parse it into a Hail Table.

    .. note::

        The actions related to the parameters are performed in the order they are
        listed in the function definition. Therefore, parse functions are run before
        renaming fields, renaming fields are run before keying by fields, and keying by
        fields are run before selecting fields.

    :param path: The path to the score.
    :param import_func: The function to use to import the score.
    :param import_args: The arguments to pass to the import function.
    :param parse_func: The function to use to parse the score.
    :param parse_args: The arguments to pass to the parse function.
    :param rename_fields: The fields to rename.
    :param key_by_fields: The fields to key by.
    :param select_fields: The fields to select.
    :param naive_coalesce_partitions: The number of partitions to coalesce to
        (before parse).
    :param repartition_partitions: The number of partitions to repartition to after
        key_by and select (controls the final output partition count).
    :return: A Hail Table with the score.
    """
    if import_func is None:
        import_func = hl.import_table

    ht = import_func(path, **(import_args or {}))

    if naive_coalesce_partitions is not None:
        ht = ht.naive_coalesce(naive_coalesce_partitions)

    ht = ht.cache()

    if parse_func is not None:
        ht = parse_func(ht, **(parse_args or {}))

    if rename_fields is not None:
        ht = ht.rename(rename_fields)

    if key_by_fields is not None:
        # Use new shuffle method to prevent shuffle errors.
        hl._set_flags(use_new_shuffle="1")
        ht = ht.cache().key_by(*key_by_fields)
        hl._set_flags(use_new_shuffle=None)

    if select_fields is not None:
        ht = ht.select(*select_fields)

    if repartition_partitions is not None:
        # Use new shuffle here too — Spark's default shuffle is indeterminate
        # and can cause "ResultStage cannot be rolled back" failures on retry.
        hl._set_flags(use_new_shuffle="1")
        ht = ht.repartition(repartition_partitions, shuffle=True)
        hl._set_flags(use_new_shuffle=None)

    return ht


def parse_esm1b(ht: hl.Table) -> hl.Table:
    """
    Parse the ESM1b score.

    Performs basic type casting only. UniProt isoform resolution is handled
    separately by ``map_esm1b`` in ``utils/mapping.py``.

    Original file format (example filename: O75030_LLR.txt.bgz)::

        aa_alt    aa_pos    aa_ref    esm_score    uniprot
        A         1         M         -7.342       O75030
        C         1         M         -8.368       O75030
        D         1         M         -7.976       O75030

    Output schema when run through `import_score` with `get_scores_config()["esm1b"]`::

        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot': str
            'esm1b': float64

        Key: ['uniprot', 'aa_pos', 'aa_ref', 'aa_alt']

    .. note::

        - This score includes values for all isoforms of the protein.
        - The ``uniprot`` field is the UniProt isoform ID for non-canonical
          isoforms, but the bare accession for canonical isoforms.
        - The amino acid position is 1-based.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the ESM1b score.
    """
    return ht


def parse_misfit(ht: hl.Table) -> hl.Table:
    """
    Parse the MisFit V1.5 score (``MisFit_V1.5_SNV.txt.gz``).

    V1.5 is a single tab-delimited file for all SNVs. Unlike the old per-protein
    format, all mapping information (UniprotID, TranscriptID, GeneID, Symbol) is
    embedded in the SNV file — no separate mapping file is needed.

    Performs field renaming, deduplication, and Ensembl version annotation.
    UniProt isoform resolution and version matching are handled separately by
    ``map_misfit`` in ``utils/mapping.py``.

    Input file format::

        Chrom    Pos          Ref    Alt    UniprotID    Symbol    GeneID             TranscriptID       Ensembl_protein_position    Uniprot_position    AA_ref    AA_alt    MisFit_D    MisFit_S
        1        171635928    C      A      Q99972       MYOC      ENSG00000034971    ENST00000037502    504                         504                 M         I         0.32643     0.000533739

    Output schema when run through `import_score` with `get_scores_config()["misfit"]`::

        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_id': str
            'enst': str
            'ensembl_version': str
            'MisFit_D': float64
            'MisFit_S': float64

        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_id']

    .. note::

        - This score includes both Swiss-Prot and TrEMBL entries.
        - The UniProt release used for this score was 2021_04.
        - Only canonical UniProt isoforms are included.
        - Chrom is 1-based without a "chr" prefix; locus is constructed with "chr"
          prepended.
        - ``Uniprot_position`` (renamed to ``aa_pos``) is used as the amino acid
          position; ``Ensembl_protein_position`` may differ and is not retained.
        - The amino acid position is 1-based.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the MisFit score.
    """
    ht = ht.annotate(
        **{
            UNIPROT_ID_FIELD: ht.UniprotID,
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht.TranscriptID,
            ENSEMBL_GENE_ID_FIELD: ht.GeneID,
            GENE_SYMBOL_FIELD: ht.Symbol,
        },
        ensembl_version=hl.literal("104"),
    )

    # Multiple genomic variants can map to the same amino acid substitution.
    # Confirmed that duplicate (aa_pos, aa_ref, aa_alt, uniprot_id) tuples
    # always have identical MisFit_D and MisFit_S values (6.4M dups, 0 differ).
    # Deduplicate on protein-level fields. Field names are pre-rename here;
    # import_score renames Uniprot_position/AA_ref/AA_alt afterward.
    ht = ht.key_by(UNIPROT_ID_FIELD, "Uniprot_position", "AA_ref", "AA_alt")
    ht = ht.distinct()

    return ht


def parse_popeve(ht: hl.Table) -> hl.Table:
    """
    Parse the popEVE score.

    Original file format (example filename: NP_001310535.1.csv)::

        mutant,gap frequency,popEVE,popped EVE,popped ESM-1v,EVE,ESM-1v
        M1A,0.751,-3.308,-2.907,-3.709,6.216,-3.254
        M1C,0.751,-3.473,-2.886,-4.06,6.078,-4.285
        M1D,0.751,-3.412,-2.896,-3.928,6.141,-3.826

    Expected `ht` input format::

        mutant    'gap frequency'    popEVE    'popped EVE'    'popped ESM-1v'    EVE      ESM-1v    filename
        M1A       0.751              -3.308    -2.907          -3.709             6.216    -3.254    gs://missense-scoring/popEVE_ukbb_20250312/NP_001310535.1.csv
        M1C       0.751              -3.473    -2.886          -4.06              6.078    -4.285    gs://missense-scoring/popEVE_ukbb_20250312/NP_001310535.1.csv
        M1D       0.751              -3.412    -2.896          -3.928             6.141    -3.826    gs://missense-scoring/popEVE_ukbb_20250312/NP_001310535.1.csv

    Output schema when run through `import_score` with `get_scores_config()["popeve"]`::

        Row fields:
            'NP': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'popEVE': float64
            'EVE': float64
            'ESM_1v': float64
            'popped_EVE': float64
            'popped_ESM_1v': float64

        Key: ['NP', 'aa_pos', 'aa_ref', 'aa_alt']

    .. note::

        - Unlike other scores, the popEVE score is not keyed by the Uniprot ID, but
          rather by the RefSeq protein ID.
        - The amino acid position is 1-based.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the popEVE score.
    """
    ht = ht.transmute(
        **{
            AA_POS_FIELD: hl.int(ht.mutant[1:-1]),
            AA_REF_FIELD: ht.mutant[0],
            AA_ALT_FIELD: ht.mutant[-1],
        },
        NP=ht.filename.split("/")[-1][:-4],
    )

    return ht


def parse_rasp(ht: hl.Table) -> hl.Table:
    """
    Parse the RaSP score.

    `ht` input schema::

        Row fields:
            'uniprot': str
            'pdbid': str
            'variant': str
            'wt_nlf': float64
            'mt_nlf': float64
            'score_ml_fermi': float64
            'score_ml': float64
            'b_factors': float64

        Key: ['uniprot', 'variant']

    Output schema when run through `import_score` with `get_scores_config()["rasp"]`::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'rasp_score': float64

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    .. note::

        - The amino acid position is 1-based.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the RaSP score.
    """
    ht = ht.annotate(
        **{
            AA_POS_FIELD: hl.int(ht.variant[1:-1]),
            AA_REF_FIELD: ht.variant[0],
            AA_ALT_FIELD: ht.variant[-1],
            UNIPROT_ID_FIELD: ht.uniprot,
        },
        rasp_score=ht.score_ml,
    )

    return ht


def parse_cpt(ht: hl.Table) -> hl.Table:
    """
    Parse the CPT score.

    Original file format (example filename: TYRO_HUMAN.csv.gz)::

        mutant,CPT1_score
        M1A,0.266730204583536
        M1R,0.2823860405594356
        M1N,0.4940127001804201

    Expected `ht` input schema::

        mutant    CPT1_score            filename
        M1A       0.266730204583536     gs://missense-scoring/cpt_all/TYRO_HUMAN.csv.gz
        M1R       0.2823860405594356    gs://missense-scoring/cpt_all/TYRO_HUMAN.csv.gz
        M1N       0.4940127001804201    gs://missense-scoring/cpt_all/TYRO_HUMAN.csv.gz

    Performs field extraction and type casting only. UniProt entry name
    resolution is handled separately by ``map_cpt`` in ``utils/mapping.py``.

    Output schema when run through `import_score` with `get_scores_config()["cpt"]`::

        Row fields:
            'uniprot_entry': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'cpt1_score': float64

        Key: ['uniprot_entry', 'aa_pos', 'aa_ref', 'aa_alt']

    .. note::

        - The amino acid position is 1-based.
        - ``uniprot_entry`` is a UniProt **entry name** (e.g. ``TYRO_HUMAN``),
          not an accession ID (e.g. ``P07949``). It is extracted from the source
          filename.
        - The ``mutant`` column encodes a single amino acid substitution as
          ``<ref><pos><alt>`` (e.g. ``M1A`` = Met to Ala at position 1).

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the CPT score.
    """
    ht = ht.annotate(
        **{
            AA_POS_FIELD: hl.int(ht.mutant[1:-1]),
            AA_REF_FIELD: ht.mutant[0],
            AA_ALT_FIELD: ht.mutant[-1],
        },
        cpt1_score=hl.float(ht.CPT1_score),
        uniprot_entry=ht.filename.split("/")[-1].split("\.")[0],
    )

    return ht


def parse_proteinmpnn(ht: hl.Table) -> hl.Table:
    """
    Parse the ProteinMPNN score.

    Performs no transformations — the input HT already has the correct field
    names and types. UniProt isoform resolution is handled separately by
    ``map_bare_uniprot`` in ``utils/mapping.py``.

    `ht` input schema::

        Row fields:
            'AF_structure_name': str
            'uniprot': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'ref_log_p': float64
            'alt_log_p': float64
            'proteinmpnn_llr': float64

        Key: ['uniprot', 'aa_pos', 'aa_ref', 'aa_alt']

    Output schema when run through `import_score` with `get_scores_config()["proteinmpnn"]`::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'proteinmpnn_llr': float64

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    .. note::

        - The amino acid position is 1-based.
        - ``uniprot`` is renamed to ``uniprot_id`` by ``rename_fields`` in the
          score config.
        - ProteinMPNN uses AlphaFold2 DB v2 structures (UniProt 2021_02).

    :param ht: The Hail Table to parse.
    :return: The Hail Table unchanged.
    """
    return ht


def parse_revel(ht: hl.Table) -> hl.Table:
    """
    Parse the REVEL score.

    Original file format::

        chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid
        1,35142,35142,G,A,T,M,0.027,ENST00000417324
        1,35142,35142,G,C,T,R,0.035,ENST00000417324
        1,35142,35142,G,T,T,K,0.043,ENST00000417324

    Output schema when run through `import_score` with `get_scores_config()["revel"]`::

        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'enst': str
            'revel': float64

        Key: ['locus', 'alleles', 'enst']

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the REVEL score.
    """
    ht = ht.filter(ht.grch38_pos != ".")
    ht = ht.annotate(
        locus=hl.locus(
            "chr" + ht.chr, hl.int(ht.grch38_pos), reference_genome="GRCh38"
        ),
        alleles=[ht.ref, ht.alt],
        **{
            AA_REF_FIELD: ht.aaref,
            AA_ALT_FIELD: ht.aaalt,
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht.Ensembl_transcriptid.split(";"),
        },
        revel=hl.float(ht.REVEL),
    )
    ht = ht.explode(ENSEMBL_TRANSCRIPT_ID_FIELD)

    return ht


def parse_pai3d(ht: hl.Table) -> hl.Table:
    """
    Parse the PrimateAI-3D score.

    Full input file columns (tab-separated .txt.gz), 12 columns::

        chr, pos, non_flipped_ref, non_flipped_alt, gene_name,
        change_position_1based, ref_aa, alt_aa, score_PAI3D,
        percentile_PAI3D, refseq, prediction

    Where:

        - ``gene_name``: Ensembl canonical transcript ID (e.g. ``ENST00000335137.4``)
        - ``change_position_1based``: 1-based amino acid position
        - ``ref_aa`` / ``alt_aa``: reference / alternative amino acid
        - ``score_PAI3D``: pathogenicity score
        - ``percentile_PAI3D``: genome-wide percentile

    Output schema when run through `import_score` with `get_scores_config()["pai3d"]`::

        Row fields:
            'enst': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'score_PAI3D': float64
            'percentile_PAI3D': float64

        Key: ['enst', 'aa_pos', 'aa_ref', 'aa_alt']

    .. note::

        Multiple genomic SNVs can encode the same amino acid change (e.g., two
        different single-nucleotide changes in the same codon). Scores are
        identical across genomic duplicates (PAI3D models protein-level
        effects), so these are deduplicated with ``distinct()``.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the PAI3D score, keyed by ``[enst, aa_pos, aa_ref, aa_alt]``.
    """
    ht = ht.annotate(
        **{
            AA_POS_FIELD: hl.int(ht.change_position_1based),
            AA_REF_FIELD: ht.ref_aa,
            AA_ALT_FIELD: ht.alt_aa,
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht.gene_name.split("\.")[0],
        },
        score_PAI3D=hl.float(ht.score_PAI3D),
        percentile_PAI3D=hl.float(ht.percentile_PAI3D),
    )

    # Deduplicate: multiple genomic SNVs can encode the same AA change.
    # Scores are identical across genomic duplicates (PAI3D models protein-level
    # effects), so distinct is sufficient.
    ht = ht.key_by(
        ENSEMBL_TRANSCRIPT_ID_FIELD, AA_POS_FIELD, AA_REF_FIELD, AA_ALT_FIELD
    )
    ht = ht.distinct()
    return ht


def parse_polyphen(ht: hl.Table) -> hl.Table:
    """
    Parse the Polyphen score.

    Output schema::

        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'enst': str
            'ensg': str
            'gene_symbol': str
            'polyphen_score': float64

        Key: ['locus', 'alleles', 'enst']

    .. note::

        The PolyPhen score is pulled from the VEP annotated context table. The VEP
        version used was v105 which uses GENCODE 39.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_polyphen.py) had bugs: it referenced
        an undefined variable 'POLYPHE2_PATH' instead of CONTEXT_VEP_ANNOTATED_PATH,
        and had a typo 'ranscript_consequences' (missing leading 't'). It also used
        explode() on transcript_consequences then filtered, whereas this version uses
        map() + explode for a cleaner approach.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the Polyphen score.
    """
    csqs = ht.vep.transcript_consequences
    ht = ht.select(
        _=csqs.map(
            lambda x: x.select(
                **{
                    ENSEMBL_TRANSCRIPT_ID_FIELD: x.transcript_id,
                    ENSEMBL_GENE_ID_FIELD: x.gene_id,
                    GENE_SYMBOL_FIELD: x.gene_symbol,
                    POLYPHEN_SCORE_FIELD: x.polyphen_score,
                }
            ),
        )
    ).explode("_")
    ht = ht.annotate(**ht._)
    ht = ht.filter(
        ht[ENSEMBL_TRANSCRIPT_ID_FIELD].startswith("ENST")
        & hl.is_defined(ht.polyphen_score)
    )

    return ht


def parse_sift(ht: hl.Table) -> hl.Table:
    """
    Parse the SIFT score.

    Output schema::

        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'enst': str
            'ensg': str
            'gene_symbol': str
            'sift_score': float64

        Key: ['locus', 'alleles', 'enst']

    .. note::

        The SIFT score is pulled from the VEP annotated context table (v105, GENCODE 39),
        the same source as PolyPhen. SIFT scores range from 0 to 1, where scores < 0.05
        are predicted to be damaging.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the SIFT score.
    """
    csqs = ht.vep.transcript_consequences
    ht = ht.select(
        _=csqs.map(
            lambda x: x.select(
                **{
                    ENSEMBL_TRANSCRIPT_ID_FIELD: x.transcript_id,
                    ENSEMBL_GENE_ID_FIELD: x.gene_id,
                    GENE_SYMBOL_FIELD: x.gene_symbol,
                    SIFT_SCORE_FIELD: x.sift_score,
                }
            ),
        )
    ).explode("_")
    ht = ht.annotate(**ht._)
    ht = ht.filter(
        ht[ENSEMBL_TRANSCRIPT_ID_FIELD].startswith("ENST")
        & hl.is_defined(ht.sift_score)
    )

    return ht


def parse_mpc(ht: hl.Table) -> hl.Table:
    """
    Parse the gnomAD v4.1.1 MPC Hail Table.

    Output schema::

        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'enst': str
            'mpc': float64

        Key: ['locus', 'alleles', 'enst']

    The v4.1.1 MPC HT (gs://gcp-public-data--gnomad/papers/2026-rmc/) is keyed by
    (locus, alleles, transcript) and uses the field name 'transcript' instead of
    the project-standard 'enst'. The rename is handled by ``rename_fields`` in
    the score config.

    :param ht: The Hail Table to parse.
    :return: The Hail Table unchanged.
    """
    return ht


def parse_cadd(ht: hl.Table) -> hl.Table:
    """
    Parse the CADD score.

    Original file format::

        ##CADD GRCh38-v1.7 (c) University of Washington, Hudson-Alpha Institute
        for Biotechnology and Berlin Institute of Health 2013-2023.
        #Chrom    Pos      Ref    Alt    RawScore    PHRED
        1         10001    T      A      0.767991    7.993
        1         10001    T      C      0.799933    8.285
        1         10001    T      G      0.777613    8.080

    The source file contains all ~8.8B possible SNVs across the human reference
    genome (3 alt alleles x ~3B positions). Each (locus, alleles) pair has exactly
    one score — no duplicates. The file has no transcript or gene information;
    CADD uses VEP internally with ``--per_gene`` but the pre-computed whole-genome
    file only provides a single score per variant.

    Output schema when run through ``import_score`` with
    ``get_scores_config()["cadd"]``::

        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'cds_transcripts': array<struct{enst: str, ensg: str, gene_symbol: str}>
            'cadd_score': float64

        Key: ['locus', 'alleles']

    .. note::

        - Used the GRCh38-v1.7 version of CADD.
        - ``RawScore`` is renamed to ``cadd_score``; rows with undefined scores
          are filtered out.
        - Annotated with GENCODE v44 CDS-overlapping transcripts via
          ``GENCODE_V44_CDS_OVERLAP``. For each variant, ``cds_transcripts``
          contains the array of GENCODE v44 transcripts whose CDS exons overlap
          that locus (enst, ensg, gene_symbol). Variants outside any CDS have
          ``cds_transcripts = missing``.
        - No validation step needed: each (locus, alleles) pair is unique in the
          source file, so annotation is a simple locus-level join.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the CADD score and CDS transcript annotations.
    """
    ht = ht.annotate(
        locus=hl.locus(
            "chr" + ht["#Chrom"], hl.int(ht["Pos"]), reference_genome="GRCh38"
        ),
        alleles=[ht["Ref"], ht["Alt"]],
        cadd_score=hl.float(ht["RawScore"]),
    )
    ht = ht.filter(hl.is_defined(ht.cadd_score))

    # Annotate with GENCODE v44 CDS-overlapping transcripts.
    cds_ht = get_gencode_resource("v44", "cds_overlap").ht()
    ht = ht.annotate(cds_transcripts=cds_ht[ht.locus].cds_transcripts)

    return ht


def parse_gpn_msa(ht: hl.Table) -> hl.Table:
    """
    Parse the GPN-MSA score.

    Original file format::

        1    10065    C    A    -0.39
        1    10065    C    G    -2.76
        1    10065    C    T    -0.47

    Expected `ht` input schema::

        f0    f1       f2    f3    f4
        1     10065    C     A     -0.39
        1     10065    C     G     -2.76
        1     10065    C     T     -0.47

    Output schema when run through `import_score` with `get_scores_config()["gpn_msa"]`::

        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'gpn_msa_score': float64

        Key: ['locus', 'alleles']

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the GPN-MSA score.
    """
    ht = ht.annotate(
        locus=hl.locus("chr" + ht.f0, hl.int(ht.f1), reference_genome="GRCh38"),
        alleles=[ht.f2, ht.f3],
        gpn_msa_score=hl.float(ht.f4),
    )

    return ht


def parse_am_isoforms(ht: hl.Table) -> hl.Table:
    """
    Parse the AlphaMissense isoforms score.

    Original file format::

        # Copyright 2023 DeepMind Technologies Limited
        #
        # Licensed under CC BY-NC-SA 4.0 license
        transcript_id         protein_variant    am_pathogenicity    am_class
        ENST00000000442.11    M1A                0.2808              likely_benign
        ENST00000000442.11    M1R                0.3341              likely_benign
        ENST00000000442.11    M1N                0.5455              ambiguous

    Output schema when run through `import_score` with `get_scores_config()["am_isos"]`::

        Row fields:
            'enst': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'AM_score': float64
            'enst_orig': str

        Key: ['enst', 'aa_pos', 'aa_ref', 'aa_alt']

    .. note::

        - The Ensembl transcript ID is the Ensembl transcript ID from GENCODE
          version 32 (GRCh38).

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_AM.py) uses field name 'AM' for the
        score; this version uses 'AM_score' to match the AM_SCORE_FIELD constant.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the AlphaMissense isoforms score.
    """
    ht = ht.annotate(
        **{
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht.transcript_id.split("\.")[0],
            AA_POS_FIELD: hl.int(ht.protein_variant[1:-1]),
            AA_REF_FIELD: ht.protein_variant[0],
            AA_ALT_FIELD: ht.protein_variant[-1],
        },
        AM_score=hl.float(ht.am_pathogenicity),
        enst_orig=ht.transcript_id,
    )

    return ht


def parse_am_canonical(ht: hl.Table) -> hl.Table:
    """
    Parse the AlphaMissense canonical amino-acid substitution score.

    Uses ``AlphaMissense_aa_substitutions.tsv.gz`` — the protein-level file
    covering all possible single-aa substitutions for ~20k UniProt canonical
    isoforms (216M variants). Contains no genomic coordinates; keyed by
    UniProt accession + amino-acid substitution.

    Original file format (tab-separated, comment lines start with '#')::

        uniprot_id    protein_variant    am_pathogenicity    am_class
        A0A087X1C5    A2C                0.5495              ambiguous
        A0A087X1C5    A2D                0.6221              ambiguous
        A0A087X1C5    A2E                0.4088              likely_benign

    Output schema when run through `import_score` with `get_scores_config()["am_canonical"]`::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'AM_score': float64
            'consequence': str

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    .. note::

        - AlphaMissense uses UniProt 2021_02 (confirmed by Zenodo metadata).
        - ``protein_variant`` encodes ref + 1-based position + alt (e.g. "A2C").
          The position is extracted as ``aa_pos``; ref and alt as single characters.
        - The genomic-coordinates file (AlphaMissense_hg38.tsv.gz) is NOT used
          here because its transcript IDs are GENCODE v32, incompatible with the
          v39-based linker tables in this project.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the AlphaMissense canonical score.
    """
    pv = ht.protein_variant
    ht = ht.annotate(
        **{
            AA_REF_FIELD: pv[0],
            AA_POS_FIELD: hl.int(pv[1 : hl.len(pv) - 1]),
            AA_ALT_FIELD: pv[hl.len(pv) - 1],
            UNIPROT_ID_FIELD: ht.uniprot_id,
        },
        AM_score=hl.float(ht.am_pathogenicity),
        consequence=ht.am_class,
    )

    return ht


def parse_eve(ht: hl.Table) -> hl.Table:
    """
    Parse the EVE score from imported VCF rows.

    EVE VCFs contain codon-level alleles (trinucleotides, e.g. ``["GCC", "AAA"]``)
    rather than single-nucleotide variants. Protein-level information is extracted
    from the VCF INFO fields:

    - ``EVE``: the EVE score (float)
    - ``ProtMut``: ``{UniProtAccession}_{aa_ref}{aa_pos}{aa_alt}``
      (e.g. ``Q6TDP4_A68K``)
    - ``EnsTranscript``: Ensembl transcript ID(s), pipe-delimited

    Output schema when run through ``import_score`` with
    ``get_scores_config()["eve"]``::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'eve_score': float64
            'enst': str

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    .. note::

        - Multiple codon changes can encode the same amino acid substitution;
          these are deduplicated with ``distinct()``.
        - The VCF contig names use GRCh37-style format (e.g. ``1`` instead of
          ``chr1``) but coordinates are GRCh38; contig recoding is handled in
          the import config.
        - The EVE model is protein-level (one model per protein); genomic
          coordinates are not retained.

    :param ht: Rows Table from ``_import_eve_vcfs``.
    :return: A Hail Table with the EVE score.
    """
    prot_mut = ht.info.ProtMut
    mutation = prot_mut.split("_")[-1]
    ht = ht.annotate(
        **{
            EVE_STANDALONE_SCORE_FIELD: hl.float(ht.info.EVE),
            UNIPROT_ID_FIELD: prot_mut.split("_")[0],
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht.info.EnsTranscript.split("\\|", 2).first(),
            AA_REF_FIELD: mutation[0],
            AA_ALT_FIELD: mutation[hl.len(mutation) - 1],
            AA_POS_FIELD: hl.int(mutation[1 : hl.len(mutation) - 1]),
        },
    )
    # Multiple codon changes can encode the same AA change; deduplicate.
    ht = ht.key_by(UNIPROT_ID_FIELD, AA_POS_FIELD, AA_REF_FIELD, AA_ALT_FIELD)
    ht = ht.distinct()
    return ht


def _dbnsfp_locus_alleles(ht: hl.Table) -> hl.Table:
    """Add GRCh38 ``locus`` and ``alleles`` fields to a dbNSFP table.

    :param ht: dbNSFP Hail Table with ``#chr`` (str), ``pos(1-based)`` (int32),
        ``ref`` (str), ``alt`` (str) columns.
    :return: Table with ``locus`` and ``alleles`` fields added.
    """
    return ht.annotate(
        locus=hl.locus(
            "chr" + ht["#chr"],
            ht["pos(1-based)"],
            reference_genome="GRCh38",
        ),
        alleles=[ht.ref, ht.alt],
    )


def parse_dbnsfp4(ht: hl.Table) -> hl.Table:
    """
    Parse PrimateAI, M-CAP, MVP, and gMVP scores from dbNSFP 4.4a.

    Extracts four scores from the combined dbNSFP Hail Table:

    - **PrimateAI** (variant-level): ``PrimateAI_score`` (float64), ``PrimateAI_pred``
    - **M-CAP** (variant-level): ``M-CAP_score`` (float64), ``M-CAP_pred``
    - **MVP** (transcript-level): ``MVP_score`` (semicolon-delimited string)
    - **gMVP** (transcript-level): ``gMVP_score`` (semicolon-delimited string)

    The transcript-level scores (MVP, gMVP) are semicolon-delimited in dbNSFP,
    with one value per ``Ensembl_transcriptid`` entry. These are split and
    exploded to one row per transcript. Variant-level scores (PrimateAI, M-CAP)
    are carried along and repeated per transcript.

    Output schema when run through ``import_score`` with
    ``get_scores_config()["dbnsfp4"]``::

        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'enst': str
            'primateai_score': float64
            'mcap_score': float64
            'mvp_score': float64
            'gmvp_score': float64
            'PrimateAI_pred': str
            'mcap_pred': str

        Key: ['locus', 'alleles', 'enst']

    .. note::

        - PrimateAI (Sundaram et al. 2018) is a different model from
          PrimateAI-3D (Gao et al. 2023), which is imported separately as
          ``pai3d``.
        - GRCh38 coordinates are native in dbNSFP (``#chr`` / ``pos(1-based)``
          columns); no liftover needed.
        - Source: dbNSFP 4.4a combined HT.

    :param ht: dbNSFP 4.4a Hail Table.
    :return: A Hail Table with all four scores, keyed by variant + transcript.
    """
    ht = _dbnsfp_locus_alleles(ht)

    # Filter to rows that have at least one score defined.
    ht = ht.filter(
        hl.is_defined(ht.PrimateAI_score)
        | hl.is_defined(ht["M-CAP_score"])
        | hl.is_defined(ht.MVP_score)
        | hl.is_defined(ht.gMVP_score)
    )

    # Rename variant-level scores.
    ht = ht.annotate(
        **{
            PRIMATEAI_SCORE_FIELD: ht.PrimateAI_score,
            MCAP_SCORE_FIELD: ht["M-CAP_score"],
        },
        mcap_pred=ht["M-CAP_pred"],
    )

    # Explode transcript-level scores: pair each transcript with its MVP/gMVP
    # values, explode to one row per transcript.
    transcripts = ht.Ensembl_transcriptid.split(";")
    mvp_scores = ht.MVP_score.split(";")
    gmvp_scores = ht.gMVP_score.split(";")
    ht = ht.annotate(
        _triples=hl.zip(transcripts, mvp_scores, gmvp_scores, fill_missing=True)
    )
    ht = ht.explode("_triples")
    ht = ht.annotate(
        **{
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht._triples[0],
            MVP_SCORE_FIELD: hl.if_else(
                (ht._triples[1] == ".") | hl.is_missing(ht._triples[1]),
                hl.missing("float64"),
                hl.float(ht._triples[1]),
            ),
            GMVP_SCORE_FIELD: hl.if_else(
                (ht._triples[2] == ".") | hl.is_missing(ht._triples[2]),
                hl.missing("float64"),
                hl.float(ht._triples[2]),
            ),
        },
    )

    return ht
