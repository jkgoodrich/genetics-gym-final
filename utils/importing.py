"""Import and parse functions for missense variant scores."""

import logging
from typing import Any, Callable, Dict, List, Optional

import hail as hl

from resources.constants import (
    AA_ALT_FIELD,
    AA_POS_FIELD,
    AA_REF_FIELD,
    ENSEMBL_GENE_ID_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    ESM1B_SCORE_FIELD,
    ESM_1V_SCORE_FIELD,
    GENE_SYMBOL_FIELD,
    POLYPHEN_SCORE_FIELD,
    SCORE_FIELDS,
    SIFT_SCORE_FIELD,
    UNIPROT_ID_FIELD,
    UNIPROT_ISOFORM_FIELD,
)
from resources.resources import (
    AM_AA_SUBSTITUTIONS_PATH,
    AM_ISOFORMS_PATH,
    CADD_PATH,
    CPT_PATH,
    ESM1B_PATH,
    GENCODE_V44_CDS_OVERLAP,
    GPN_MSA_PATH,
    MISFIT_PATH,
    MPC,
    PHYLOP,
    POPEVE_PATH,
    PRIMATEAI3D_PATH,
    PROTEINMPNN,
    RASP,
    REVEL_PATH,
    UNIPROT_MAPPING_RESOURCES,
    VEP_ANNOTATED_CONTEXT,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_import")
logger.setLevel(logging.INFO)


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
            "select_fields": [
                "original_uniprot_isoform_id",
                UNIPROT_ID_FIELD,
                # uniprot_isoform is a key field after key_by — not re-selectable
                *SCORE_FIELDS["esm1b"],
            ],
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
                UNIPROT_ISOFORM_FIELD,
                "uniprot_version",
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
            "select_fields": [
                *SCORE_FIELDS["popeve"],
                "NP",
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
            "path": VEP_ANNOTATED_CONTEXT.path,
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
            # v4.1.1 HT is keyed by (locus, alleles, transcript); parse_mpc
            # renames 'transcript' -> 'enst' for consistency.
            "parse_func": parse_mpc,
        },
        "sift": {
            "path": VEP_ANNOTATED_CONTEXT.path,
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

    Original file format (example filename: O75030_LLR.txt.bgz):

        aa_alt    aa_pos    aa_ref    esm_score    uniprot
        A         1         M         -7.342       O75030
        C         1         M         -8.368       O75030
        D         1         M         -7.976       O75030

    Expected `ht` input format:

        aa_alt    aa_pos    aa_ref    esm_score    uniprot
        A         1         M         -7.342       O75030
        C         1         M         -8.368       O75030
        D         1         M         -7.976       O75030

    Output schema when run through `import_score` with `get_scores_config()["esm1b"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_isoform': str
            'original_uniprot_isoform_id': str
            'uniprot_id': str
            'esm1b': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_isoform']
        ----------------------------------------

    .. note::

        - This score includes values for all isoforms of the protein.
        - The Uniprot release used for this score was the 2021_04 release.
        - Only Swiss-Prot entries were included in this score, no TrEMBL.
        - The 'uniprot' field is the Uniprot isoform ID for all non-canonical isoforms,
          but the canonical isoform has the Uniprot ID without the isoform number.
        - The amino acid position is 1-based.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the ESM1b score.
    """
    # ESM1B was scored using the UniProt 2021_04 Swiss-Prot release.
    # Key the sprot HT to match ESM1B's raw 'uniprot' field format:
    #   - canonical isoforms: bare accession (e.g. "O75030")
    #   - non-canonical isoforms: full isoform ID (e.g. "O75030-2")
    uniprot_ht = UNIPROT_MAPPING_RESOURCES["2021_04"]["sprot"].ht()
    map_ht = uniprot_ht.key_by(
        esm1b_uniprot_id=hl.if_else(
            uniprot_ht.isoform_canonical,
            uniprot_ht.uniprot_id,
            hl.or_else(uniprot_ht.uniprot_isoform_id, uniprot_ht.uniprot_id),
        )
    ).cache()

    keyed_map = map_ht[ht.uniprot]
    ht = ht.annotate(
        **{
            UNIPROT_ID_FIELD: keyed_map.uniprot_id,
            UNIPROT_ISOFORM_FIELD: keyed_map.uniprot_isoform_id,
        },
        original_uniprot_isoform_id=ht.uniprot,
    )

    return ht


def parse_misfit(ht: hl.Table) -> hl.Table:
    """
    Parse the MisFit V1.5 score (``MisFit_V1.5_SNV.txt.gz``).

    V1.5 is a single tab-delimited file for all SNVs. Unlike the old per-protein
    format, all mapping information (UniprotID, TranscriptID, GeneID, Symbol) is
    embedded in the SNV file — no separate mapping file is needed.

    Input file format:

        Chrom    Pos          Ref    Alt    UniprotID    Symbol    GeneID             TranscriptID       Ensembl_protein_position    Uniprot_position    AA_ref    AA_alt    MisFit_D    MisFit_S
        1        171635928    C      A      Q99972       MYOC      ENSG00000034971    ENST00000037502    504                         504                 M         I         0.32643     0.000533739

    Output schema when run through `import_score` with `get_scores_config()["misfit"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_id': str
            'enst': str
            'uniprot_isoform': str
            'uniprot_version': str (nullable)
            'ensembl_version': str
            'MisFit_D': float64
            'MisFit_S': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_id']
        ----------------------------------------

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
    )

    # MisFit was scored using UniProt 2021_04 (both Swiss-Prot and TrEMBL).
    # All MisFit entries are canonical isoforms. Map bare uniprot_id to its
    # canonical isoform_id; fall back to bare accession if not found in HT.
    # Select only needed fields before union — sprot and trembl have schema
    # differences in protein_existence (int32 vs str) and features.start/end.
    _select = ["uniprot_id", "uniprot_isoform_id", "isoform_canonical"]
    uniprot_ht = (
        UNIPROT_MAPPING_RESOURCES["2021_04"]["sprot"]
        .ht()
        .select(*_select)
        .union(UNIPROT_MAPPING_RESOURCES["2021_04"]["trembl"].ht().select(*_select))
    )
    canonical_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("uniprot_id")
    ht = ht.annotate(
        **{
            UNIPROT_ISOFORM_FIELD: hl.coalesce(
                canonical_ht[ht[UNIPROT_ID_FIELD]].uniprot_isoform_id,
                ht[UNIPROT_ID_FIELD],
            )
        }
    )

    # Multiple genomic variants can map to the same amino acid substitution.
    # Confirmed that duplicate (aa_pos, aa_ref, aa_alt, uniprot_id) tuples
    # always have identical MisFit_D and MisFit_S values (6.4M dups, 0 differ).
    # Deduplicate on protein-level fields. Field names are pre-rename here;
    # import_score renames Uniprot_position/AA_ref/AA_alt afterward.
    ht = ht.key_by("Uniprot_position", "AA_ref", "AA_alt", UNIPROT_ID_FIELD)
    ht = ht.distinct()

    # Determine which UniProt release matches each protein's sequence length.
    # MisFit used Ensembl v104 protein sequences, selected in priority order:
    # (1) UniProt canonical isoform, (2) MANE Select, (3) Ensembl canonical.
    # Most match UniProt 2021_04; 61 match 2022_02; 26 match neither (partial
    # structural coverage — max_aa_pos < seq_len in both releases).
    _uni_select = ["uniprot_id", "isoform_canonical", "sequence"]
    seq_len_tables = {}
    for release in ["2021_04", "2022_02"]:
        sprot = UNIPROT_MAPPING_RESOURCES[release]["sprot"].ht().select(*_uni_select)
        trembl = UNIPROT_MAPPING_RESOURCES[release]["trembl"].ht().select(*_uni_select)
        uni = sprot.union(trembl)
        uni = uni.filter(uni.isoform_canonical)
        seq_len_tables[release] = uni.group_by("uniprot_id").aggregate(
            seq_len=hl.agg.max(hl.len(uni.sequence))
        )

    # Per-protein max aa_pos (field is still "Uniprot_position" pre-rename).
    protein_max = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht["Uniprot_position"])
    )
    protein_max = protein_max.annotate(
        len_2021_04=seq_len_tables["2021_04"][protein_max[UNIPROT_ID_FIELD]].seq_len,
        len_2022_02=seq_len_tables["2022_02"][protein_max[UNIPROT_ID_FIELD]].seq_len,
    )
    protein_max = protein_max.annotate(
        uniprot_version=(
            hl.case()
            .when(protein_max.max_aa_pos == protein_max.len_2021_04, "2021_04")
            .when(protein_max.max_aa_pos == protein_max.len_2022_02, "2022_02")
            .or_missing()
        )
    )
    version_map = protein_max.key_by(UNIPROT_ID_FIELD).select("uniprot_version")

    ht = ht.annotate(
        uniprot_version=version_map[ht[UNIPROT_ID_FIELD]].uniprot_version,
        ensembl_version=hl.literal("104"),
    )

    return ht


def parse_popeve(ht: hl.Table) -> hl.Table:
    """
    Parse the popEVE score.

    Original file format (example filename: NP_001310535.1.csv):

        mutant,gap frequency,popEVE,popped EVE,popped ESM-1v,EVE,ESM-1v
        M1A,0.751,-3.308,-2.907,-3.709,6.216,-3.254
        M1C,0.751,-3.473,-2.886,-4.06,6.078,-4.285
        M1D,0.751,-3.412,-2.896,-3.928,6.141,-3.826

    Expected `ht` input format:

        mutant    'gap frequency'    popEVE    'popped EVE'    'popped ESM-1v'    EVE      ESM-1v    filename
        M1A       0.751              -3.308    -2.907          -3.709             6.216    -3.254    gs://missense-scoring/popEVE_ukbb_20250312/NP_001310535.1.csv
        M1C       0.751              -3.473    -2.886          -4.06              6.078    -4.285    gs://missense-scoring/popEVE_ukbb_20250312/NP_001310535.1.csv
        M1D       0.751              -3.412    -2.896          -3.928             6.141    -3.826    gs://missense-scoring/popEVE_ukbb_20250312/NP_001310535.1.csv

    Output schema when run through `import_score` with `get_scores_config()["popeve"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'popEVE': float64
            'EVE': float64
            'ESM_1v': float64
            'NP': str
            'popped_EVE': float64
            'popped_ESM_1v': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt']
        ----------------------------------------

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

    `ht` input schema:

        ----------------------------------------
        Row fields:
            'uniprot': str
            'pdbid': str
            'variant': str
            'wt_nlf': float64
            'mt_nlf': float64
            'score_ml_fermi': float64
            'score_ml': float64
            'b_factors': float64
        ----------------------------------------
        Key: ['uniprot', 'variant']
        ----------------------------------------

    Output schema when run through `import_score` with `get_scores_config()["rasp"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_id': str
            'rasp_score': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_id']
        ----------------------------------------

    .. note::

        - The amino acid position is 1-based.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_rasp.py) uses field names
        'uniprot_aa_pos', 'uniprot_aa_ref', 'uniprot_aa_alt' instead of the
        standardized 'aa_pos', 'aa_ref', 'aa_alt'. It also calls
        naive_coalesce(50) before annotating. This version uses the standardized
        field names and relies on the import_score pipeline for coalescing.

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

    Original file format (example filename: TYRO_HUMAN.csv.gz):

        mutant,CPT1_score
        M1A,0.266730204583536
        M1R,0.2823860405594356
        M1N,0.4940127001804201

    Expected `ht` input schema:

        mutant    CPT1_score            filename
        M1A       0.266730204583536     gs://missense-scoring/cpt_all/TYRO_HUMAN.csv.gz
        M1R       0.2823860405594356    gs://missense-scoring/cpt_all/TYRO_HUMAN.csv.gz
        M1N       0.4940127001804201    gs://missense-scoring/cpt_all/TYRO_HUMAN.csv.gz

    Output schema when run through `import_score` with `get_scores_config()["cpt"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_entry': str
            'cpt1_score': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_entry']
        ----------------------------------------

    .. note::

        - The amino acid position is 1-based.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_cpt.py) was an empty file. This
        implementation comes from genetics_gym_cleaned.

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


def parse_proteinmpnn(ht: hl.Table, af2_path: str) -> hl.Table:
    """
    Parse the ProteinMPNN score.

    `ht` input schema:

        ----------------------------------------
        Row fields:
            'AF_structure_name': str
            'uniprot': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'ref_log_p': float64
            'alt_log_p': float64
            'proteinmpnn_llr': float64
        ----------------------------------------
        Key: ['uniprot', 'aa_pos', 'aa_ref', 'aa_alt']
        ----------------------------------------

    `af2_path` input schema:

        ----------------------------------------
        Row fields:
            'uniprot_isoform': str
            'uniprot_id': str
        ----------------------------------------
        Key: ['uniprot_id']
        ----------------------------------------

    Output schema when run through `import_score` with `get_scores_config()["proteinmpnn"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_id': str
            'proteinmpnn_llr': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_id']
        ----------------------------------------

    .. note::

        - The amino acid position is 1-based.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_proteinmpnn.py) uses a join() with
        the af2 table (keyed by 'uniprot'), then re-keys by ('uniprot_isoform',
        'aa_pos', 'aa_ref', 'aa_alt') and selects nothing (keeping only keys).
        This version uses annotate() with an index lookup to add the
        uniprot_isoform field, then renames 'uniprot' to 'uniprot_id'.

    :param ht: The Hail Table to parse.
    :param af2_path: The path to the AlphaFold2 mapping of Uniprot IDs to isoforms.
    :return: A Hail Table with the ProteinMPNN score.
    """
    af2_ht = hl.read_table(af2_path)
    ht = ht.annotate(**{UNIPROT_ISOFORM_FIELD: af2_ht[ht.uniprot].uniprot_isoform})

    return ht


def parse_revel(ht: hl.Table) -> hl.Table:
    """
    Parse the REVEL score.

    Original file format:

        chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid
        1,35142,35142,G,A,T,M,0.027,ENST00000417324
        1,35142,35142,G,C,T,R,0.035,ENST00000417324
        1,35142,35142,G,T,T,K,0.043,ENST00000417324

    Output schema when run through `import_score` with `get_scores_config()["revel"]`:

        ----------------------------------------
        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'enst': str
            'revel': float64
        ----------------------------------------
        Key: ['locus', 'alleles', 'enst']
        ----------------------------------------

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

    Full input file columns (tab-separated .txt.gz), 12 columns:

        chr, pos, non_flipped_ref, non_flipped_alt, gene_name,
        change_position_1based, ref_aa, alt_aa, score_PAI3D,
        percentile_PAI3D, refseq, prediction

    Where:
        - ``gene_name``: Ensembl canonical transcript ID (e.g. ``ENST00000335137.4``)
        - ``change_position_1based``: 1-based amino acid position
        - ``ref_aa`` / ``alt_aa``: reference / alternative amino acid
        - ``score_PAI3D``: pathogenicity score
        - ``percentile_PAI3D``: genome-wide percentile

    Output schema when run through `import_score` with `get_scores_config()["pai3d"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'enst': str
            'score_PAI3D': float64
            'percentile_PAI3D': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'enst']
        ----------------------------------------

    .. note::

        Multiple genomic SNVs can encode the same amino acid change (e.g., two
        different single-nucleotide changes in the same codon). These are
        deduplicated by grouping on the AA-level key and averaging
        ``score_PAI3D`` and ``percentile_PAI3D`` across genomic duplicates.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_pai3d.py) keyed by
        ``[locus, alleles, enst]`` (genomic level) from a pre-processed
        8-column file. This version keys at the amino-acid substitution level
        using the full 12-column raw file and deduplicates across genomic
        synonyms. min_partitions changed from 100 → 1000.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the PAI3D score, keyed by ``[aa_pos, aa_ref, aa_alt, enst]``.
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
    # Average scores across genomic duplicates (scores are typically identical
    # since PAI3D models protein-level effects).
    ht = ht.group_by(
        AA_POS_FIELD, AA_REF_FIELD, AA_ALT_FIELD, ENSEMBL_TRANSCRIPT_ID_FIELD
    ).aggregate(
        score_PAI3D=hl.agg.mean(ht.score_PAI3D),
        percentile_PAI3D=hl.agg.mean(ht.percentile_PAI3D),
    )
    return ht


def parse_polyphen(ht: hl.Table) -> hl.Table:
    """
    Parse the Polyphen score.

    Output schema:

        ----------------------------------------
        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'enst': str
            'ensg': str
            'gene_symbol': str
            'polyphen_score': float64
        ----------------------------------------
        Key: ['locus', 'alleles', 'enst']
        ----------------------------------------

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

    Output schema:

        ----------------------------------------
        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'enst': str
            'ensg': str
            'gene_symbol': str
            'sift_score': float64
        ----------------------------------------
        Key: ['locus', 'alleles', 'enst']
        ----------------------------------------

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

    Output schema:

        ----------------------------------------
        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'enst': str
            'mpc': float64
        ----------------------------------------
        Key: ['locus', 'alleles', 'enst']
        ----------------------------------------

    The v4.1.1 MPC HT (gs://gcp-public-data--gnomad/papers/2026-rmc/) is keyed by
    (locus, alleles, transcript) and uses the field name 'transcript' instead of
    the project-standard 'enst'. This function renames it for consistency.

    Schema: locus (Locus GRCh38), alleles (Array[str]), transcript (str), mpc (float64)
    """
    return ht.rename({"transcript": ENSEMBL_TRANSCRIPT_ID_FIELD})


def parse_cadd(ht: hl.Table) -> hl.Table:
    """
    Parse the CADD score.

    Original file format:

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
    cds_ht = GENCODE_V44_CDS_OVERLAP.ht()
    ht = ht.annotate(cds_transcripts=cds_ht[ht.locus].cds_transcripts)

    return ht


def parse_gpn_msa(ht: hl.Table) -> hl.Table:
    """
    Parse the GPN-MSA score.

    Original file format:

        1    10065    C    A    -0.39
        1    10065    C    G    -2.76
        1    10065    C    T    -0.47

    Expected `ht` input schema:

        f0    f1       f2    f3    f4
        1     10065    C     A     -0.39
        1     10065    C     G     -2.76
        1     10065    C     T     -0.47

    Output schema when run through `import_score` with `get_scores_config()["gpn_msa"]`:

        ----------------------------------------
        Row fields:
            'locus': locus<GRCh38>
            'alleles': array<str>
            'gpn_msa_score': float64
        ----------------------------------------
        Key: ['locus', 'alleles']
        ----------------------------------------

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

    Original file format:

        # Copyright 2023 DeepMind Technologies Limited
        #
        # Licensed under CC BY-NC-SA 4.0 license
        transcript_id         protein_variant    am_pathogenicity    am_class
        ENST00000000442.11    M1A                0.2808              likely_benign
        ENST00000000442.11    M1R                0.3341              likely_benign
        ENST00000000442.11    M1N                0.5455              ambiguous

    Output schema when run through `import_score` with `get_scores_config()["am_isos"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'enst': str
            'AM_score': float64
            'enst_orig': str
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'enst']
        ----------------------------------------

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
            AA_POS_FIELD: hl.int(ht.protein_variant[1:-1]),
            AA_REF_FIELD: ht.protein_variant[0],
            AA_ALT_FIELD: ht.protein_variant[-1],
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht.transcript_id.split("\.")[0],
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

    Original file format (tab-separated, comment lines start with '#'):

        uniprot_id    protein_variant    am_pathogenicity    am_class
        A0A087X1C5    A2C                0.5495              ambiguous
        A0A087X1C5    A2D                0.6221              ambiguous
        A0A087X1C5    A2E                0.4088              likely_benign

    Output schema when run through `import_score` with `get_scores_config()["am_canonical"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_id': str
            'AM_score': float64
            'consequence': str
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_id']
        ----------------------------------------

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
