import argparse
import logging
from typing import Any, Callable, Dict, List, Optional

import hail as hl

from resources.constants import (
    AA_ALT_FIELD,
    AA_POS_FIELD,
    AA_REF_FIELD,
    AM_SCORE_FIELD,
    ENSEMBL_GENE_ID_FIELD,
    ENSEMBL_PROTEIN_ID_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    ESM1B_SCORE_FIELD,
    ESM_1V_SCORE_FIELD,
    GENE_SYMBOL_FIELD,
    KEY_GROUPS,
    PAI3D_SCORE_FIELD,
    PHYLOP_SCORE_FIELD,
    POLYPHEN_SCORE_FIELD,
    POPEVE_SCORE_FIELD,
    SCORE_FIELDS,
    SCORE_KEY_GROUPS,
    SIFT_SCORE_FIELD,
    UNIPROT_ENTRY_FIELD,
    UNIPROT_ID_FIELD,
    UNIPROT_ISOFORM_FIELD,
)
from resources.resources import (
    AF2_UNIPROT_ISOFORM_MAPPING,
    AM_AA_SUBSTITUTIONS_PATH,
    AM_HG38_PATH,
    AM_ISOFORMS_PATH,
    CADD_PATH,
    VEP_ANNOTATED_CONTEXT,
    CPT_PATH,
    ESM1B_PATH,
    GENCODE_V44_CDS_OVERLAP,
    GENCODE_V44_GTF_PATH,
    GPN_MSA_PATH,
    MISFIT_MAPPING_PATH,
    MISFIT_PATH,
    MPC,
    PHYLOP,
    POPEVE_PATH,
    PRIMATEAI3D_PATH,
    PROTEINMPNN,
    RASP,
    REVEL_PATH,
    GENCODE_V38_TRANSLATIONS,
    UNIPROT_MAPPING_RESOURCES,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_missense_scores_import")
logger.setLevel(logging.INFO)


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


def validate_esm1b_uniprot_mapping(esm1b_ht: hl.Table) -> hl.Table:
    """
    Validate the ESM1B UniProt isoform mapping by comparing sequence lengths.

    For each unique ESM1B protein, the max amino acid position is used as a proxy
    for sequence length and compared against the sequence length from the UniProt
    2021_04 sprot HT (the release used for ESM1B scoring). The sprot HT is keyed
    to match ESM1B's raw ``uniprot`` field format (bare accession for canonical,
    full isoform ID for non-canonical), the same keying used in ``parse_esm1b``.

    Output schema:

        ----------------------------------------
        Row fields:
            'original_uniprot_isoform_id': str
            'uniprot_isoform': str
            'uniprot_id': str
            'max_aa_pos': int32
            'resolved': bool
            'uniprot_seq_len': int32
            'uniprot_found': bool
            'seq_len_match': bool
        ----------------------------------------
        Key: ['original_uniprot_isoform_id']
        ----------------------------------------

    :param esm1b_ht: ESM1B Hail Table after ``parse_esm1b``, containing
        ``original_uniprot_isoform_id``, ``uniprot_isoform``, ``uniprot_id``,
        and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``original_uniprot_isoform_id``.
    """
    # Summarize per-protein: max aa_pos and the mapped uniprot_id / isoform.
    protein_ht = esm1b_ht.group_by(
        "original_uniprot_isoform_id",
    ).aggregate(
        max_aa_pos=hl.agg.max(esm1b_ht[AA_POS_FIELD]),
        **{
            UNIPROT_ISOFORM_FIELD: hl.agg.take(esm1b_ht[UNIPROT_ISOFORM_FIELD], 1)[0],
            UNIPROT_ID_FIELD: hl.agg.take(esm1b_ht[UNIPROT_ID_FIELD], 1)[0],
        },
    )

    # Key the sprot HT to match ESM1B's original_uniprot_isoform_id format:
    #   canonical → bare accession, non-canonical → full isoform ID.
    # This is the same keying used in parse_esm1b.
    uniprot_ht = UNIPROT_MAPPING_RESOURCES["2021_04"]["sprot"].ht()
    map_ht = uniprot_ht.key_by(
        esm1b_uniprot_id=hl.if_else(
            uniprot_ht.isoform_canonical,
            uniprot_ht.uniprot_id,
            hl.or_else(uniprot_ht.uniprot_isoform_id, uniprot_ht.uniprot_id),
        )
    ).select("sequence")

    protein_ht = protein_ht.annotate(
        resolved=~protein_ht.original_uniprot_isoform_id.contains("-"),
        uniprot_seq_len=hl.len(
            map_ht[protein_ht.original_uniprot_isoform_id].sequence
        ),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )

    return protein_ht.key_by("original_uniprot_isoform_id")


def log_uniprot_validation_summary(
    ht: hl.Table,
    score_name: str,
    query_reasons: bool = False,
) -> None:
    """
    Log summary statistics from a UniProt isoform mapping validation table.

    Works with the output of ``validate_esm1b_uniprot_mapping``,
    ``validate_misfit_uniprot_mapping``, or ``validate_rasp_uniprot_mapping``
    (any table with ``resolved``, ``uniprot_found``, and ``seq_len_match`` boolean
    fields, keyed by a UniProt accession field).

    :param ht: Validation Hail Table.
    :param score_name: Name of the score (used in log messages).
    :param query_reasons: If True, query the UniProt API for problematic entries
        (not found or sequence length mismatch) and annotate with status information
        explaining why they may not match (deleted, merged, sequence updated, etc.).
        Requires network access and adds one API call per unique problematic ID.
    """
    # Single aggregation pass for all validation counts.
    # ESM1b's 'resolved' expression is serialized as Int32 by Hail 0.2.134 during
    # the key_by shuffle. Compare against 1 (works for both Boolean and Int32).
    has_gencode_v38 = "gencode_v38_match" in ht.row
    agg_exprs = dict(
        n_total=hl.agg.count(),
        n_resolved=hl.agg.count_where(ht.resolved == 1),
        n_found=hl.agg.count_where(ht.uniprot_found),
        n_match=hl.agg.count_where(ht.uniprot_found & ht.seq_len_match),
        n_mismatch=hl.agg.count_where(ht.uniprot_found & ~ht.seq_len_match),
        n_not_found=hl.agg.count_where(~ht.uniprot_found),
    )
    if has_gencode_v38:
        agg_exprs["n_gencode_v38_found"] = hl.agg.count_where(
            hl.is_defined(ht.gencode_v38_seq_len)
        )
        agg_exprs["n_gencode_v38_match"] = hl.agg.count_where(ht.gencode_v38_match)

    counts = ht.aggregate(hl.struct(**agg_exprs))

    logger.info(f"{score_name} UniProt mapping validation summary:")
    logger.info(f"  Total proteins:             {counts.n_total}")
    logger.info(f"  Resolved bare → isoform ID: {counts.n_resolved}")
    logger.info(f"  Found in UniProt HT:        {counts.n_found}")
    logger.info(f"  Sequence length match:      {counts.n_match}")
    logger.info(f"  Sequence length mismatch:   {counts.n_mismatch}")
    logger.info(f"  Not found in UniProt HT:    {counts.n_not_found}")
    if has_gencode_v38:
        logger.info(f"  GENCODE v38 found (by enst):{counts.n_gencode_v38_found}")
        logger.info(f"  GENCODE v38 length match:   {counts.n_gencode_v38_match}")

    has_problems = counts.n_mismatch > 0 or counts.n_not_found > 0

    if has_problems:
        problematic_ht = ht.filter(
            ~ht.uniprot_found
            | (ht.uniprot_found & ~ht.seq_len_match)
        )

        if query_reasons:
            # Lazy import to avoid load-time dependency on requests/linker modules.
            # 'linkers/' is zipped from data_preprocessing/ so it sits at the top
            # level of pyfiles.zip alongside 'resources/' and 'gnomad/'.
            from linkers.make_uniprot_isoform_map import (
                _collect_reasons_for_ids,
                _create_reasons_table,
            )

            problematic_ht = problematic_ht.cache()
            key_field = list(problematic_ht.key)[0]
            # CPT is keyed by uniprot_entry (entry name, e.g. "TYRO_HUMAN"), but the
            # UniProt API requires accession IDs. If uniprot_id is a non-key row field,
            # use it for API queries instead.
            row_fields = list(problematic_ht.row)
            api_id_field = (
                "uniprot_id"
                if "uniprot_id" in row_fields and "uniprot_id" != key_field
                else key_field
            )
            logger.info(
                f"Querying UniProt API for {problematic_ht.count()} problematic "
                f"{score_name} entries (field: {api_id_field})..."
            )
            reasons = _collect_reasons_for_ids(problematic_ht[api_id_field])
            reasons_ht = _create_reasons_table(reasons, api_id_field)

            problematic_ht = problematic_ht.annotate(
                uniprot_status=reasons_ht[problematic_ht[api_id_field]]
            )

        score_key = score_name.lower().replace(" ", "_")
        problematic_ht = problematic_ht.checkpoint(
            f"gs://gnomad-julia/genetics_gym/vsm_validation/{score_key}_problematic.ht",
            overwrite=True,
        )

        if counts.n_mismatch > 0:
            msg = f"{score_name}: sequence length mismatches — possible wrong isoform mapping"
            if query_reasons:
                msg += " (with UniProt status)"
            logger.warning(f"{msg}:")
            problematic_ht.filter(
                problematic_ht.uniprot_found & ~problematic_ht.seq_len_match
            ).show()

        if counts.n_not_found > 0:
            msg = f"{score_name}: proteins not found in UniProt HT"
            if query_reasons:
                msg += " (with UniProt status)"
            logger.warning(f"{msg}:")
            problematic_ht.filter(~problematic_ht.uniprot_found).show()


def validate_misfit_uniprot_mapping(misfit_ht: hl.Table) -> hl.Table:
    """
    Validate the MisFit UniProt isoform mapping by comparing sequence lengths.

    For each unique MisFit protein, the max amino acid position is used as a proxy
    for sequence length and compared against:
    1. UniProt 2021_04 canonical sequence length (primary mapping release).
    2. GENCODE v38 (Ensembl v104) translation sequence length (the Ensembl release
       MisFit used for gene/transcript selection).

    Output schema:

        ----------------------------------------
        Row fields:
            'uniprot_id': str
            'uniprot_isoform': str
            'enst': str
            'max_aa_pos': int32
            'resolved': bool
            'uniprot_seq_len': int32
            'uniprot_found': bool
            'seq_len_match': bool
            'gencode_v38_seq_len': int32
            'gencode_v38_match': bool
        ----------------------------------------
        Key: ['uniprot_id']
        ----------------------------------------

    :param misfit_ht: MisFit Hail Table after ``parse_misfit``, containing
        ``uniprot_id``, ``uniprot_isoform``, ``enst``, and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_id``.
    """
    # Summarize per-protein: max aa_pos, resolved isoform ID, and enst.
    protein_ht = misfit_ht.group_by(
        UNIPROT_ID_FIELD,
        UNIPROT_ISOFORM_FIELD,
        ENSEMBL_TRANSCRIPT_ID_FIELD,
    ).aggregate(max_aa_pos=hl.agg.max(misfit_ht[AA_POS_FIELD]))

    # MisFit uses both sprot and trembl from UniProt 2021_04.
    # Select only needed fields before union — sprot and trembl have schema
    # differences in protein_existence (int32 vs str) and features.start/end.
    _select = ["uniprot_id", "uniprot_isoform_id", "isoform_canonical", "sequence"]
    uniprot_ht = UNIPROT_MAPPING_RESOURCES["2021_04"]["sprot"].ht().select(*_select).union(
        UNIPROT_MAPPING_RESOURCES["2021_04"]["trembl"].ht().select(*_select)
    )
    canonical_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("uniprot_id")

    # GENCODE v38 (Ensembl v104) translations — protein sequences keyed by enst.
    gencode_v38 = GENCODE_V38_TRANSLATIONS.ht().key_by("enst")

    protein_ht = protein_ht.annotate(
        # Whether parse_misfit resolved a bare accession to a canonical isoform ID.
        resolved=(
            protein_ht[UNIPROT_ID_FIELD] != protein_ht[UNIPROT_ISOFORM_FIELD]
        ),
        # Sequence length of the matched UniProt entry.
        uniprot_seq_len=hl.len(
            canonical_ht[protein_ht[UNIPROT_ID_FIELD]].sequence
        ),
        # Sequence length from GENCODE v38 translation (matched by enst).
        gencode_v38_seq_len=hl.len(
            gencode_v38[protein_ht[ENSEMBL_TRANSCRIPT_ID_FIELD]].sequence
        ),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
        gencode_v38_match=protein_ht.max_aa_pos == protein_ht.gencode_v38_seq_len,
    )

    return protein_ht.key_by(UNIPROT_ID_FIELD)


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
    uniprot_ht = UNIPROT_MAPPING_RESOURCES["2021_04"]["sprot"].ht().select(*_select).union(
        UNIPROT_MAPPING_RESOURCES["2021_04"]["trembl"].ht().select(*_select)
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


def validate_popeve(popeve_ht: hl.Table) -> hl.Table:
    """
    Validate the popEVE import by computing per-protein coverage statistics.

    Unlike other scores, popEVE uses RefSeq NP protein IDs rather than UniProt
    accessions, so no sequence-length check against a UniProt HT is possible.
    Instead, this groups by ``NP`` and returns variant counts and amino acid
    position ranges so coverage can be assessed visually.

    :param popeve_ht: The popEVE Hail Table (as read from the checkpoint).
    :return: A protein-level Hail Table keyed by NP protein ID.
    """
    protein_ht = popeve_ht.group_by("NP").aggregate(
        n_variants=hl.agg.count(),
        n_missing_score=hl.agg.count_where(
            hl.is_missing(popeve_ht[POPEVE_SCORE_FIELD])
        ),
        min_aa_pos=hl.agg.min(popeve_ht[AA_POS_FIELD]),
        max_aa_pos=hl.agg.max(popeve_ht[AA_POS_FIELD]),
    )
    return protein_ht.key_by("NP")


def log_popeve_validation_summary(
    validation_ht: hl.Table, score_name: str
) -> None:
    """
    Log coverage statistics from the popEVE validation table.

    :param validation_ht: Protein-level validation HT (output of
        ``validate_popeve``).
    :param score_name: Name of the score (used in log messages).
    """
    validation_ht = validation_ht.cache()
    n_proteins = validation_ht.count()
    stats = validation_ht.aggregate(
        hl.struct(
            total_variants=hl.agg.sum(validation_ht.n_variants),
            proteins_with_missing=hl.agg.count_where(
                validation_ht.n_missing_score > 0
            ),
            global_max_aa_pos=hl.agg.max(validation_ht.max_aa_pos),
        )
    )
    logger.info(f"{score_name} coverage validation summary:")
    logger.info(f"  Total proteins (NP IDs):     {n_proteins}")
    logger.info(f"  Total variants:              {stats.total_variants}")
    logger.info(f"  Proteins with missing score: {stats.proteins_with_missing}")
    logger.info(f"  Global max aa_pos:           {stats.global_max_aa_pos}")

    if stats.proteins_with_missing > 0:
        logger.warning(f"{score_name}: proteins with missing score values:")
        validation_ht.filter(validation_ht.n_missing_score > 0).show()


def validate_popeve_by_sequence(popeve_ht: hl.Table) -> hl.Table:
    """
    Validate the popEVE import by reconstructing per-NP protein amino acid
    sequences and matching against all UniProt 2021_02 isoforms (canonical
    and non-canonical).

    For each unique NP protein ID, the amino acid sequence is reconstructed
    from the imported data by collecting one ``aa_ref`` per ``aa_pos``,
    sorting by position, and joining the residue characters. Each
    reconstructed sequence is then looked up in the full UniProt 2021_02
    sprot + trembl HT (keyed by ``sequence``, all isoforms included).

    .. note::

        The exact UniProt release corresponding to popEVE's RefSeq NP
        proteins is not known. UniProt 2021_02 is used here for consistency
        with the other sequence validators. If match rates are low, try
        other available releases.

    Output schema:

        ----------------------------------------
        Row fields:
            'NP': str
            'max_aa_pos': int32
            'reconstructed_sequence': str
            'matched_uniprot_id': str
            'matched_is_canonical': bool
            'uniprot_matched': bool
        ----------------------------------------
        Key: ['NP']
        ----------------------------------------

    :param popeve_ht: The popEVE Hail Table (as read from the checkpoint).
    :return: A protein-level Hail Table keyed by ``NP``.
    """
    # Step 1: deduplicate to one aa_ref per (NP, aa_pos).
    pos_ht = popeve_ht.group_by("NP", AA_POS_FIELD).aggregate(
        aa_ref=hl.agg.take(popeve_ht[AA_REF_FIELD], 1)[0]
    )

    # Step 2: per NP, collect (pos, ref) pairs, sort, join into sequence.
    protein_ht = pos_ht.group_by("NP").aggregate(
        pairs=hl.agg.collect(
            hl.struct(pos=pos_ht[AA_POS_FIELD], ref=pos_ht.aa_ref)
        )
    )
    protein_ht = protein_ht.annotate(
        max_aa_pos=hl.max(protein_ht.pairs.map(lambda x: x.pos)),
        reconstructed_sequence=hl.str("").join(
            hl.sorted(protein_ht.pairs, key=lambda x: x.pos).map(lambda x: x.ref)
        ),
    ).drop("pairs")

    # Step 3: build UniProt 2021_02 sequence lookup (all isoforms).
    _select = ["uniprot_id", "isoform_canonical", "sequence"]
    uniprot_ht = (
        UNIPROT_MAPPING_RESOURCES["2021_02"]["sprot"].ht().select(*_select).union(
            UNIPROT_MAPPING_RESOURCES["2021_02"]["trembl"].ht().select(*_select)
        )
    ).key_by("sequence")

    # Step 4: look up reconstructed sequence -> UniProt accession + canonical flag.
    matched = uniprot_ht[protein_ht.reconstructed_sequence]
    protein_ht = protein_ht.annotate(
        matched_uniprot_id=matched.uniprot_id,
        matched_is_canonical=matched.isoform_canonical,
    )
    protein_ht = protein_ht.annotate(
        uniprot_matched=hl.is_defined(protein_ht.matched_uniprot_id)
    )
    return protein_ht.key_by("NP")


def log_popeve_sequence_validation_summary(
    validation_ht: hl.Table, score_name: str
) -> None:
    """
    Log results from the popEVE sequence-based UniProt validation.

    :param validation_ht: Protein-level validation HT (output of
        ``validate_popeve_by_sequence``).
    :param score_name: Name of the score (used in log messages).
    """
    validation_ht = validation_ht.cache()
    n_proteins = validation_ht.count()
    stats = validation_ht.aggregate(
        hl.struct(
            n_matched=hl.agg.count_where(validation_ht.uniprot_matched),
            n_matched_canonical=hl.agg.count_where(
                validation_ht.uniprot_matched & validation_ht.matched_is_canonical
            ),
            n_matched_non_canonical=hl.agg.count_where(
                validation_ht.uniprot_matched & ~validation_ht.matched_is_canonical
            ),
            n_unmatched=hl.agg.count_where(~validation_ht.uniprot_matched),
        )
    )

    logger.info(f"{score_name} sequence -> UniProt validation summary (all isoforms):")
    logger.info(f"  Total proteins (NP IDs):       {n_proteins}")
    logger.info(f"  Matched in UniProt 2021_02:    {stats.n_matched}")
    logger.info(f"    of which canonical:          {stats.n_matched_canonical}")
    logger.info(f"    of which non-canonical:      {stats.n_matched_non_canonical}")
    logger.info(f"  Not matched:                   {stats.n_unmatched}")

    if stats.n_unmatched > 0:
        logger.warning(f"{score_name}: NP proteins with no UniProt sequence match:")
        validation_ht.filter(~validation_ht.uniprot_matched).show(50)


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


def validate_rasp_uniprot_mapping(rasp_ht: hl.Table) -> hl.Table:
    """
    Validate the RaSP UniProt mapping by comparing sequence lengths.

    For each unique RaSP protein, the max amino acid position is used as a proxy
    for sequence length and compared against the sequence length from the combined
    UniProt 2021_02 sprot + trembl HT (the release used for AlphaFold2 DB v2,
    which RaSP structures are based on). AlphaFold v2 includes both Swiss-Prot and
    TrEMBL entries. A match confirms the correct protein was identified.

    Unlike ESM1b and MisFit, RaSP uses bare UniProt accessions with no isoform
    resolution — ``resolved`` is always ``False``.

    .. note::

        Some large proteins (e.g. >1400 residues) will show sequence length
        mismatches because AlphaFold v2 has a ~1400 residue prediction limit.
        These are expected and not indicative of wrong mappings.

    Output schema:

        ----------------------------------------
        Row fields:
            'uniprot_id': str
            'max_aa_pos': int32
            'resolved': bool
            'uniprot_seq_len': int32
            'uniprot_found': bool
            'seq_len_match': bool
        ----------------------------------------
        Key: ['uniprot_id']
        ----------------------------------------

    :param rasp_ht: RaSP Hail Table after ``parse_rasp``, containing
        ``uniprot_id`` and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_id``.
    """
    protein_ht = rasp_ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(rasp_ht[AA_POS_FIELD])
    )

    # RaSP uses AlphaFold2 DB v2, which includes both Swiss-Prot and TrEMBL from
    # UniProt 2021_02. Select only needed fields before union to avoid schema
    # differences (protein_existence int32 vs str, features.start/end int32 vs str).
    _select = ["uniprot_id", "isoform_canonical", "sequence"]
    uniprot_ht = UNIPROT_MAPPING_RESOURCES["2021_02"]["sprot"].ht().select(*_select).union(
        UNIPROT_MAPPING_RESOURCES["2021_02"]["trembl"].ht().select(*_select)
    )
    canonical_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("uniprot_id")

    protein_ht = protein_ht.annotate(
        # RaSP uses bare accessions directly — no isoform resolution.
        resolved=hl.bool(False),
        uniprot_seq_len=hl.len(canonical_ht[protein_ht[UNIPROT_ID_FIELD]].sequence),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )

    return protein_ht.key_by(UNIPROT_ID_FIELD)


def validate_proteinmpnn_uniprot_mapping(proteinmpnn_ht: hl.Table) -> hl.Table:
    """
    Validate the ProteinMPNN UniProt mapping by comparing sequence lengths.

    For each unique ProteinMPNN protein, the max amino acid position is used as a
    proxy for sequence length and compared against the sequence length from the
    combined UniProt 2021_02 sprot + trembl HT (the release used for AlphaFold2 DB
    v2, which ProteinMPNN structures are based on). ProteinMPNN uses bare UniProt
    accessions with no isoform resolution — ``resolved`` is always ``False``.

    .. note::

        Some large proteins (>1400 residues) will show sequence length mismatches
        because AlphaFold v2 has a ~1400 residue prediction limit. These are
        expected and not indicative of wrong mappings.

    Output schema:

        ----------------------------------------
        Row fields:
            'uniprot_id': str
            'max_aa_pos': int32
            'resolved': bool
            'uniprot_seq_len': int32
            'uniprot_found': bool
            'seq_len_match': bool
        ----------------------------------------
        Key: ['uniprot_id']
        ----------------------------------------

    :param proteinmpnn_ht: ProteinMPNN Hail Table, containing ``uniprot_id`` and
        ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_id``.
    """
    protein_ht = proteinmpnn_ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(proteinmpnn_ht[AA_POS_FIELD])
    )

    # ProteinMPNN uses AlphaFold2 DB v2, which includes both Swiss-Prot and TrEMBL
    # from UniProt 2021_02. Select only needed fields before union to avoid schema
    # differences (protein_existence int32 vs str, features.start/end int32 vs str).
    _select = ["uniprot_id", "isoform_canonical", "sequence"]
    uniprot_ht = UNIPROT_MAPPING_RESOURCES["2021_02"]["sprot"].ht().select(*_select).union(
        UNIPROT_MAPPING_RESOURCES["2021_02"]["trembl"].ht().select(*_select)
    )
    canonical_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("uniprot_id")

    protein_ht = protein_ht.annotate(
        # ProteinMPNN uses bare accessions directly — no isoform resolution.
        resolved=hl.bool(False),
        uniprot_seq_len=hl.len(canonical_ht[protein_ht[UNIPROT_ID_FIELD]].sequence),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )

    return protein_ht.key_by(UNIPROT_ID_FIELD)


def validate_cpt_uniprot_mapping(cpt_ht: hl.Table) -> hl.Table:
    """
    Validate the CPT UniProt mapping by comparing sequence lengths.

    CPT files are named by UniProt entry name (e.g., TYRO_HUMAN.csv.gz), so the
    ``uniprot_entry`` field contains entry names rather than accession IDs. This
    function looks up by ``entry_name`` in the UniProt 2022_02 sprot + trembl HT
    (the closest available release to CPT's May 2022 download). The resolved
    ``uniprot_id`` accession is included as a non-key field to support
    ``--query-reasons`` API lookups.

    .. note::

        The exact UniProt release used for CPT is undocumented. 2022_02 is used
        as the closest available release to the May 2022 download date. If
        2022_01 is later available in ``UNIPROT_MAPPING_RESOURCES``, prefer it.

    Output schema:

        ----------------------------------------
        Row fields:
            'uniprot_entry': str
            'uniprot_id': str
            'max_aa_pos': int32
            'resolved': bool
            'uniprot_seq_len': int32
            'uniprot_found': bool
            'seq_len_match': bool
        ----------------------------------------
        Key: ['uniprot_entry']
        ----------------------------------------

    :param cpt_ht: CPT Hail Table after ``parse_cpt``, containing ``uniprot_entry``
        and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_entry``.
    """
    protein_ht = cpt_ht.group_by(UNIPROT_ENTRY_FIELD).aggregate(
        max_aa_pos=hl.agg.max(cpt_ht[AA_POS_FIELD])
    )

    # CPT was downloaded May 2022 — use 2022_02 as the closest available release.
    # Select only needed fields before union to avoid schema differences
    # (protein_existence int32 vs str, features.start/end int32 vs str).
    _select = ["entry_name", "uniprot_id", "isoform_canonical", "sequence"]
    uniprot_ht = (
        UNIPROT_MAPPING_RESOURCES["2022_02"]["sprot"].ht().select(*_select).union(
            UNIPROT_MAPPING_RESOURCES["2022_02"]["trembl"].ht().select(*_select)
        )
    )
    canonical_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("entry_name")

    protein_ht = protein_ht.annotate(
        # CPT uses entry names directly — no isoform resolution.
        resolved=hl.bool(False),
        # Accession ID for --query-reasons API lookups (null if entry not found).
        uniprot_id=canonical_ht[protein_ht[UNIPROT_ENTRY_FIELD]].uniprot_id,
        uniprot_seq_len=hl.len(canonical_ht[protein_ht[UNIPROT_ENTRY_FIELD]].sequence),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )

    return protein_ht.key_by(UNIPROT_ENTRY_FIELD)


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

    Expected `ht` input schema:

        chr    hg19_pos    grch38_pos    ref    alt    aaref    aaalt    REVEL    Ensembl_transcriptid
        1      35142       35142         G      A      T        M        0.027    ENST00000417324
        1      35142       35142         G      C      T        R        0.035    ENST00000417324
        1      35142       35142         G      T      T        K        0.043    ENST00000417324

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


def validate_pai3d(pai3d_ht: hl.Table) -> hl.Table:
    """
    Validate the PrimateAI-3D import by computing per-transcript coverage
    and completeness statistics.

    Groups by ``enst`` and checks whether each transcript has the expected
    number of variants (19 × ``max_aa_pos``).

    :param pai3d_ht: The PAI3D Hail Table (as read from the checkpoint).
    :return: A transcript-level Hail Table keyed by ``enst``.
    """
    transcript_ht = pai3d_ht.group_by(ENSEMBL_TRANSCRIPT_ID_FIELD).aggregate(
        n_variants=hl.agg.count(),
        n_missing_score=hl.agg.count_where(
            hl.is_missing(pai3d_ht[PAI3D_SCORE_FIELD])
        ),
        min_aa_pos=hl.agg.min(pai3d_ht[AA_POS_FIELD]),
        max_aa_pos=hl.agg.max(pai3d_ht[AA_POS_FIELD]),
        min_score=hl.agg.min(pai3d_ht[PAI3D_SCORE_FIELD]),
        max_score=hl.agg.max(pai3d_ht[PAI3D_SCORE_FIELD]),
    )
    transcript_ht = transcript_ht.annotate(
        expected_variants=19 * transcript_ht.max_aa_pos,
        incomplete=transcript_ht.n_variants < 19 * transcript_ht.max_aa_pos,
        score_out_of_range=(transcript_ht.min_score < 0) | (transcript_ht.max_score > 1),
    )
    return transcript_ht.key_by(ENSEMBL_TRANSCRIPT_ID_FIELD)


def log_pai3d_validation_summary(
    validation_ht: hl.Table, score_name: str
) -> None:
    """
    Log coverage and completeness statistics from the PAI3D validation table.

    :param validation_ht: Transcript-level validation HT (output of
        ``validate_pai3d``).
    :param score_name: Name of the score (used in log messages).
    """
    validation_ht = validation_ht.cache()
    n_transcripts = validation_ht.count()
    stats = validation_ht.aggregate(
        hl.struct(
            total_variants=hl.agg.sum(validation_ht.n_variants),
            transcripts_with_missing=hl.agg.count_where(
                validation_ht.n_missing_score > 0
            ),
            transcripts_incomplete=hl.agg.count_where(validation_ht.incomplete),
            transcripts_out_of_range=hl.agg.count_where(
                validation_ht.score_out_of_range
            ),
            global_min_score=hl.agg.min(validation_ht.min_score),
            global_max_score=hl.agg.max(validation_ht.max_score),
            global_max_aa_pos=hl.agg.max(validation_ht.max_aa_pos),
        )
    )
    logger.info(f"{score_name} coverage validation summary:")
    logger.info(f"  Total transcripts (ENST):    {n_transcripts}")
    logger.info(f"  Total variants:              {stats.total_variants}")
    logger.info(f"  Transcripts with missing:    {stats.transcripts_with_missing}")
    logger.info(f"  Incomplete transcripts:      {stats.transcripts_incomplete}")
    logger.info(f"  Score out of range [0,1]:    {stats.transcripts_out_of_range}")
    logger.info(
        f"  Global score range:          "
        f"{stats.global_min_score:.4f} – {stats.global_max_score:.4f}"
    )
    logger.info(f"  Global max aa_pos:           {stats.global_max_aa_pos}")

    if stats.transcripts_with_missing > 0:
        logger.warning(f"{score_name}: transcripts with missing score values:")
        validation_ht.filter(validation_ht.n_missing_score > 0).show()

    if stats.transcripts_incomplete > 0:
        logger.warning(
            f"{score_name}: transcripts with fewer variants than expected "
            f"(19 × max_aa_pos):"
        )
        validation_ht.filter(validation_ht.incomplete).show(50)

    if stats.transcripts_out_of_range > 0:
        logger.warning(f"{score_name}: transcripts with scores outside [0, 1]:")
        validation_ht.filter(validation_ht.score_out_of_range).show()


def validate_pai3d_by_sequence(pai3d_ht: hl.Table) -> hl.Table:
    """
    Validate the PrimateAI-3D import by reconstructing per-transcript amino
    acid sequences and matching against all UniProt 2021_02 isoforms
    (canonical and non-canonical).

    For each unique ENST, the amino acid sequence is reconstructed from the
    imported data by collecting one ``aa_ref`` per ``aa_pos``, sorting by
    position, and joining the residue characters. Each reconstructed sequence
    is then looked up in the full UniProt 2021_02 sprot + trembl HT (keyed
    by ``sequence``, all isoforms included) to identify which UniProt
    protein/isoform the transcript encodes.

    .. note::

        The exact UniProt release used by PrimateAI-3D is not documented.
        UniProt 2021_02 is used here as a reasonable approximation (the same
        release AlphaMissense and AlphaFold DB v2 used). If match rates are
        low, try other available releases.

    Output schema:

        ----------------------------------------
        Row fields:
            'enst': str
            'max_aa_pos': int32
            'reconstructed_sequence': str
            'matched_uniprot_id': str
            'matched_is_canonical': bool
            'uniprot_matched': bool
        ----------------------------------------
        Key: ['enst']
        ----------------------------------------

    :param pai3d_ht: The PAI3D Hail Table (as read from the checkpoint).
    :return: A transcript-level Hail Table keyed by ``enst``.
    """
    # Step 1: deduplicate to one aa_ref per (enst, aa_pos).
    pos_ht = pai3d_ht.group_by(
        ENSEMBL_TRANSCRIPT_ID_FIELD, AA_POS_FIELD
    ).aggregate(
        aa_ref=hl.agg.take(pai3d_ht[AA_REF_FIELD], 1)[0]
    )

    # Step 2: per enst, collect (pos, ref) pairs, sort, join into sequence.
    transcript_ht = pos_ht.group_by(ENSEMBL_TRANSCRIPT_ID_FIELD).aggregate(
        pairs=hl.agg.collect(
            hl.struct(pos=pos_ht[AA_POS_FIELD], ref=pos_ht.aa_ref)
        )
    )
    transcript_ht = transcript_ht.annotate(
        max_aa_pos=hl.max(transcript_ht.pairs.map(lambda x: x.pos)),
        reconstructed_sequence=hl.str("").join(
            hl.sorted(transcript_ht.pairs, key=lambda x: x.pos).map(lambda x: x.ref)
        ),
    ).drop("pairs")

    # Step 3: build UniProt 2021_02 sequence lookup (all isoforms).
    _select = ["uniprot_id", "isoform_canonical", "sequence"]
    uniprot_ht = (
        UNIPROT_MAPPING_RESOURCES["2021_02"]["sprot"].ht().select(*_select).union(
            UNIPROT_MAPPING_RESOURCES["2021_02"]["trembl"].ht().select(*_select)
        )
    ).key_by("sequence")

    # Step 4: look up reconstructed sequence → UniProt accession + canonical flag.
    matched = uniprot_ht[transcript_ht.reconstructed_sequence]
    transcript_ht = transcript_ht.annotate(
        matched_uniprot_id=matched.uniprot_id,
        matched_is_canonical=matched.isoform_canonical,
    )
    transcript_ht = transcript_ht.annotate(
        uniprot_matched=hl.is_defined(transcript_ht.matched_uniprot_id)
    )
    return transcript_ht.key_by(ENSEMBL_TRANSCRIPT_ID_FIELD)


def log_pai3d_sequence_validation_summary(
    validation_ht: hl.Table, score_name: str
) -> None:
    """
    Log results from the PAI3D sequence-based UniProt validation.

    :param validation_ht: Transcript-level validation HT (output of
        ``validate_pai3d_by_sequence``).
    :param score_name: Name of the score (used in log messages).
    """
    validation_ht = validation_ht.cache()
    n_transcripts = validation_ht.count()
    stats = validation_ht.aggregate(
        hl.struct(
            n_matched=hl.agg.count_where(validation_ht.uniprot_matched),
            n_matched_canonical=hl.agg.count_where(
                validation_ht.uniprot_matched & validation_ht.matched_is_canonical
            ),
            n_matched_non_canonical=hl.agg.count_where(
                validation_ht.uniprot_matched & ~validation_ht.matched_is_canonical
            ),
            n_unmatched=hl.agg.count_where(~validation_ht.uniprot_matched),
        )
    )

    logger.info(f"{score_name} sequence → UniProt validation summary (all isoforms):")
    logger.info(f"  Total transcripts (ENST):      {n_transcripts}")
    logger.info(f"  Matched in UniProt 2021_02:    {stats.n_matched}")
    logger.info(f"    of which canonical:          {stats.n_matched_canonical}")
    logger.info(f"    of which non-canonical:      {stats.n_matched_non_canonical}")
    logger.info(f"  Not matched:                   {stats.n_unmatched}")

    if stats.n_unmatched > 0:
        logger.warning(f"{score_name}: transcripts with no UniProt sequence match:")
        validation_ht.filter(~validation_ht.uniprot_matched).show(50)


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


def build_gencode_cds_overlap_ht(
    gencode_gtf_path: str,
    output_path: str,
    overwrite: bool = False,
) -> hl.Table:
    """
    Build a locus-level table of CDS-overlapping transcripts from a GENCODE GTF.

    For each locus that falls within a CDS exon, collects the set of overlapping
    transcripts with gene identifiers. The result is keyed by locus with an array
    of structs containing enst, ensg, and gene_symbol.

    :param gencode_gtf_path: Path to the GENCODE GTF file.
    :param output_path: GCS path to write the output Hail Table.
    :param overwrite: Whether to overwrite an existing table at output_path.
    :return: A Hail Table keyed by locus with a ``cds_transcripts`` field.
    """
    logger.info(f"Importing GTF from {gencode_gtf_path}...")
    gtf_ht = hl.experimental.import_gtf(
        gencode_gtf_path,
        reference_genome="GRCh38",
        skip_invalid_contigs=True,
        force=True,
    )

    # Filter to CDS features only.
    gtf_ht = gtf_ht.filter(gtf_ht.feature == "CDS")

    # Strip version suffixes from transcript_id and gene_id.
    gtf_ht = gtf_ht.annotate(
        transcript_id=gtf_ht.transcript_id.split("\\.")[0],
        gene_id=gtf_ht.gene_id.split("\\.")[0],
        chrom=gtf_ht.interval.start.contig,
    )

    # Group by (transcript, gene, chrom) and collect CDS intervals.
    transcript_ht = gtf_ht.group_by(
        "transcript_id", "gene_id", "chrom"
    ).aggregate(
        intervals=hl.agg.collect(gtf_ht.interval),
        gene_name=hl.agg.take(gtf_ht.gene_name, 1)[0],
    )
    logger.info("Grouped CDS intervals by transcript.")

    # Explode intervals to individual positions and create loci.
    positions = transcript_ht.intervals.flatmap(
        lambda x: hl.range(x.start.position, x.end.position + 1)
    )
    transcript_ht = transcript_ht.transmute(
        loci=positions.map(
            lambda p: hl.locus(
                transcript_ht.chrom, p, reference_genome="GRCh38"
            )
        )
    )
    transcript_ht = transcript_ht.explode("loci")
    transcript_ht = transcript_ht.transmute(locus=transcript_ht.loci)

    # Group by locus and collect all overlapping transcripts.
    cds_ht = transcript_ht.group_by("locus").aggregate(
        cds_transcripts=hl.agg.collect(
            hl.struct(
                enst=transcript_ht.transcript_id,
                ensg=transcript_ht.gene_id,
                gene_symbol=transcript_ht.gene_name,
            )
        )
    )
    cds_ht = cds_ht.key_by("locus")
    cds_ht = cds_ht.repartition(100)

    logger.info(f"Writing CDS overlap table to {output_path}...")
    cds_ht = cds_ht.checkpoint(output_path, overwrite=overwrite)
    logger.info(f"Done. {cds_ht.count()} loci with CDS overlap.")

    return cds_ht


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

    Expected `ht` input schema:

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


def validate_am_isoforms(am_isos_ht: hl.Table) -> hl.Table:
    """
    Validate the AlphaMissense isoforms import by computing per-transcript
    coverage and completeness statistics.

    Groups by ``enst`` (Ensembl transcript ID, version stripped) and checks
    whether each transcript has the expected number of variants (19 × protein
    length). The protein length proxy used is ``max_aa_pos``; expected variants
    is therefore ``19 * max_aa_pos``.

    :param am_isos_ht: The AM isoforms Hail Table (as read from the checkpoint).
    :return: A transcript-level Hail Table keyed by ``enst``.
    """
    transcript_ht = am_isos_ht.group_by(ENSEMBL_TRANSCRIPT_ID_FIELD).aggregate(
        n_variants=hl.agg.count(),
        n_missing_score=hl.agg.count_where(
            hl.is_missing(am_isos_ht[AM_SCORE_FIELD])
        ),
        min_aa_pos=hl.agg.min(am_isos_ht[AA_POS_FIELD]),
        max_aa_pos=hl.agg.max(am_isos_ht[AA_POS_FIELD]),
        min_score=hl.agg.min(am_isos_ht[AM_SCORE_FIELD]),
        max_score=hl.agg.max(am_isos_ht[AM_SCORE_FIELD]),
    )
    transcript_ht = transcript_ht.annotate(
        expected_variants=19 * transcript_ht.max_aa_pos,
        incomplete=transcript_ht.n_variants < 19 * transcript_ht.max_aa_pos,
        score_out_of_range=(transcript_ht.min_score < 0) | (transcript_ht.max_score > 1),
    )
    return transcript_ht.key_by(ENSEMBL_TRANSCRIPT_ID_FIELD)


def log_am_isoforms_validation_summary(
    validation_ht: hl.Table, score_name: str
) -> None:
    """
    Log coverage and completeness statistics from the AM isoforms validation
    table.

    :param validation_ht: Transcript-level validation HT (output of
        ``validate_am_isoforms``).
    :param score_name: Name of the score (used in log messages).
    """
    validation_ht = validation_ht.cache()
    n_transcripts = validation_ht.count()
    stats = validation_ht.aggregate(
        hl.struct(
            total_variants=hl.agg.sum(validation_ht.n_variants),
            transcripts_with_missing=hl.agg.count_where(
                validation_ht.n_missing_score > 0
            ),
            transcripts_incomplete=hl.agg.count_where(validation_ht.incomplete),
            transcripts_out_of_range=hl.agg.count_where(
                validation_ht.score_out_of_range
            ),
            global_min_score=hl.agg.min(validation_ht.min_score),
            global_max_score=hl.agg.max(validation_ht.max_score),
            global_max_aa_pos=hl.agg.max(validation_ht.max_aa_pos),
        )
    )
    logger.info(f"{score_name} coverage validation summary:")
    logger.info(f"  Total transcripts (ENST):    {n_transcripts}")
    logger.info(f"  Total variants:              {stats.total_variants}")
    logger.info(f"  Transcripts with missing:    {stats.transcripts_with_missing}")
    logger.info(f"  Incomplete transcripts:      {stats.transcripts_incomplete}")
    logger.info(f"  Score out of range [0,1]:    {stats.transcripts_out_of_range}")
    logger.info(f"  Global score range:          {stats.global_min_score:.4f} – {stats.global_max_score:.4f}")
    logger.info(f"  Global max aa_pos:           {stats.global_max_aa_pos}")

    if stats.transcripts_with_missing > 0:
        logger.warning(f"{score_name}: transcripts with missing score values:")
        validation_ht.filter(validation_ht.n_missing_score > 0).show()

    if stats.transcripts_incomplete > 0:
        logger.warning(
            f"{score_name}: transcripts with fewer variants than expected "
            f"(19 × max_aa_pos):"
        )
        validation_ht.filter(validation_ht.incomplete).show(50)

    if stats.transcripts_out_of_range > 0:
        logger.warning(f"{score_name}: transcripts with scores outside [0, 1]:")
        validation_ht.filter(validation_ht.score_out_of_range).show()


def validate_am_isoforms_by_sequence(am_isos_ht: hl.Table) -> hl.Table:
    """
    Validate the AlphaMissense isoforms import by reconstructing per-transcript
    amino acid sequences and matching against all UniProt 2021_02 isoforms
    (canonical and non-canonical).

    For each unique ENST, the amino acid sequence is reconstructed from the imported
    data by collecting one ``aa_ref`` per ``aa_pos`` (all 19 variants at a position
    share the same ``aa_ref``), sorting by position, and joining the residue
    characters. Each reconstructed sequence is then looked up in the full UniProt
    2021_02 sprot + trembl HT (keyed by ``sequence``, all isoforms included) to
    identify which UniProt protein/isoform the transcript encodes.

    This approach handles the v32→v39 transcript version mismatch: instead of
    comparing ENST IDs directly, it matches by protein sequence regardless of
    GENCODE version.

    Output schema:

        ----------------------------------------
        Row fields:
            'enst': str
            'max_aa_pos': int32
            'reconstructed_sequence': str
            'matched_uniprot_id': str
            'matched_is_canonical': bool
            'uniprot_matched': bool
        ----------------------------------------
        Key: ['enst']
        ----------------------------------------

    :param am_isos_ht: The AM isoforms Hail Table (as read from the checkpoint).
    :return: A transcript-level Hail Table keyed by ``enst``.
    """
    # Step 1: deduplicate to one aa_ref per (enst, aa_pos).
    # AM isoforms has 19 variants per position (all 20 AAs minus the ref);
    # aa_ref is identical across all 19 rows at a given position, so take(1) suffices.
    pos_ht = am_isos_ht.group_by(
        ENSEMBL_TRANSCRIPT_ID_FIELD, AA_POS_FIELD
    ).aggregate(
        aa_ref=hl.agg.take(am_isos_ht[AA_REF_FIELD], 1)[0]
    )

    # Step 2: per enst, collect all (pos, ref) pairs, sort by position, join into
    # a single amino acid sequence string.
    transcript_ht = pos_ht.group_by(ENSEMBL_TRANSCRIPT_ID_FIELD).aggregate(
        pairs=hl.agg.collect(
            hl.struct(pos=pos_ht[AA_POS_FIELD], ref=pos_ht.aa_ref)
        )
    )
    transcript_ht = transcript_ht.annotate(
        max_aa_pos=hl.max(transcript_ht.pairs.map(lambda x: x.pos)),
        reconstructed_sequence=hl.str("").join(
            hl.sorted(transcript_ht.pairs, key=lambda x: x.pos).map(lambda x: x.ref)
        ),
    ).drop("pairs")

    # Step 3: build a UniProt 2021_02 sequence lookup keyed by sequence.
    # Include all isoforms (canonical and non-canonical) — AM isoforms covers
    # non-canonical UniProt isoforms, so restricting to canonical would miss them.
    _select = ["uniprot_id", "isoform_canonical", "sequence"]
    uniprot_ht = (
        UNIPROT_MAPPING_RESOURCES["2021_02"]["sprot"].ht().select(*_select).union(
            UNIPROT_MAPPING_RESOURCES["2021_02"]["trembl"].ht().select(*_select)
        )
    ).key_by("sequence")

    # Step 4: look up reconstructed sequence → UniProt accession + canonical flag.
    matched = uniprot_ht[transcript_ht.reconstructed_sequence]
    transcript_ht = transcript_ht.annotate(
        matched_uniprot_id=matched.uniprot_id,
        matched_is_canonical=matched.isoform_canonical,
    )
    transcript_ht = transcript_ht.annotate(
        uniprot_matched=hl.is_defined(transcript_ht.matched_uniprot_id)
    )

    return transcript_ht.key_by(ENSEMBL_TRANSCRIPT_ID_FIELD)


def log_am_isoforms_sequence_validation_summary(
    validation_ht: hl.Table, score_name: str
) -> None:
    """
    Log results from the AM isoforms sequence-based UniProt validation.

    :param validation_ht: Transcript-level validation HT (output of
        ``validate_am_isoforms_by_sequence``).
    :param score_name: Name of the score (used in log messages).
    """
    validation_ht = validation_ht.cache()
    n_transcripts = validation_ht.count()
    stats = validation_ht.aggregate(
        hl.struct(
            n_matched=hl.agg.count_where(validation_ht.uniprot_matched),
            n_matched_canonical=hl.agg.count_where(
                validation_ht.uniprot_matched & validation_ht.matched_is_canonical
            ),
            n_matched_non_canonical=hl.agg.count_where(
                validation_ht.uniprot_matched & ~validation_ht.matched_is_canonical
            ),
            n_unmatched=hl.agg.count_where(~validation_ht.uniprot_matched),
        )
    )

    logger.info(f"{score_name} sequence → UniProt validation summary (all isoforms):")
    logger.info(f"  Total transcripts (ENST):      {n_transcripts}")
    logger.info(f"  Matched in UniProt 2021_02:    {stats.n_matched}")
    logger.info(f"    of which canonical:          {stats.n_matched_canonical}")
    logger.info(f"    of which non-canonical:      {stats.n_matched_non_canonical}")
    logger.info(f"  Not matched:                   {stats.n_unmatched}")

    if stats.n_unmatched > 0:
        logger.warning(f"{score_name}: transcripts with no UniProt sequence match:")
        validation_ht.filter(~validation_ht.uniprot_matched).show(50)


def validate_am_canonical_uniprot_mapping(am_canonical_ht: hl.Table) -> hl.Table:
    """
    Validate the AlphaMissense canonical UniProt mapping by comparing sequence lengths.

    For each unique UniProt accession in the AM canonical table, the max amino acid
    position is used as a proxy for sequence length and compared against the sequence
    length from the UniProt 2021_02 Swiss-Prot HT (the release used by AlphaMissense,
    confirmed by Zenodo metadata). AM canonical covers ~20,000 canonical isoforms,
    expected to be entirely Swiss-Prot. TrEMBL is also unioned in case any entries
    are present.

    AM canonical uses bare UniProt accessions (e.g. ``Q8NH21``) with no isoform
    suffix — ``resolved`` is always ``False``.

    Output schema:

        ----------------------------------------
        Row fields:
            'uniprot_id': str
            'max_aa_pos': int32
            'resolved': bool
            'uniprot_seq_len': int32
            'uniprot_found': bool
            'seq_len_match': bool
        ----------------------------------------
        Key: ['uniprot_id']
        ----------------------------------------

    :param am_canonical_ht: AM canonical Hail Table after ``parse_am_canonical``,
        containing ``uniprot_id`` and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_id``.
    """
    protein_ht = am_canonical_ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(am_canonical_ht[AA_POS_FIELD])
    )

    # AlphaMissense uses UniProt 2021_02 (confirmed by Zenodo metadata). Union
    # sprot + trembl; select only needed fields to avoid schema mismatches.
    _select = ["uniprot_id", "isoform_canonical", "sequence"]
    uniprot_ht = UNIPROT_MAPPING_RESOURCES["2021_02"]["sprot"].ht().select(*_select).union(
        UNIPROT_MAPPING_RESOURCES["2021_02"]["trembl"].ht().select(*_select)
    )
    canonical_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("uniprot_id")

    protein_ht = protein_ht.annotate(
        # AM canonical uses bare accessions directly — no isoform resolution.
        resolved=hl.bool(False),
        uniprot_seq_len=hl.len(canonical_ht[protein_ht[UNIPROT_ID_FIELD]].sequence),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )

    return protein_ht.key_by(UNIPROT_ID_FIELD)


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


_VALIDATORS = {
    "esm1b": (validate_esm1b_uniprot_mapping, "ESM1B"),
    "rasp": (validate_rasp_uniprot_mapping, "RaSP"),
    "misfit": (validate_misfit_uniprot_mapping, "MisFit"),
    "proteinmpnn": (validate_proteinmpnn_uniprot_mapping, "ProteinMPNN"),
    "cpt": (validate_cpt_uniprot_mapping, "CPT"),
    "am_canonical": (validate_am_canonical_uniprot_mapping, "AlphaMissense canonical"),
}

# Scores that use a coverage-based validator instead of UniProt sequence-length
# validation. Each entry is (validate_func, log_func, label).
_COVERAGE_VALIDATORS = {
    "popeve": (validate_popeve, log_popeve_validation_summary, "popEVE"),
    "am_isos": (validate_am_isoforms, log_am_isoforms_validation_summary, "AM isoforms"),
    "pai3d": (validate_pai3d, log_pai3d_validation_summary, "PrimateAI-3D"),
}

# Scores that use a sequence-reconstruction → UniProt match validator.
# Each entry is (validate_func, log_func, label).
_SEQUENCE_VALIDATORS = {
    "popeve": (
        validate_popeve_by_sequence,
        log_popeve_sequence_validation_summary,
        "popEVE",
    ),
    "am_isos": (
        validate_am_isoforms_by_sequence,
        log_am_isoforms_sequence_validation_summary,
        "AM isoforms",
    ),
    "pai3d": (
        validate_pai3d_by_sequence,
        log_pai3d_sequence_validation_summary,
        "PrimateAI-3D",
    ),
}


def main(args):
    """Import missense scores for Genetics Gym."""
    hl.init(
        log="/genetics_gym_missense_scores_import.log",
        tmp_dir="gs://gnomad-tmp-4day",
    )
    overwrite = args.overwrite
    resources = args.resources

    if args.build_gencode_v44_cds:
        logger.info("Building GENCODE v44 CDS overlap table...")
        build_gencode_cds_overlap_ht(
            GENCODE_V44_GTF_PATH,
            GENCODE_V44_CDS_OVERLAP.path,
            overwrite=overwrite,
        )

    scores_config = get_scores_config()

    if args.all_resources:
        resources = list(scores_config.keys())

    # If neither --import nor --validate specified, run both.
    do_import = args.do_import or (not args.do_import and not args.do_validate)
    do_validate = args.do_validate or (not args.do_import and not args.do_validate)

    for r in resources or []:
        resource_info = scores_config[r]
        ht = None

        if do_import:
            logger.info(f"Importing {r}...")
            ht = import_score(
                resource_info["path"],
                import_func=resource_info.get("import_func"),
                import_args=resource_info.get("import_args"),
                parse_func=resource_info.get("parse_func"),
                parse_args=resource_info.get("parse_args"),
                rename_fields=resource_info.get("rename_fields"),
                key_by_fields=resource_info.get(
                    "key_by_fields", KEY_GROUPS[SCORE_KEY_GROUPS[r]]
                ),
                select_fields=resource_info.get("select_fields", SCORE_FIELDS[r]),
                naive_coalesce_partitions=resource_info.get(
                    "naive_coalesce_partitions", 1000
                ),
                repartition_partitions=resource_info.get("repartition_partitions"),
            )
            ht = ht.checkpoint(
                f"gs://gnomad-julia/genetics_gym/imported_vsm/{r}.ht",
                overwrite=overwrite,
            )
            logger.info(f"Finished importing {r}.\n")

        if do_validate and r in _VALIDATORS:
            if ht is None:
                # Validate-only mode: read from existing checkpoint.
                ht = hl.read_table(
                    f"gs://gnomad-julia/genetics_gym/imported_vsm/{r}.ht"
                )
            validate_func, label = _VALIDATORS[r]
            logger.info(f"Validating {label} UniProt mapping...")
            validation_ht = validate_func(ht)
            validation_ht = validation_ht.checkpoint(
                f"gs://gnomad-julia/genetics_gym/vsm_validation/{r}_uniprot_mapping.ht",
                overwrite=overwrite,
            )
            log_uniprot_validation_summary(
                validation_ht, label, query_reasons=args.query_reasons
            )

        if do_validate and r in _COVERAGE_VALIDATORS:
            if ht is None:
                # Validate-only mode: read from existing checkpoint.
                ht = hl.read_table(
                    f"gs://gnomad-julia/genetics_gym/imported_vsm/{r}.ht"
                )
            validate_func, log_func, label = _COVERAGE_VALIDATORS[r]
            logger.info(f"Validating {label} coverage...")
            validation_ht = validate_func(ht)
            validation_ht = validation_ht.checkpoint(
                f"gs://gnomad-julia/genetics_gym/vsm_validation/{r}_coverage.ht",
                overwrite=overwrite,
            )
            log_func(validation_ht, label)

        if do_validate and r in _SEQUENCE_VALIDATORS:
            if ht is None:
                # Validate-only mode: read from existing checkpoint.
                ht = hl.read_table(
                    f"gs://gnomad-julia/genetics_gym/imported_vsm/{r}.ht"
                )
            validate_func, log_func, label = _SEQUENCE_VALIDATORS[r]
            logger.info(f"Validating {label} sequence → UniProt mapping...")
            validation_ht = validate_func(ht)
            validation_ht = validation_ht.checkpoint(
                f"gs://gnomad-julia/genetics_gym/vsm_validation/{r}_sequence.ht",
                overwrite=overwrite,
            )
            log_func(validation_ht, label)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(formatter_class=argparse.RawTextHelpFormatter)

    parser.add_argument(
        "--overwrite", help="Whether to overwrite output files.", action="store_true"
    )
    parser.add_argument(
        "--all-resources",
        help="Run for all scores (import and/or validate, depending on other flags).",
        action="store_true",
    )
    parser.add_argument(
        "--resources",
        choices=list(get_scores_config().keys()),
        nargs="+",
        help="Scores to operate on. Choices are:\n\n"
        + "\n".join([f"- {key}" for key in get_scores_config().keys()]),
        default=None,
    )
    parser.add_argument(
        "--import",
        dest="do_import",
        help="Run the import step (read raw files, parse, write checkpoint HT).",
        action="store_true",
    )
    parser.add_argument(
        "--validate",
        dest="do_validate",
        help=(
            "Run the validation step (UniProt mapping checks). "
            "Reads from existing checkpoint HT if --import is not also specified."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--build-gencode-v44-cds",
        help=(
            "Build the GENCODE v44 CDS overlap table from the GTF. "
            "This pre-builds a locus-level annotation table used by CADD import."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--query-reasons",
        help=(
            "Query the UniProt API for problematic entries (not found or sequence "
            "length mismatch) to explain why they may not match (deleted, merged, "
            "sequence updated, etc.). Only applies when --validate is active. "
            "Adds one HTTP call per unique problematic ID."
        ),
        action="store_true",
    )

    args = parser.parse_args()
    main(args)
