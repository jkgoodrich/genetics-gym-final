"""Validation functions for imported missense variant scores."""
import logging

import hail as hl

from resources.constants import (
    AA_POS_FIELD,
    AA_REF_FIELD,
    AM_SCORE_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    PAI3D_SCORE_FIELD,
    POPEVE_SCORE_FIELD,
    UNIPROT_ENTRY_FIELD,
    UNIPROT_ID_FIELD,
    UNIPROT_ISOFORM_FIELD,
)
from resources.resources import (
    GENCODE_V38_TRANSLATIONS,
    UNIPROT_MAPPING_RESOURCES,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_validation")
logger.setLevel(logging.INFO)


def validate_esm1b_uniprot_mapping(ht: hl.Table) -> hl.Table:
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

    :param ht: ESM1B Hail Table after ``parse_esm1b``, containing
        ``original_uniprot_isoform_id``, ``uniprot_isoform``, ``uniprot_id``,
        and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``original_uniprot_isoform_id``.
    """
    # Summarize per-protein: max aa_pos and the mapped uniprot_id / isoform.
    protein_ht = ht.group_by(
        "original_uniprot_isoform_id",
    ).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD]),
        **{
            UNIPROT_ISOFORM_FIELD: hl.agg.take(ht[UNIPROT_ISOFORM_FIELD], 1)[0],
            UNIPROT_ID_FIELD: hl.agg.take(ht[UNIPROT_ID_FIELD], 1)[0],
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
            # Lazy import to avoid load-time dependency on uniprot utils.
            from utils.uniprot import (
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


def validate_misfit_uniprot_mapping(ht: hl.Table) -> hl.Table:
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

    :param ht: MisFit Hail Table after ``parse_misfit``, containing
        ``uniprot_id``, ``uniprot_isoform``, ``enst``, and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_id``.
    """
    # Summarize per-protein: max aa_pos, resolved isoform ID, and enst.
    protein_ht = ht.group_by(
        UNIPROT_ID_FIELD,
        UNIPROT_ISOFORM_FIELD,
        ENSEMBL_TRANSCRIPT_ID_FIELD,
    ).aggregate(max_aa_pos=hl.agg.max(ht[AA_POS_FIELD]))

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


def validate_popeve(ht: hl.Table) -> hl.Table:
    """
    Validate the popEVE import by computing per-protein coverage statistics.

    Unlike other scores, popEVE uses RefSeq NP protein IDs rather than UniProt
    accessions, so no sequence-length check against a UniProt HT is possible.
    Instead, this groups by ``NP`` and returns variant counts and amino acid
    position ranges so coverage can be assessed visually.

    :param ht: The popEVE Hail Table (as read from the checkpoint).
    :return: A protein-level Hail Table keyed by NP protein ID.
    """
    protein_ht = ht.group_by("NP").aggregate(
        n_variants=hl.agg.count(),
        n_missing_score=hl.agg.count_where(
            hl.is_missing(ht[POPEVE_SCORE_FIELD])
        ),
        min_aa_pos=hl.agg.min(ht[AA_POS_FIELD]),
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD]),
    )
    return protein_ht.key_by("NP")


def log_popeve_validation_summary(
    ht: hl.Table, score_name: str
) -> None:
    """
    Log coverage statistics from the popEVE validation table.

    :param ht: Protein-level validation HT (output of
        ``validate_popeve``).
    :param score_name: Name of the score (used in log messages).
    """
    n_proteins = ht.count()
    stats = ht.aggregate(
        hl.struct(
            total_variants=hl.agg.sum(ht.n_variants),
            proteins_with_missing=hl.agg.count_where(
                ht.n_missing_score > 0
            ),
            global_max_aa_pos=hl.agg.max(ht.max_aa_pos),
        )
    )
    logger.info(f"{score_name} coverage validation summary:")
    logger.info(f"  Total proteins (NP IDs):     {n_proteins}")
    logger.info(f"  Total variants:              {stats.total_variants}")
    logger.info(f"  Proteins with missing score: {stats.proteins_with_missing}")
    logger.info(f"  Global max aa_pos:           {stats.global_max_aa_pos}")

    if stats.proteins_with_missing > 0:
        logger.warning(f"{score_name}: proteins with missing score values:")
        ht.filter(ht.n_missing_score > 0).show()


def validate_popeve_by_sequence(ht: hl.Table) -> hl.Table:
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

    :param ht: The popEVE Hail Table (as read from the checkpoint).
    :return: A protein-level Hail Table keyed by ``NP``.
    """
    # Step 1: deduplicate to one aa_ref per (NP, aa_pos).
    pos_ht = ht.group_by("NP", AA_POS_FIELD).aggregate(
        aa_ref=hl.agg.take(ht[AA_REF_FIELD], 1)[0]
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
    ht: hl.Table, score_name: str
) -> None:
    """
    Log results from the popEVE sequence-based UniProt validation.

    :param ht: Protein-level validation HT (output of
        ``validate_popeve_by_sequence``).
    :param score_name: Name of the score (used in log messages).
    """
    n_proteins = ht.count()
    stats = ht.aggregate(
        hl.struct(
            n_matched=hl.agg.count_where(ht.uniprot_matched),
            n_matched_canonical=hl.agg.count_where(
                ht.uniprot_matched & ht.matched_is_canonical
            ),
            n_matched_non_canonical=hl.agg.count_where(
                ht.uniprot_matched & ~ht.matched_is_canonical
            ),
            n_unmatched=hl.agg.count_where(~ht.uniprot_matched),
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
        ht.filter(~ht.uniprot_matched).show(50)


def validate_rasp_uniprot_mapping(ht: hl.Table) -> hl.Table:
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

    :param ht: RaSP Hail Table after ``parse_rasp``, containing
        ``uniprot_id`` and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_id``.
    """
    protein_ht = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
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


def validate_proteinmpnn_uniprot_mapping(ht: hl.Table) -> hl.Table:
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

    :param ht: ProteinMPNN Hail Table, containing ``uniprot_id`` and
        ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_id``.
    """
    protein_ht = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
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


def validate_cpt_uniprot_mapping(ht: hl.Table) -> hl.Table:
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

    :param ht: CPT Hail Table after ``parse_cpt``, containing ``uniprot_entry``
        and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_entry``.
    """
    protein_ht = ht.group_by(UNIPROT_ENTRY_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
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


def validate_pai3d(ht: hl.Table) -> hl.Table:
    """
    Validate the PrimateAI-3D import by computing per-transcript coverage
    and completeness statistics.

    Groups by ``enst`` and checks whether each transcript has the expected
    number of variants (19 × ``max_aa_pos``).

    :param ht: The PAI3D Hail Table (as read from the checkpoint).
    :return: A transcript-level Hail Table keyed by ``enst``.
    """
    transcript_ht = ht.group_by(ENSEMBL_TRANSCRIPT_ID_FIELD).aggregate(
        n_variants=hl.agg.count(),
        n_missing_score=hl.agg.count_where(
            hl.is_missing(ht[PAI3D_SCORE_FIELD])
        ),
        min_aa_pos=hl.agg.min(ht[AA_POS_FIELD]),
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD]),
        min_score=hl.agg.min(ht[PAI3D_SCORE_FIELD]),
        max_score=hl.agg.max(ht[PAI3D_SCORE_FIELD]),
    )
    transcript_ht = transcript_ht.annotate(
        expected_variants=19 * transcript_ht.max_aa_pos,
        incomplete=transcript_ht.n_variants < 19 * transcript_ht.max_aa_pos,
        score_out_of_range=(transcript_ht.min_score < 0) | (transcript_ht.max_score > 1),
    )
    return transcript_ht.key_by(ENSEMBL_TRANSCRIPT_ID_FIELD)


def log_pai3d_validation_summary(
    ht: hl.Table, score_name: str
) -> None:
    """
    Log coverage and completeness statistics from the PAI3D validation table.

    :param ht: Transcript-level validation HT (output of
        ``validate_pai3d``).
    :param score_name: Name of the score (used in log messages).
    """
    n_transcripts = ht.count()
    stats = ht.aggregate(
        hl.struct(
            total_variants=hl.agg.sum(ht.n_variants),
            transcripts_with_missing=hl.agg.count_where(
                ht.n_missing_score > 0
            ),
            transcripts_incomplete=hl.agg.count_where(ht.incomplete),
            transcripts_out_of_range=hl.agg.count_where(
                ht.score_out_of_range
            ),
            global_min_score=hl.agg.min(ht.min_score),
            global_max_score=hl.agg.max(ht.max_score),
            global_max_aa_pos=hl.agg.max(ht.max_aa_pos),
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
        ht.filter(ht.n_missing_score > 0).show()

    if stats.transcripts_incomplete > 0:
        logger.warning(
            f"{score_name}: transcripts with fewer variants than expected "
            f"(19 × max_aa_pos):"
        )
        ht.filter(ht.incomplete).show(50)

    if stats.transcripts_out_of_range > 0:
        logger.warning(f"{score_name}: transcripts with scores outside [0, 1]:")
        ht.filter(ht.score_out_of_range).show()


def validate_pai3d_by_sequence(ht: hl.Table) -> hl.Table:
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

    :param ht: The PAI3D Hail Table (as read from the checkpoint).
    :return: A transcript-level Hail Table keyed by ``enst``.
    """
    # Step 1: deduplicate to one aa_ref per (enst, aa_pos).
    pos_ht = ht.group_by(
        ENSEMBL_TRANSCRIPT_ID_FIELD, AA_POS_FIELD
    ).aggregate(
        aa_ref=hl.agg.take(ht[AA_REF_FIELD], 1)[0]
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
    ht: hl.Table, score_name: str
) -> None:
    """
    Log results from the PAI3D sequence-based UniProt validation.

    :param ht: Transcript-level validation HT (output of
        ``validate_pai3d_by_sequence``).
    :param score_name: Name of the score (used in log messages).
    """
    n_transcripts = ht.count()
    stats = ht.aggregate(
        hl.struct(
            n_matched=hl.agg.count_where(ht.uniprot_matched),
            n_matched_canonical=hl.agg.count_where(
                ht.uniprot_matched & ht.matched_is_canonical
            ),
            n_matched_non_canonical=hl.agg.count_where(
                ht.uniprot_matched & ~ht.matched_is_canonical
            ),
            n_unmatched=hl.agg.count_where(~ht.uniprot_matched),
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
        ht.filter(~ht.uniprot_matched).show(50)


def validate_am_isoforms(ht: hl.Table) -> hl.Table:
    """
    Validate the AlphaMissense isoforms import by computing per-transcript
    coverage and completeness statistics.

    Groups by ``enst`` (Ensembl transcript ID, version stripped) and checks
    whether each transcript has the expected number of variants (19 × protein
    length). The protein length proxy used is ``max_aa_pos``; expected variants
    is therefore ``19 * max_aa_pos``.

    :param ht: The AM isoforms Hail Table (as read from the checkpoint).
    :return: A transcript-level Hail Table keyed by ``enst``.
    """
    transcript_ht = ht.group_by(ENSEMBL_TRANSCRIPT_ID_FIELD).aggregate(
        n_variants=hl.agg.count(),
        n_missing_score=hl.agg.count_where(
            hl.is_missing(ht[AM_SCORE_FIELD])
        ),
        min_aa_pos=hl.agg.min(ht[AA_POS_FIELD]),
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD]),
        min_score=hl.agg.min(ht[AM_SCORE_FIELD]),
        max_score=hl.agg.max(ht[AM_SCORE_FIELD]),
    )
    transcript_ht = transcript_ht.annotate(
        expected_variants=19 * transcript_ht.max_aa_pos,
        incomplete=transcript_ht.n_variants < 19 * transcript_ht.max_aa_pos,
        score_out_of_range=(transcript_ht.min_score < 0) | (transcript_ht.max_score > 1),
    )
    return transcript_ht.key_by(ENSEMBL_TRANSCRIPT_ID_FIELD)


def log_am_isoforms_validation_summary(
    ht: hl.Table, score_name: str
) -> None:
    """
    Log coverage and completeness statistics from the AM isoforms validation
    table.

    :param ht: Transcript-level validation HT (output of
        ``validate_am_isoforms``).
    :param score_name: Name of the score (used in log messages).
    """
    n_transcripts = ht.count()
    stats = ht.aggregate(
        hl.struct(
            total_variants=hl.agg.sum(ht.n_variants),
            transcripts_with_missing=hl.agg.count_where(
                ht.n_missing_score > 0
            ),
            transcripts_incomplete=hl.agg.count_where(ht.incomplete),
            transcripts_out_of_range=hl.agg.count_where(
                ht.score_out_of_range
            ),
            global_min_score=hl.agg.min(ht.min_score),
            global_max_score=hl.agg.max(ht.max_score),
            global_max_aa_pos=hl.agg.max(ht.max_aa_pos),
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
        ht.filter(ht.n_missing_score > 0).show()

    if stats.transcripts_incomplete > 0:
        logger.warning(
            f"{score_name}: transcripts with fewer variants than expected "
            f"(19 × max_aa_pos):"
        )
        ht.filter(ht.incomplete).show(50)

    if stats.transcripts_out_of_range > 0:
        logger.warning(f"{score_name}: transcripts with scores outside [0, 1]:")
        ht.filter(ht.score_out_of_range).show()


def validate_am_isoforms_by_sequence(ht: hl.Table) -> hl.Table:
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

    :param ht: The AM isoforms Hail Table (as read from the checkpoint).
    :return: A transcript-level Hail Table keyed by ``enst``.
    """
    # Step 1: deduplicate to one aa_ref per (enst, aa_pos).
    # AM isoforms has 19 variants per position (all 20 AAs minus the ref);
    # aa_ref is identical across all 19 rows at a given position, so take(1) suffices.
    pos_ht = ht.group_by(
        ENSEMBL_TRANSCRIPT_ID_FIELD, AA_POS_FIELD
    ).aggregate(
        aa_ref=hl.agg.take(ht[AA_REF_FIELD], 1)[0]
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
    ht: hl.Table, score_name: str
) -> None:
    """
    Log results from the AM isoforms sequence-based UniProt validation.

    :param ht: Transcript-level validation HT (output of
        ``validate_am_isoforms_by_sequence``).
    :param score_name: Name of the score (used in log messages).
    """
    n_transcripts = ht.count()
    stats = ht.aggregate(
        hl.struct(
            n_matched=hl.agg.count_where(ht.uniprot_matched),
            n_matched_canonical=hl.agg.count_where(
                ht.uniprot_matched & ht.matched_is_canonical
            ),
            n_matched_non_canonical=hl.agg.count_where(
                ht.uniprot_matched & ~ht.matched_is_canonical
            ),
            n_unmatched=hl.agg.count_where(~ht.uniprot_matched),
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
        ht.filter(~ht.uniprot_matched).show(50)


def validate_am_canonical_uniprot_mapping(ht: hl.Table) -> hl.Table:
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

    :param ht: AM canonical Hail Table after ``parse_am_canonical``,
        containing ``uniprot_id`` and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``uniprot_id``.
    """
    protein_ht = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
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


# ---------------------------------------------------------------------------
# Validator registries
# ---------------------------------------------------------------------------

VALIDATORS = {
    "esm1b": (validate_esm1b_uniprot_mapping, "ESM1B"),
    "rasp": (validate_rasp_uniprot_mapping, "RaSP"),
    "misfit": (validate_misfit_uniprot_mapping, "MisFit"),
    "proteinmpnn": (validate_proteinmpnn_uniprot_mapping, "ProteinMPNN"),
    "cpt": (validate_cpt_uniprot_mapping, "CPT"),
    "am_canonical": (validate_am_canonical_uniprot_mapping, "AlphaMissense canonical"),
}

# Scores that use a coverage-based validator instead of UniProt sequence-length
# validation. Each entry is (validate_func, log_func, label).
COVERAGE_VALIDATORS = {
    "popeve": (validate_popeve, log_popeve_validation_summary, "popEVE"),
    "am_isos": (validate_am_isoforms, log_am_isoforms_validation_summary, "AM isoforms"),
    "pai3d": (validate_pai3d, log_pai3d_validation_summary, "PrimateAI-3D"),
}

# Scores that use a sequence-reconstruction → UniProt match validator.
# Each entry is (validate_func, log_func, label).
SEQUENCE_VALIDATORS = {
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
