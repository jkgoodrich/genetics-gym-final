"""Validation functions for imported missense variant scores."""

import logging
from typing import Optional

import hail as hl

from genetics_gym.resources.constants import (
    AA_POS_FIELD,
    AA_REF_FIELD,
    AM_SCORE_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    GMVP_SCORE_FIELD,
    PAI3D_SCORE_FIELD,
    POPEVE_SCORE_FIELD,
    RASP_SCORE_FIELD,
    SCORE_UNIPROT_VERSIONS,
    UNIPROT_ENTRY_FIELD,
    UNIPROT_ID_FIELD,
    UNIPROT_ISOFORM_FIELD,
)
from genetics_gym.resources.paths import VSM_VALIDATION_PATH
from genetics_gym.resources.resources import get_gencode_resource, get_uniprot_mapping

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_validation")
logger.setLevel(logging.INFO)


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------


def _get_canonical_uniprot_ht(release, dbs=("sprot", "trembl")):
    """Load UniProt canonical isoforms for *release*, keyed by ``uniprot_id``."""
    _select = ["uniprot_id", "isoform_canonical", "sequence"]
    hts = [get_uniprot_mapping(release, db).ht().select(*_select) for db in dbs]
    uniprot_ht = hts[0].union(*hts[1:]) if len(hts) > 1 else hts[0]
    return uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("uniprot_id")


def _get_all_isoforms_uniprot_ht(release, dbs=("sprot", "trembl")):
    """Load all UniProt isoforms for *release*, keyed by ``sequence``."""
    _select = ["uniprot_id", "isoform_canonical", "sequence"]
    hts = [get_uniprot_mapping(release, db).ht().select(*_select) for db in dbs]
    uniprot_ht = hts[0].union(*hts[1:]) if len(hts) > 1 else hts[0]
    return uniprot_ht.key_by("sequence")


def _validate_bare_uniprot_mapping(ht, group_field, release):
    """Validate a score that uses bare UniProt accessions (no isoform resolution).

    Groups *ht* by *group_field*, compares max ``aa_pos`` against canonical
    sequence length from UniProt *release*. Returns a protein-level HT with
    ``resolved`` (always False), ``uniprot_seq_len``, ``uniprot_found``, and
    ``seq_len_match``.
    """
    protein_ht = ht.group_by(group_field).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
    )
    canonical_ht = _get_canonical_uniprot_ht(release)

    protein_ht = protein_ht.annotate(
        resolved=hl.bool(False),
        uniprot_seq_len=hl.len(canonical_ht[protein_ht[group_field]].sequence),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )
    return protein_ht.key_by(group_field)


def _reconstruct_and_match_sequences(ht, group_field, release):
    """Reconstruct per-protein/transcript AA sequences and match against UniProt.

    Deduplicates to one ``aa_ref`` per (*group_field*, ``aa_pos``), reconstructs
    the sequence by sorting residues, then looks up each sequence in the full
    UniProt *release* (all isoforms, keyed by ``sequence``).

    Returns an HT keyed by *group_field* with ``max_aa_pos``,
    ``reconstructed_sequence``, ``matched_uniprot_id``,
    ``matched_is_canonical``, and ``uniprot_matched``.
    """
    # Step 1: one aa_ref per (group_field, aa_pos).
    pos_ht = ht.group_by(group_field, AA_POS_FIELD).aggregate(
        aa_ref=hl.agg.take(ht[AA_REF_FIELD], 1)[0]
    )

    # Step 2: collect (pos, ref) pairs, sort, join into sequence.
    result_ht = pos_ht.group_by(group_field).aggregate(
        pairs=hl.agg.collect(hl.struct(pos=pos_ht[AA_POS_FIELD], ref=pos_ht.aa_ref))
    )
    result_ht = result_ht.annotate(
        max_aa_pos=hl.max(result_ht.pairs.map(lambda x: x.pos)),
        reconstructed_sequence=hl.str("").join(
            hl.sorted(result_ht.pairs, key=lambda x: x.pos).map(lambda x: x.ref)
        ),
    ).drop("pairs")

    # Step 3: look up reconstructed sequence in UniProt.
    uniprot_ht = _get_all_isoforms_uniprot_ht(release)
    matched = uniprot_ht[result_ht.reconstructed_sequence]
    result_ht = result_ht.annotate(
        matched_uniprot_id=matched.uniprot_id,
        matched_is_canonical=matched.isoform_canonical,
    )
    result_ht = result_ht.annotate(
        uniprot_matched=hl.is_defined(result_ht.matched_uniprot_id)
    )
    return result_ht.key_by(group_field)


def _validate_coverage(ht, group_field, score_field):
    """Compute per-group coverage and completeness statistics.

    Groups *ht* by *group_field* and returns variant counts, missing-score
    counts, aa_pos range, score range, and derived ``expected_variants``,
    ``incomplete``, ``score_out_of_range``.
    """
    result_ht = ht.group_by(group_field).aggregate(
        n_variants=hl.agg.count(),
        n_missing_score=hl.agg.count_where(hl.is_missing(ht[score_field])),
        min_aa_pos=hl.agg.min(ht[AA_POS_FIELD]),
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD]),
        min_score=hl.agg.min(ht[score_field]),
        max_score=hl.agg.max(ht[score_field]),
    )
    result_ht = result_ht.annotate(
        expected_variants=19 * result_ht.max_aa_pos,
        incomplete=result_ht.n_variants < 19 * result_ht.max_aa_pos,
        score_out_of_range=(result_ht.min_score < 0) | (result_ht.max_score > 1),
    )
    return result_ht.key_by(group_field)


def _log_coverage_summary(ht, score_name, entity_label):
    """Log coverage and completeness statistics."""
    n_entities = ht.count()
    stats = ht.aggregate(
        hl.struct(
            total_variants=hl.agg.sum(ht.n_variants),
            with_missing=hl.agg.count_where(ht.n_missing_score > 0),
            incomplete=hl.agg.count_where(ht.incomplete),
            out_of_range=hl.agg.count_where(ht.score_out_of_range),
            global_min_score=hl.agg.min(ht.min_score),
            global_max_score=hl.agg.max(ht.max_score),
            global_max_aa_pos=hl.agg.max(ht.max_aa_pos),
        )
    )
    logger.info(
        f"{score_name} coverage validation summary:\n"
        f"  Total {entity_label}:    {n_entities}\n"
        f"  Total variants:              {stats.total_variants}\n"
        f"  With missing score:          {stats.with_missing}\n"
        f"  Incomplete:                  {stats.incomplete}\n"
        f"  Score out of range [0,1]:    {stats.out_of_range}\n"
        f"  Global score range:          "
        f"{stats.global_min_score:.4f} – {stats.global_max_score:.4f}\n"
        f"  Global max aa_pos:           {stats.global_max_aa_pos}"
    )

    if stats.with_missing > 0:
        logger.warning(f"{score_name}: {entity_label} with missing score values:")
        ht.filter(ht.n_missing_score > 0).show()

    if stats.incomplete > 0:
        logger.warning(
            f"{score_name}: {entity_label} with fewer variants than expected "
            f"(19 × max_aa_pos):"
        )
        ht.filter(ht.incomplete).show(50)

    if stats.out_of_range > 0:
        logger.warning(f"{score_name}: {entity_label} with scores outside [0, 1]:")
        ht.filter(ht.score_out_of_range).show()


def _log_sequence_match_summary(ht, score_name, entity_label):
    """Log results from a sequence-reconstruction → UniProt match validation."""
    n_entities = ht.count()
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

    logger.info(
        f"{score_name} sequence → UniProt validation summary (all isoforms):\n"
        f"  Total {entity_label}:      {n_entities}\n"
        f"  Matched in UniProt:           {stats.n_matched}\n"
        f"    of which canonical:          {stats.n_matched_canonical}\n"
        f"    of which non-canonical:      {stats.n_matched_non_canonical}\n"
        f"  Not matched:                   {stats.n_unmatched}"
    )

    if stats.n_unmatched > 0:
        logger.warning(f"{score_name}: {entity_label} with no UniProt sequence match:")
        ht.filter(~ht.uniprot_matched).show(50)


# ---------------------------------------------------------------------------
# Validation functions
# ---------------------------------------------------------------------------


def validate_esm1b_uniprot_mapping(ht: hl.Table) -> hl.Table:
    """
    Validate the ESM1B UniProt isoform mapping by comparing sequence lengths.

    Groups *ht* by ``uniprot_map_id``, aggregates max ``aa_pos``, and returns
    ``resolved``, ``uniprot_seq_len``, ``uniprot_found``, and ``seq_len_match``.
    Compares against the UniProt sprot HT for the associated UniProt release and
    database (e.g. "2021_04" and "sprot" for ESM1B).

    :param ht: The mapped ESM1B HT with ``uniprot_map_id``, ``aa_pos``,
        ``aa_ref``, ``aa_alt``, ``uniprot_id``, ``uniprot_isoform``, and
        ``original_uniprot_isoform_id`` fields.
    :return: Protein-level HT grouped by ``uniprot_map_id`` with ``resolved``,
        ``uniprot_seq_len``, ``uniprot_found``, and ``seq_len_match`` fields.
    """
    ht = (
        ht.group_by("uniprot_map_id")
        .aggregate(
            max_aa_pos=hl.agg.max(ht[AA_POS_FIELD]),
            **{
                UNIPROT_ID_FIELD: hl.agg.take(ht[UNIPROT_ID_FIELD], 1)[0],
                UNIPROT_ISOFORM_FIELD: hl.agg.take(ht[UNIPROT_ISOFORM_FIELD], 1)[0],
            },
            original_uniprot_isoform_id=hl.agg.take(ht.original_uniprot_isoform_id, 1)[
                0
            ],
        )
        .cache()
    )
    esm1b_ids_ht = ht.select()

    esm1b_uniprot = SCORE_UNIPROT_VERSIONS["esm1b"]
    release = esm1b_uniprot["release"]
    db = esm1b_uniprot["db"]
    uniprot_ht = get_uniprot_mapping(release, db).ht()
    n_uniprot = uniprot_ht.count()
    uniprot_ht = uniprot_ht.key_by("id").select("sequence").cache()
    keyed_uniprot_seq_len = uniprot_ht[ht.uniprot_map_id].sequence.length()

    ht = ht.annotate(
        resolved=ht.original_uniprot_isoform_id != ht[UNIPROT_ISOFORM_FIELD],
        uniprot_seq_len=keyed_uniprot_seq_len,
        uniprot_found=hl.is_defined(keyed_uniprot_seq_len),
        seq_len_match=ht.max_aa_pos == keyed_uniprot_seq_len,
    )

    # Reverse coverage: how many UniProt isoforms are missing from ESM1B?
    n_missing = uniprot_ht.anti_join(esm1b_ids_ht).count()
    logger.info(
        f"UniProt {release} {db} coverage:\n"
        f"  Total UniProt isoforms:     {n_uniprot}\n"
        f"  Present in ESM1B:           {n_uniprot - n_missing}\n"
        f"  Missing from ESM1B:         {n_missing}"
    )

    return ht


def validate_misfit_uniprot_mapping(ht: hl.Table) -> hl.Table:
    """
    Validate the MisFit UniProt isoform mapping by comparing sequence lengths.

    Compares against UniProt canonical sequence length (from the release
    specified in ``SCORE_UNIPROT_VERSIONS["misfit"]``) and GENCODE v38
    (Ensembl v104) translation sequence length (the Ensembl release MisFit
    used for gene/transcript selection). Also reports reverse coverage: how
    many canonical UniProt proteins are missing from MisFit.

    :param ht: The mapped MisFit HT with ``uniprot_id``, ``uniprot_isoform``,
        ``enst``, and ``aa_pos`` fields.
    :return: Protein-level HT keyed by ``uniprot_id`` with ``max_aa_pos``,
        ``resolved``, ``uniprot_seq_len``, ``gencode_v38_seq_len``,
        ``uniprot_found``, ``seq_len_match``, and ``gencode_v38_match`` fields.
    """
    misfit_uniprot = SCORE_UNIPROT_VERSIONS["misfit"]
    release = misfit_uniprot["release"]

    # Summarize per-protein: max aa_pos, resolved isoform ID, and enst.
    protein_ht = ht.group_by(
        UNIPROT_ID_FIELD,
        UNIPROT_ISOFORM_FIELD,
        ENSEMBL_TRANSCRIPT_ID_FIELD,
    ).aggregate(max_aa_pos=hl.agg.max(ht[AA_POS_FIELD]))
    misfit_ids_ht = protein_ht.key_by(UNIPROT_ID_FIELD).select()

    canonical_ht = _get_canonical_uniprot_ht(release)
    n_uniprot = canonical_ht.count()

    # GENCODE v38 (Ensembl v104) translations — protein sequences keyed by enst.
    gencode_v38 = get_gencode_resource("v38", "translations").ht().key_by("enst")

    protein_ht = protein_ht.annotate(
        # Whether map_bare_uniprot resolved a bare accession to a canonical isoform ID.
        resolved=(protein_ht[UNIPROT_ID_FIELD] != protein_ht[UNIPROT_ISOFORM_FIELD]),
        # Sequence length of the matched UniProt entry.
        uniprot_seq_len=hl.len(canonical_ht[protein_ht[UNIPROT_ID_FIELD]].sequence),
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

    # Reverse coverage: how many canonical UniProt proteins are missing from MisFit?
    n_missing = canonical_ht.anti_join(misfit_ids_ht).count()
    logger.info(
        f"UniProt {release} canonical coverage:\n"
        f"  Total canonical proteins:   {n_uniprot}\n"
        f"  Present in MisFit:          {n_uniprot - n_missing}\n"
        f"  Missing from MisFit:        {n_missing}"
    )

    return protein_ht.key_by(UNIPROT_ID_FIELD)


def validate_rasp_uniprot_mapping(
    ht: hl.Table,
    af_v2_ids: Optional[hl.Table] = None,
) -> hl.Table:
    """Validate the RaSP UniProt mapping by comparing sequence lengths.

    Groups by ``uniprot_id``, compares max ``aa_pos`` against canonical
    sequence length from the UniProt release specified in
    ``SCORE_UNIPROT_VERSIONS["rasp"]``. Also reports reverse coverage: how
    many canonical UniProt proteins are missing from RaSP.

    When *af_v2_ids* is provided, the canonical UniProt HT is filtered to
    only proteins present in the AlphaFold DB v2 human proteome before
    computing reverse coverage.

    :param ht: The mapped RaSP HT with ``uniprot_id``, ``aa_pos``,
        ``uniprot_map_id``, and ``uniprot_isoform`` fields.
    :param af_v2_ids: Optional Hail Table keyed by ``uniprot_id`` with
        AlphaFold DB v2 accessions. When provided, reverse coverage is
        computed against only these proteins.
    :return: Protein-level HT keyed by ``uniprot_id`` with ``max_aa_pos``,
        ``resolved``, ``uniprot_seq_len``, ``uniprot_found``, and
        ``seq_len_match`` fields.
    """
    rasp_uniprot = SCORE_UNIPROT_VERSIONS["rasp"]
    release = rasp_uniprot["release"]
    db = rasp_uniprot["db"]

    protein_ht = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
    )
    rasp_ids_ht = protein_ht.select()

    dbs = (db,) if db else ("sprot", "trembl")
    canonical_ht = _get_canonical_uniprot_ht(release, dbs=dbs)

    if af_v2_ids is not None:
        canonical_ht = canonical_ht.semi_join(af_v2_ids)

    n_uniprot = canonical_ht.count()

    protein_ht = protein_ht.annotate(
        resolved=hl.bool(False),
        uniprot_seq_len=hl.len(canonical_ht[protein_ht[UNIPROT_ID_FIELD]].sequence),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )

    # Reverse coverage: how many canonical UniProt proteins are missing from RaSP?
    n_missing = canonical_ht.anti_join(rasp_ids_ht).count()
    coverage_label = (
        f"AlphaFold DB v2 ∩ UniProt {release}"
        if af_v2_ids is not None
        else f"UniProt {release} {db or 'union'}"
    )
    logger.info(
        f"{coverage_label} canonical coverage:\n"
        f"  Total canonical proteins:   {n_uniprot}\n"
        f"  Present in RaSP:            {n_uniprot - n_missing}\n"
        f"  Missing from RaSP:          {n_missing}"
    )

    return protein_ht.key_by(UNIPROT_ID_FIELD)


def validate_proteinmpnn_uniprot_mapping(
    ht: hl.Table,
    af_v2_ids: Optional[hl.Table] = None,
) -> hl.Table:
    """Validate the ProteinMPNN UniProt mapping by comparing sequence lengths.

    Groups by ``uniprot_id``, compares max ``aa_pos`` against canonical
    sequence length from the UniProt release specified in
    ``SCORE_UNIPROT_VERSIONS["proteinmpnn"]``. Also reports reverse coverage:
    how many canonical UniProt proteins are missing from ProteinMPNN.

    When *af_v2_ids* is provided, the canonical reference set is filtered to
    AlphaFold DB v2 proteins before computing reverse coverage.

    :param ht: The mapped ProteinMPNN HT with ``uniprot_id``, ``aa_pos``,
        ``uniprot_map_id``, and ``uniprot_isoform`` fields.
    :param af_v2_ids: Optional keyed HT of AlphaFold DB v2 UniProt accessions
        (keyed by ``uniprot_id``). When provided, reverse coverage is computed
        against the intersection of canonical UniProt and AF v2.
    :return: Protein-level HT keyed by ``uniprot_id`` with ``max_aa_pos``,
        ``resolved``, ``uniprot_seq_len``, ``uniprot_found``, and
        ``seq_len_match`` fields.
    """
    mpnn_uniprot = SCORE_UNIPROT_VERSIONS["proteinmpnn"]
    release = mpnn_uniprot["release"]

    protein_ht = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
    )
    mpnn_ids_ht = protein_ht.select()

    canonical_ht = _get_canonical_uniprot_ht(release)

    if af_v2_ids is not None:
        canonical_ht = canonical_ht.semi_join(af_v2_ids)

    n_uniprot = canonical_ht.count()

    protein_ht = protein_ht.annotate(
        resolved=hl.bool(False),
        uniprot_seq_len=hl.len(canonical_ht[protein_ht[UNIPROT_ID_FIELD]].sequence),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )

    # Reverse coverage: how many canonical UniProt proteins are missing?
    missing_ht = canonical_ht.anti_join(mpnn_ids_ht)
    n_missing = missing_ht.count()
    coverage_label = (
        f"AlphaFold DB v2 ∩ UniProt {release}"
        if af_v2_ids is not None
        else f"UniProt {release} union"
    )

    # Check how many missing proteins have sequence length > 1400 aa
    # (AlphaFold DB v2 truncation threshold for very large proteins).
    missing_len_counts = missing_ht.aggregate(
        hl.struct(
            over_1400=hl.agg.count_where(hl.len(missing_ht.sequence) > 1400),
            under_or_eq_1400=hl.agg.count_where(hl.len(missing_ht.sequence) <= 1400),
        )
    )
    logger.info(
        f"{coverage_label} canonical coverage:\n"
        f"  Total canonical proteins:   {n_uniprot}\n"
        f"  Present in ProteinMPNN:     {n_uniprot - n_missing}\n"
        f"  Missing from ProteinMPNN:   {n_missing}\n"
        f"    seq_len > 1400 aa:        {missing_len_counts.over_1400}\n"
        f"    seq_len <= 1400 aa:       {missing_len_counts.under_or_eq_1400}"
    )

    return protein_ht.key_by(UNIPROT_ID_FIELD)


def validate_cpt_uniprot_mapping(ht: hl.Table) -> hl.Table:
    """
    Validate the CPT UniProt mapping by comparing sequence lengths.

    CPT files are named by UniProt entry name (e.g., TYRO_HUMAN.csv.gz), so the
    ``uniprot_entry`` field contains entry names rather than accession IDs. This
    function looks up by ``entry_name`` in the UniProt HT for the release and
    database specified in ``SCORE_UNIPROT_VERSIONS["cpt"]``. The resolved
    ``uniprot_id`` accession is included as a non-key field to support
    ``--query-reasons`` API lookups.

    :param ht: The mapped CPT HT with ``uniprot_entry``, ``aa_pos``,
        ``uniprot_id``, and ``uniprot_isoform`` fields.
    :return: Protein-level HT keyed by ``uniprot_entry`` with ``max_aa_pos``,
        ``resolved``, ``uniprot_id``, ``uniprot_seq_len``, ``uniprot_found``,
        and ``seq_len_match`` fields.
    """
    cpt_uniprot = SCORE_UNIPROT_VERSIONS["cpt"]
    release = cpt_uniprot["release"]

    protein_ht = ht.group_by(UNIPROT_ENTRY_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
    )
    cpt_ids_ht = protein_ht.select()

    uniprot_ht = get_uniprot_mapping(release, cpt_uniprot["db"]).ht()
    canonical_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("entry_name")
    n_uniprot = canonical_ht.count()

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

    # Reverse coverage: how many canonical UniProt proteins are missing?
    n_missing = canonical_ht.anti_join(cpt_ids_ht).count()
    logger.info(
        f"UniProt {release} canonical coverage:\n"
        f"  Total canonical proteins:   {n_uniprot}\n"
        f"  Present in CPT:             {n_uniprot - n_missing}\n"
        f"  Missing from CPT:           {n_missing}"
    )

    return protein_ht.key_by(UNIPROT_ENTRY_FIELD)


def validate_am_canonical_uniprot_mapping(ht: hl.Table) -> hl.Table:
    """Validate the AM canonical UniProt mapping by comparing sequence lengths.

    Groups by ``uniprot_id``, compares max ``aa_pos`` against canonical
    sequence length from the UniProt release specified in
    ``SCORE_UNIPROT_VERSIONS["am_canonical"]``. Also reports reverse coverage:
    how many canonical UniProt proteins are missing from AlphaMissense.

    :param ht: The mapped AM canonical HT with ``uniprot_id``, ``aa_pos``,
        ``uniprot_map_id``, and ``uniprot_isoform`` fields.
    :return: Protein-level HT keyed by ``uniprot_id`` with ``max_aa_pos``,
        ``resolved``, ``uniprot_seq_len``, ``uniprot_found``, and
        ``seq_len_match`` fields.
    """
    am_uniprot = SCORE_UNIPROT_VERSIONS["am_canonical"]
    release = am_uniprot["release"]

    protein_ht = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
    )
    am_ids_ht = protein_ht.select()

    canonical_ht = _get_canonical_uniprot_ht(release)
    n_uniprot = canonical_ht.count()

    protein_ht = protein_ht.annotate(
        resolved=hl.bool(False),
        uniprot_seq_len=hl.len(canonical_ht[protein_ht[UNIPROT_ID_FIELD]].sequence),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )

    # Reverse coverage: how many canonical UniProt proteins are missing?
    n_missing = canonical_ht.anti_join(am_ids_ht).count()
    logger.info(
        f"UniProt {release} canonical coverage:\n"
        f"  Total canonical proteins:   {n_uniprot}\n"
        f"  Present in AM canonical:    {n_uniprot - n_missing}\n"
        f"  Missing from AM canonical:  {n_missing}"
    )

    return protein_ht.key_by(UNIPROT_ID_FIELD)


def validate_popeve(ht: hl.Table) -> hl.Table:
    """
    Validate the popEVE import by computing per-protein coverage statistics.

    Unlike other scores, popEVE uses RefSeq NP protein IDs rather than UniProt
    accessions, so no sequence-length check against a UniProt HT is possible.
    Instead, this groups by ``NP`` and returns variant counts and amino acid
    position ranges so coverage can be assessed visually.
    """
    protein_ht = ht.group_by("NP").aggregate(
        n_variants=hl.agg.count(),
        n_missing_score=hl.agg.count_where(hl.is_missing(ht[POPEVE_SCORE_FIELD])),
        min_aa_pos=hl.agg.min(ht[AA_POS_FIELD]),
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD]),
    )
    return protein_ht.key_by("NP")


def validate_rasp_coverage(ht: hl.Table) -> hl.Table:
    """Validate RaSP per-protein coverage and completeness."""
    return _validate_coverage(ht, UNIPROT_ID_FIELD, RASP_SCORE_FIELD)


def validate_pai3d(ht: hl.Table) -> hl.Table:
    """Validate PAI3D per-transcript coverage and completeness."""
    return _validate_coverage(ht, ENSEMBL_TRANSCRIPT_ID_FIELD, PAI3D_SCORE_FIELD)


def validate_gmvp(ht: hl.Table) -> hl.Table:
    """Validate gMVP per-transcript coverage and completeness."""
    return _validate_coverage(ht, ENSEMBL_TRANSCRIPT_ID_FIELD, GMVP_SCORE_FIELD)


def validate_am_isoforms(ht: hl.Table) -> hl.Table:
    """Validate AM isoforms per-transcript coverage and completeness."""
    return _validate_coverage(ht, ENSEMBL_TRANSCRIPT_ID_FIELD, AM_SCORE_FIELD)


def validate_popeve_by_sequence(ht: hl.Table) -> hl.Table:
    """Reconstruct popEVE per-NP sequences and match against UniProt 2021_02."""
    return _reconstruct_and_match_sequences(ht, "NP", "2021_02")


def validate_pai3d_by_sequence(ht: hl.Table) -> hl.Table:
    """Reconstruct PAI3D per-ENST sequences and match against UniProt 2021_02."""
    return _reconstruct_and_match_sequences(ht, ENSEMBL_TRANSCRIPT_ID_FIELD, "2021_02")


def validate_gmvp_by_sequence(ht: hl.Table) -> hl.Table:
    """Reconstruct gMVP per-ENST sequences and match against UniProt 2021_02."""
    return _reconstruct_and_match_sequences(ht, ENSEMBL_TRANSCRIPT_ID_FIELD, "2021_02")


def validate_am_isoforms_by_sequence(ht: hl.Table) -> hl.Table:
    """Reconstruct AM isoforms per-ENST sequences and match against UniProt 2021_02."""
    return _reconstruct_and_match_sequences(ht, ENSEMBL_TRANSCRIPT_ID_FIELD, "2021_02")


# ---------------------------------------------------------------------------
# Log functions
# ---------------------------------------------------------------------------


def log_uniprot_validation_summary(
    ht: hl.Table,
    score_name: str,
    query_reasons: bool = False,
) -> None:
    """
    Log summary statistics from a UniProt isoform mapping validation table.

    Works with the output of any VALIDATORS entry (any table with ``resolved``,
    ``uniprot_found``, and ``seq_len_match`` fields, keyed by a UniProt
    accession field).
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

    msg = (
        f"{score_name} UniProt mapping validation summary:\n"
        f"  Total proteins:             {counts.n_total}\n"
        f"  Resolved bare → isoform ID: {counts.n_resolved}\n"
        f"  Found in UniProt HT:        {counts.n_found}\n"
        f"  Sequence length match:      {counts.n_match}\n"
        f"  Sequence length mismatch:   {counts.n_mismatch}\n"
        f"  Not found in UniProt HT:    {counts.n_not_found}"
    )
    if has_gencode_v38:
        msg += (
            f"\n  GENCODE v38 found (by enst):{counts.n_gencode_v38_found}\n"
            f"  GENCODE v38 length match:   {counts.n_gencode_v38_match}"
        )
    logger.info(msg)

    has_problems = counts.n_mismatch > 0 or counts.n_not_found > 0

    if has_problems:
        problematic_ht = ht.filter(
            ~ht.uniprot_found | (ht.uniprot_found & ~ht.seq_len_match)
        )

        if query_reasons:
            # Lazy import to avoid load-time dependency on uniprot utils.
            from genetics_gym.utils.uniprot import (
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
            f"{VSM_VALIDATION_PATH}/{score_key}_problematic.ht",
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


def log_popeve_validation_summary(ht, score_name):
    """Log coverage statistics from the popEVE validation table."""
    n_proteins = ht.count()
    stats = ht.aggregate(
        hl.struct(
            total_variants=hl.agg.sum(ht.n_variants),
            proteins_with_missing=hl.agg.count_where(ht.n_missing_score > 0),
            global_max_aa_pos=hl.agg.max(ht.max_aa_pos),
        )
    )
    logger.info(
        f"{score_name} coverage validation summary:\n"
        f"  Total proteins (NP IDs):     {n_proteins}\n"
        f"  Total variants:              {stats.total_variants}\n"
        f"  Proteins with missing score: {stats.proteins_with_missing}\n"
        f"  Global max aa_pos:           {stats.global_max_aa_pos}"
    )

    if stats.proteins_with_missing > 0:
        logger.warning(f"{score_name}: proteins with missing score values:")
        ht.filter(ht.n_missing_score > 0).show()


def log_rasp_coverage_summary(ht, score_name):
    """Log RaSP coverage and completeness statistics."""
    _log_coverage_summary(ht, score_name, "proteins (UniProt IDs)")


def log_pai3d_validation_summary(ht, score_name):
    """Log PAI3D coverage and completeness statistics."""
    _log_coverage_summary(ht, score_name, "transcripts (ENST)")


def log_gmvp_validation_summary(ht, score_name):
    """Log gMVP coverage and completeness statistics."""
    _log_coverage_summary(ht, score_name, "transcripts (ENST)")


def log_am_isoforms_validation_summary(ht, score_name):
    """Log AM isoforms coverage and completeness statistics."""
    _log_coverage_summary(ht, score_name, "transcripts (ENST)")


def log_popeve_sequence_validation_summary(ht, score_name):
    """Log popEVE sequence → UniProt match results."""
    _log_sequence_match_summary(ht, score_name, "proteins (NP IDs)")


def log_pai3d_sequence_validation_summary(ht, score_name):
    """Log PAI3D sequence → UniProt match results."""
    _log_sequence_match_summary(ht, score_name, "transcripts (ENST)")


def log_gmvp_sequence_validation_summary(ht, score_name):
    """Log gMVP sequence → UniProt match results."""
    _log_sequence_match_summary(ht, score_name, "transcripts (ENST)")


def log_am_isoforms_sequence_validation_summary(ht, score_name):
    """Log AM isoforms sequence → UniProt match results."""
    _log_sequence_match_summary(ht, score_name, "transcripts (ENST)")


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
    "rasp": (validate_rasp_coverage, log_rasp_coverage_summary, "RaSP"),
    "popeve": (validate_popeve, log_popeve_validation_summary, "popEVE"),
    "am_isos": (
        validate_am_isoforms,
        log_am_isoforms_validation_summary,
        "AM isoforms",
    ),
    "pai3d": (validate_pai3d, log_pai3d_validation_summary, "PrimateAI-3D"),
    "gmvp": (validate_gmvp, log_gmvp_validation_summary, "gMVP"),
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
    "gmvp": (
        validate_gmvp_by_sequence,
        log_gmvp_sequence_validation_summary,
        "gMVP",
    ),
}
