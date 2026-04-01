"""Functions for combining scores onto the missense transcript linker."""

import logging

import hail as hl
from gnomad.utils.filtering import add_filters_expr

from genetics_gym.resources.constants import (
    AA_POS_FIELD,
    CANONICAL_TRANSCRIPT_ONLY_SCORES,
    COMBINE_KEY_GROUPS,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    HIGHER_IS_LESS_DELETERIOUS,
    KEY_GROUPS,
    LINKER_KEY_FIELDS,
    SCORE_FIELDS,
    SCORE_UNIPROT_VERSIONS,
    SCORES_NOT_SCORING_POSITION_1,
    SCORES_REQUIRING_AF2,
    UNIPROT_ENTRY_FIELD,
    UNIPROT_ID_FIELD,
    UNIPROT_ISOFORM_FIELD,
    UNIPROT_MAP_ID_FIELD,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_combine")
logger.setLevel(logging.INFO)

# Scores whose mapped HT key must be changed before combining.
# Maps score name -> list of (old_key_field, new_key_field) substitutions.
# The old key field is dropped and the new field (already a row field on the
# mapped HT) takes its place when re-keying by the combine key group.
_REKEY_MAP = {
    # ESM1B: already keyed by uniprot_map_id — no re-key needed.
    # CPT: keyed by uniprot_entry on disk, re-key to uniprot_map_id.
    "cpt": [(UNIPROT_ENTRY_FIELD, UNIPROT_MAP_ID_FIELD)],
    # popEVE: keyed by NP on disk, re-key to uniprot_map_id.
    "popeve": [("NP", UNIPROT_MAP_ID_FIELD)],
    # Scores keyed by uniprot_id on disk, re-key to uniprot_map_id.
    "misfit": [(UNIPROT_ID_FIELD, UNIPROT_MAP_ID_FIELD)],
    "rasp": [(UNIPROT_ID_FIELD, UNIPROT_MAP_ID_FIELD)],
    "proteinmpnn": [(UNIPROT_ID_FIELD, UNIPROT_MAP_ID_FIELD)],
    # PAI3D/gMVP: keyed by enst on disk, re-key to uniprot_map_id to
    # bridge GENCODE version differences (PAI3D uses v35, gMVP uses dbNSFP).
    "pai3d": [(ENSEMBL_TRANSCRIPT_ID_FIELD, UNIPROT_MAP_ID_FIELD)],
    "gmvp": [(ENSEMBL_TRANSCRIPT_ID_FIELD, UNIPROT_MAP_ID_FIELD)],
}


def rekey_base_linker(ht):
    """Rekey the missense transcript linker by the full LINKER_KEY_FIELDS.

    Expects the linker to already have ``aa_pos``, ``aa_ref``, ``aa_alt``,
    and ``enst`` fields. UniProt IDs are resolved per-score at combine time
    from the ``uniprot_match_by_seq`` row field.

    :param ht: Missense transcript linker Hail Table.
    :return: Hail Table rekeyed by LINKER_KEY_FIELDS.
    """
    return ht.key_by(*LINKER_KEY_FIELDS)


def _rekey_score_ht(score_name, ht):
    """Re-key a score HT if needed for the combine join.

    For scores in ``_REKEY_MAP``, applies field substitutions (dropping old
    key fields and re-keying by the combine key group). For all other scores,
    returns the HT unchanged.

    :param score_name: Score resource name.
    :param ht: Score Hail Table.
    :return: Re-keyed Hail Table.
    """
    if score_name not in _REKEY_MAP:
        return ht

    combine_key = KEY_GROUPS[COMBINE_KEY_GROUPS[score_name]]
    old_fields = [old for old, _new in _REKEY_MAP[score_name]]

    ht = ht.key_by()
    for old_field in old_fields:
        ht = ht.drop(old_field)
    ht = ht.key_by(*combine_key)

    return ht


def union_alphamissense(canonical_ht, isos_ht):
    """Union am_canonical and am_isos HTs with canonical priority.

    Both HTs must be keyed by ``(uniprot_map_id, aa_pos, aa_ref, aa_alt)``.
    Where both have a value at the same key, canonical takes priority.

    :param canonical_ht: AlphaMissense canonical mapped HT.
    :param isos_ht: AlphaMissense isoforms mapped HT.
    :return: Unioned HT keyed by ``(uniprot_map_id, aa_pos, aa_ref, aa_alt)``.
    """
    combine_key = KEY_GROUPS[COMBINE_KEY_GROUPS["alphamissense"]]
    score_field = SCORE_FIELDS["alphamissense"][0]

    # Select only the score field from each, keyed by the combine key.
    canonical_ht = canonical_ht.select(score_field)
    isos_ht = isos_ht.select(score_field)

    # Use anti-join: keep all canonical rows, plus isos rows not in canonical.
    isos_only = isos_ht.anti_join(canonical_ht)
    result = canonical_ht.union(isos_only)

    n_canonical = canonical_ht.count()
    n_isos = isos_ht.count()
    n_isos_only = isos_only.count()
    n_result = result.count()
    logger.info(
        f"AlphaMissense union:\n"
        f"  Canonical rows:  {n_canonical}\n"
        f"  Isoform rows:    {n_isos}\n"
        f"  Isoform-only:    {n_isos_only}\n"
        f"  Unioned total:   {n_result}"
    )

    return result


def _resolve_uniprot_match(base_ht, score_name):
    """Filter ``uniprot_match_by_seq`` for a score's UniProt release/db.

    Returns the filtered matches array, the canonical subset, the
    best match (canonical preferred, fallback to first), whether any
    match is from SwissProt, and whether the release has any entries
    (regardless of db). Callers can extract specific fields from
    ``best`` and derive diagnostic booleans from ``matches`` /
    ``canonical``.

    :param base_ht: Base linker Hail Table with ``uniprot_match_by_seq``.
    :param score_name: Score resource name (must be in
        ``SCORE_UNIPROT_VERSIONS``).
    :return: Tuple of ``(matches, canonical, best, has_sprot,
        has_release_match, has_id_conflict)`` — all Hail expressions
        over the ``uniprot_match_by_seq`` array.
    """
    version = SCORE_UNIPROT_VERSIONS[score_name]
    release = version["release"]
    db = version["db"]

    # Filter to entries from this score's UniProt release (regardless of db).
    release_matches = base_ht.uniprot_match_by_seq.filter(
        lambda x: x.release == release
    )
    has_release_match = hl.len(release_matches) > 0

    # Further filter by db if specified.
    if db is not None:
        matches = release_matches.filter(lambda x: x.db == db)
    else:
        matches = release_matches

    # Prefer canonical isoform match, disambiguating by ensembl_enst_id
    # when multiple genes share the same protein sequence (e.g. calmodulins
    # CALM1/CALM2/CALM3 → P0DP23/P0DP24/P0DP25), and preferring SwissProt
    # over TrEMBL (TrEMBL entries are always isoform_canonical=True but
    # are less reliable than reviewed SwissProt non-canonical isoforms).
    canonical = matches.filter(lambda x: x.isoform_canonical)
    enst_matches = matches.filter(
        lambda x: hl.is_defined(x.ensembl_enst_id)
        & x.ensembl_enst_id.split(";")
        .map(lambda e: e.split("\\.")[0])
        .contains(base_ht.enst)
    )
    enst_canonical = enst_matches.filter(lambda x: x.isoform_canonical)
    enst_sprot = enst_matches.filter(lambda x: x.db == "sprot")
    best = (
        hl.case()
        .when(hl.len(enst_canonical) > 0, enst_canonical[0])
        .when(hl.len(enst_sprot) > 0, enst_sprot[0])
        .when(hl.len(enst_matches) > 0, enst_matches[0])
        .when(hl.len(canonical) > 0, canonical[0])
        .when(hl.len(matches) > 0, matches[0])
        .or_missing()
    )
    has_sprot = hl.len(matches.filter(lambda x: x.db == "sprot")) > 0
    has_id_conflict = hl.len(hl.set(matches.map(lambda x: x.uniprot_id))) > 1

    return matches, canonical, best, has_sprot, has_release_match, has_id_conflict


def combine_scores(
    base_ht,
    score_hts,
    gencode_seq_changed=None,
    af2_uniprot_ids=None,
    uniprot_canonical_map=None,
):
    """Annotate a base linker HT with all score fields and missing reasons.

    For each score, indexes the score HT into the base HT using the
    appropriate key group fields. For protein-keyed scores, UniProt IDs
    are resolved per-score from the ``uniprot_match_by_seq`` array field
    using ``SCORE_UNIPROT_VERSIONS``.

    Adds score columns plus negated columns (``_neg`` suffix) for scores
    where higher values mean less deleterious, and a ``missing_reasons``
    struct with one ``set<str>`` per score. Each field is missing when
    the score is present, an empty set when the score is missing with
    no identified reason, or a set containing the applicable reasons
    (built via ``add_filters_expr``):

    - ``"no_uniprot_match"`` — ``uniprot_match_by_seq`` is empty across
      all releases (CDS sequence not found in any UniProt release).
      Only applies to protein-keyed scores.
    - ``"gencode_version_sequence_change"`` — the transcript's protein
      sequence changed between the score's GENCODE version and the
      linker's version (v39), so the UniProt mapping no longer matches.
      Only applies when ``gencode_seq_changed`` is provided.
    - ``"protein_not_in_uniprot_at_score_release"`` — the protein was
      not in UniProt when the score was built; ``uniprot_match_by_seq``
      has entries from later releases but none for the score's release.
      Only applies to protein-keyed scores.
    - ``"only_canonical_isoform_scored"`` — the best match is a
      non-canonical isoform, but the canonical isoform of the same
      gene IS in the score HT.
    - ``"uniprot_isoform_not_scored"`` — the best match is a
      non-canonical isoform; other (non-canonical) isoforms of this
      gene are scored, but not this one.
    - ``"gene_not_scored"`` — the best match is a non-canonical
      isoform and no isoforms of this gene appear in the score HT.
    - ``"sprot_sequence_updated_after_score_release"`` — the protein
      is TrEMBL-only in the score's release, and the SwissProt entry
      (in a later release) had its sequence updated after the score was
      built.  The v39 linker matches the new sequence via TrEMBL, not
      the old SwissProt sequence.
    - ``"trembl_in_score_release"`` — the protein is TrEMBL-only in
      this score's release, but has SwissProt entries in at least one
      other release.
    - ``"all_trembl_and_only_sprot_scored"`` — the protein is in
      TrEMBL (unreviewed) across all releases and was never in
      SwissProt; most scores only cover SwissProt proteins.
    - ``"uniprot_id_conflict"`` — multiple distinct ``uniprot_id``
      values in the filtered matches (e.g. same protein from different
      genes, or replaced entries) and the score HT has no row for the
      resolved ID.  Only applies to protein-keyed scores.
    - ``"protein_not_in_alphafold"`` — the protein's UniProt accession
      is not in the AlphaFold2 database; scores that depend on AF2
      structures (AM, RaSP, ProteinMPNN) cannot cover it.
    - ``"position_1_not_scored"`` — the variant is at amino acid
      position 1 (start methionine), which some scores (e.g. PAI3D)
      do not score.
    - ``"non_canonical_transcript"`` — the transcript is not the
      Ensembl canonical transcript, and the score only covers canonical
      transcripts (e.g. MPC).

    :param base_ht: Rekeyed base linker Hail Table (keyed by
        LINKER_KEY_FIELDS), with ``uniprot_match_by_seq`` row field.
    :param score_hts: Dict of ``{score_name: score_ht}``. Each score HT
        should already be re-keyed (via ``_rekey_score_ht``) and read with
        appropriate partition intervals.
    :param gencode_seq_changed: Optional dict mapping score names to
        Hail boolean expressions indicating whether ANY older GENCODE
        version's protein sequence matched the score's UniProt release
        while the linker version (v39) did not. Built from the GENCODE
        version map's ``uniprot_releases_matched`` field.
    :param af2_uniprot_ids: Optional set of bare UniProt accessions
        present in the AlphaFold2 database. Used to detect
        ``"protein_not_in_alphafold"`` for scores in
        ``SCORES_REQUIRING_AF2``.
    :return: Annotated base Hail Table with all score fields and a
        ``missing_reasons`` struct of per-score sets.
    """
    _UNIPROT_KEY_FIELDS = {
        UNIPROT_MAP_ID_FIELD,
        UNIPROT_ID_FIELD,
        UNIPROT_ISOFORM_FIELD,
    }
    _UNIPROT_FIELD_MAP = {
        UNIPROT_MAP_ID_FIELD: "id",
        UNIPROT_ID_FIELD: "uniprot_id",
        UNIPROT_ISOFORM_FIELD: "uniprot_isoform_id",
    }

    # Collect unique UniProt IDs from each protein-keyed score HT into
    # Python sets. Used with hl.literal().contains() to check if a gene's
    # canonical/other isoforms are scored — avoids table joins during the
    # final write which cause shuffle failures on small clusters.
    _score_map_ids = {}
    _score_bare_ids = {}
    for score_name, score_ht in score_hts.items():
        key_fields = KEY_GROUPS[COMBINE_KEY_GROUPS[score_name]]
        if any(k in _UNIPROT_KEY_FIELDS for k in key_fields):
            id_ht = (
                score_ht.select()
                .key_by(UNIPROT_MAP_ID_FIELD)
                .distinct()
                .checkpoint(hl.utils.new_temp_file("score_ids", "ht"))
            )
            map_ids = set(id_ht[UNIPROT_MAP_ID_FIELD].collect())
            _score_map_ids[score_name] = map_ids
            _score_bare_ids[score_name] = {
                mid.split("-")[0] if mid and "-" in mid else mid
                for mid in map_ids
                if mid is not None
            }
            logger.info(
                f"  {score_name}: {len(map_ids)} unique uniprot_map_ids, "
                f"{len(_score_bare_ids[score_name])} unique genes"
            )

    scores_expr = {}
    reasons_expr = {}
    for score_name, score_ht in score_hts.items():
        key_group = COMBINE_KEY_GROUPS[score_name]
        key_fields = KEY_GROUPS[key_group]
        needs_uniprot = any(k in _UNIPROT_KEY_FIELDS for k in key_fields)

        # Build index expressions, resolving UniProt IDs from the linker's
        # uniprot_match_by_seq array for protein-keyed scores.
        index_exprs = []
        has_matches = None
        has_canonical = None
        has_sprot = None
        has_release_match = None
        has_id_conflict = None
        for k in key_fields:
            if k in _UNIPROT_KEY_FIELDS:
                (
                    matches,
                    canonical,
                    best,
                    has_sprot,
                    has_release_match,
                    has_id_conflict,
                ) = _resolve_uniprot_match(base_ht, score_name)
                has_matches = hl.len(matches) > 0
                has_canonical = hl.len(canonical) > 0
                index_exprs.append(
                    hl.or_missing(has_matches, best[_UNIPROT_FIELD_MAP[k]])
                )
            else:
                index_exprs.append(base_ht[k])

        ht_indexed = score_ht.index(*index_exprs)
        first_field = SCORE_FIELDS[score_name][0]

        for field in SCORE_FIELDS[score_name]:
            scores_expr[field] = ht_indexed[field]
            if HIGHER_IS_LESS_DELETERIOUS[score_name][field]:
                scores_expr[f"{field}_neg"] = -ht_indexed[field]

        # Build per-score missing-reason set.
        score_missing = hl.is_missing(scores_expr[first_field])
        score_filters = {}
        if needs_uniprot and has_matches is not None:
            any_release_match = hl.len(base_ht.uniprot_match_by_seq) > 0
            score_filters["no_uniprot_match"] = ~any_release_match
            release_mismatch = any_release_match & ~has_release_match
            if gencode_seq_changed is not None and score_name in gencode_seq_changed:
                seq_changed = gencode_seq_changed[score_name]
                score_filters["gencode_version_sequence_change"] = (
                    release_mismatch & seq_changed
                )
                score_filters["protein_not_in_uniprot_at_score_release"] = (
                    release_mismatch & ~seq_changed
                )
            else:
                score_filters["protein_not_in_uniprot_at_score_release"] = (
                    release_mismatch
                )
            # Check whether the gene is scored (by best ID or conflict
            # partner). Must be computed before trembl/isoform filters.
            bare_ids_lit = hl.literal(_score_bare_ids[score_name])
            map_ids_lit = hl.literal(_score_map_ids[score_name])
            gene_scored_by_best = bare_ids_lit.contains(best.uniprot_id)
            gene_scored_by_conflict = hl.if_else(
                hl.is_defined(base_ht.uniprot_conflict_status),
                hl.any(
                    base_ht.uniprot_conflict_status.map(
                        lambda cs: bare_ids_lit.contains(cs.uniprot_id)
                    )
                ),
                False,
            )
            gene_scored = gene_scored_by_best | gene_scored_by_conflict

            # Protein is TrEMBL-only in this score's release. This
            # covers both db-specific scores (release has entries but
            # none pass the db filter) and db=None scores (match found
            # but all TrEMBL, score HT has no row). Excluded when gene
            # is scored via conflict (isoform reasons take priority).
            is_trembl_issue = (has_release_match & ~has_matches) | (
                has_matches & has_canonical & ~has_sprot & score_missing
            )
            any_sprot_any_release = (
                hl.len(base_ht.uniprot_match_by_seq.filter(lambda x: x.db == "sprot"))
                > 0
            )
            # Check if a sprot conflict entry had its sequence updated
            # after the score's release.
            # Compare UniProt release strings. Old format: "41.3",
            # new format: "2021_02". New-format releases start with "20"
            # and are always newer than old-format ones. Only flag as
            # "updated after" if the update release uses new format AND
            # is lexicographically after the score's release.
            score_release = SCORE_UNIPROT_VERSIONS[score_name]["release"]
            sprot_seq_updated_after = hl.if_else(
                hl.is_defined(base_ht.uniprot_conflict_status),
                hl.any(
                    base_ht.uniprot_conflict_status.map(
                        lambda cs: (
                            hl.is_defined(cs.first_release_in_swissprot)
                            & hl.is_defined(cs.last_sequence_update_release)
                            & cs.last_sequence_update_release.startswith("20")
                            & (cs.last_sequence_update_release > score_release)
                        )
                    )
                ),
                False,
            )
            score_filters["sprot_sequence_updated_after_score_release"] = (
                is_trembl_issue & any_sprot_any_release & sprot_seq_updated_after
            )
            score_filters["trembl_in_score_release"] = (
                is_trembl_issue
                & any_sprot_any_release
                & ~sprot_seq_updated_after
                & ~gene_scored
            )
            score_filters["all_trembl_and_only_sprot_scored"] = (
                is_trembl_issue & ~any_sprot_any_release
            )

            # Check if any canonical isoform from uniprot_match_by_seq
            # (across all releases) is in the score. Uses actual isoform
            # IDs rather than assuming "-1" is canonical.
            all_canonical_ids = hl.set(
                base_ht.uniprot_match_by_seq.filter(
                    lambda x: x.isoform_canonical & (x.db == "sprot")
                ).map(lambda x: x.id)
            )
            canonical_scored_by_match = hl.any(
                hl.array(all_canonical_ids).map(lambda cid: map_ids_lit.contains(cid))
            )
            # Also check conflict partners via uniprot_canonical_map:
            # look up each conflict partner's canonical isoform ID and
            # check if it's in the score.
            if uniprot_canonical_map is not None:
                canon_map_lit = hl.literal(uniprot_canonical_map)
                canonical_scored_by_conflict = hl.if_else(
                    hl.is_defined(base_ht.uniprot_conflict_status),
                    hl.any(
                        base_ht.uniprot_conflict_status.map(
                            lambda cs: map_ids_lit.contains(
                                hl.or_else(canon_map_lit.get(cs.uniprot_id), "")
                            )
                        )
                    ),
                    False,
                )
            else:
                canonical_scored_by_conflict = hl.literal(False)
            canonical_scored = canonical_scored_by_match | canonical_scored_by_conflict
            score_filters["only_canonical_isoform_scored"] = (
                has_matches
                & score_missing
                & gene_scored
                & canonical_scored
                & any_sprot_any_release
                & ~release_mismatch
                & ~sprot_seq_updated_after
            )
            score_filters["uniprot_isoform_not_scored"] = (
                has_matches
                & score_missing
                & gene_scored
                & ~canonical_scored
                & any_sprot_any_release
                & ~release_mismatch
                & ~sprot_seq_updated_after
            )
            # gene_not_scored: only when no other reason explains the
            # absence (not trembl, not release mismatch, not AF2).
            has_other_reason = release_mismatch | is_trembl_issue
            if score_name in SCORES_REQUIRING_AF2 and af2_uniprot_ids is not None:
                in_af2 = hl.literal(af2_uniprot_ids).contains(best.uniprot_id)
                score_filters["protein_not_in_alphafold"] = (
                    has_matches
                    & score_missing
                    & ~in_af2
                    & ~has_other_reason
                    & ~gene_scored
                )
                score_filters["gene_not_scored"] = (
                    score_missing & ~gene_scored & in_af2 & ~has_other_reason
                )
            else:
                score_filters["gene_not_scored"] = (
                    score_missing & ~gene_scored & ~has_other_reason
                )
        else:
            if score_name in CANONICAL_TRANSCRIPT_ONLY_SCORES:
                score_filters["non_canonical_transcript"] = (
                    ~base_ht.canonical & score_missing
                )
            if score_name in SCORES_NOT_SCORING_POSITION_1:
                score_filters["position_1_not_scored"] = (
                    base_ht[AA_POS_FIELD] == 1
                ) & score_missing
        reasons = (
            add_filters_expr(score_filters) if score_filters else hl.empty_set(hl.tstr)
        )
        reasons_expr[score_name] = hl.or_missing(score_missing, reasons)

    base_ht = base_ht.annotate(
        **scores_expr,
        missing_reasons=hl.struct(**reasons_expr),
    )

    return base_ht
