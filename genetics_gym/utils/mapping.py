"""Mapping functions for resolving VSM identifiers to UniProt."""

import logging

import hail as hl

from genetics_gym.resources.constants import (
    AA_POS_FIELD,
    AA_REF_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    UNIPROT_ENTRY_FIELD,
    UNIPROT_ID_FIELD,
    UNIPROT_ISOFORM_FIELD,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_map")
logger.setLevel(logging.INFO)


def map_esm1b(ht: hl.Table, uniprot_ht: hl.Table) -> hl.Table:
    """
    Map ESM1B raw UniProt accessions to resolved isoform IDs.

    ESM1B's raw ``uniprot`` field uses bare accessions for canonical isoforms
    (e.g. "O75030") and full isoform IDs for non-canonical isoforms (e.g.
    "O75030-2"). This function resolves them to UniProt isoform mapping HT
    entries using the sprot HT.

    Adds the following fields:

    - ``uniprot_map_id``: the UniProt HT ``id`` field (e.g. "O75030-1"),
      used as the primary lookup key for validation
    - ``uniprot_id``: bare UniProt accession (e.g. "O75030")
    - ``uniprot_isoform``: resolved isoform ID (e.g. "O75030-1")
    - ``original_uniprot_isoform_id``: the original ``uniprot`` value

    Output schema::

        Row fields:
            'uniprot_map_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot': str
            'esm1b': float64
            'uniprot_id': str
            'uniprot_isoform': str
            'original_uniprot_isoform_id': str

        Key: ['uniprot_map_id', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported ESM1B HT with a ``uniprot`` field.
    :param uniprot_ht: UniProt sprot isoform mapping HT (unkeyed).
    :return: HT with resolved UniProt isoform IDs, re-keyed by
        ``uniprot_map_id``.
    """
    # Key the sprot HT to match ESM1B's raw 'uniprot' field format:
    #   - canonical isoforms: bare accession (e.g. "O75030")
    #   - non-canonical isoforms: full isoform ID (e.g. "O75030-2")
    uniprot_ht = uniprot_ht.key_by(
        esm1b_uniprot_id=hl.if_else(
            uniprot_ht.isoform_canonical,
            uniprot_ht.uniprot_id,
            uniprot_ht.uniprot_isoform_id,
        )
    ).cache()

    keyed_uniprot = uniprot_ht[ht.uniprot]
    ht = ht.annotate(
        uniprot_map_id=keyed_uniprot.id,
        **{
            UNIPROT_ID_FIELD: keyed_uniprot.uniprot_id,
            UNIPROT_ISOFORM_FIELD: keyed_uniprot.uniprot_isoform_id,
        },
        original_uniprot_isoform_id=ht.uniprot,
    )
    ht = ht.key_by("uniprot_map_id", "aa_pos", "aa_ref", "aa_alt")

    return ht


def map_bare_uniprot(ht: hl.Table, uniprot_ht: hl.Table) -> hl.Table:
    """
    Map bare UniProt accessions to canonical isoform IDs.

    For scores that use only canonical isoforms (e.g. MisFit, RaSP,
    ProteinMPNN, AlphaMissense canonical). Resolves bare ``uniprot_id``
    accessions (e.g. "Q99972") to their canonical isoform ID (e.g.
    "Q99972-1").

    Adds the following fields:

    - ``uniprot_map_id``: the UniProt HT ``id`` field for the canonical
      isoform entry
    - ``uniprot_isoform``: resolved canonical isoform ID (e.g. "Q99972-1"),
      falling back to bare ``uniprot_id`` if not found in the UniProt HT

    Output schema (MisFit)::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'enst': str
            'ensembl_version': str
            'MisFit_D': float64
            'MisFit_S': float64
            'uniprot_map_id': str
            'uniprot_isoform': str

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    Output schema (RaSP)::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'rasp_score': float64
            'uniprot_map_id': str
            'uniprot_isoform': str

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    Output schema (ProteinMPNN)::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'proteinmpnn_llr': float64
            'uniprot_map_id': str
            'uniprot_isoform': str

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    Output schema (AlphaMissense canonical)::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'AM_score': float64
            'consequence': str
            'uniprot_map_id': str
            'uniprot_isoform': str

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported HT with a ``uniprot_id`` field.
    :param uniprot_ht: UniProt union HT (unkeyed).
    :return: HT with resolved canonical isoform IDs.
    """
    # Filter to canonical isoforms and key by uniprot_id for lookup.
    uniprot_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical)
    uniprot_ht = uniprot_ht.key_by("uniprot_id").cache()
    ht = ht.annotate(
        uniprot_map_id=uniprot_ht[ht[UNIPROT_ID_FIELD]].id,
        **{
            UNIPROT_ISOFORM_FIELD: hl.coalesce(
                uniprot_ht[ht[UNIPROT_ID_FIELD]].uniprot_isoform_id,
                ht[UNIPROT_ID_FIELD],
            )
        },
    )

    return ht


def map_misfit(ht: hl.Table, uniprot_ht: hl.Table) -> hl.Table:
    """
    Map MisFit scores with per-protein sequence length match annotation.

    Extends ``map_bare_uniprot`` with a ``seq_len_match`` boolean indicating
    whether the protein's max scored position equals the canonical sequence
    length from the UniProt release.

    Output schema::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'enst': str
            'ensembl_version': str
            'MisFit_D': float64
            'MisFit_S': float64
            'uniprot_map_id': str
            'uniprot_isoform': str
            'seq_len_match': bool

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported MisFit HT with ``uniprot_id`` and ``aa_pos`` fields.
    :param uniprot_ht: UniProt HT (e.g. 2022_02 sprot+trembl union).
    :return: Mapped HT with ``seq_len_match``.
    """
    ht = map_bare_uniprot(ht, uniprot_ht)

    # Compute max scored position per protein.
    protein_ht = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
    )

    # Get canonical sequence length.
    canonical_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical)
    canonical_ht = canonical_ht.key_by("uniprot_id").select("sequence")
    protein_ht = protein_ht.annotate(
        seq_len=hl.len(canonical_ht[protein_ht[UNIPROT_ID_FIELD]].sequence)
    )
    protein_ht = protein_ht.annotate(
        seq_len_match=protein_ht.max_aa_pos == protein_ht.seq_len
    )
    protein_ht = protein_ht.select("seq_len_match").cache()

    # Log summary.
    counts = protein_ht.aggregate(
        hl.struct(
            total=hl.agg.count(),
            matched=hl.agg.count_where(protein_ht.seq_len_match),
            mismatched=hl.agg.count_where(
                hl.is_defined(protein_ht.seq_len_match) & ~protein_ht.seq_len_match
            ),
            not_found=hl.agg.count_where(hl.is_missing(protein_ht.seq_len_match)),
        )
    )
    logger.info(
        f"MisFit sequence length matching:\n"
        f"  Total proteins:      {counts.total}\n"
        f"  Matched:             {counts.matched}\n"
        f"  Mismatched:          {counts.mismatched}\n"
        f"  Not found:           {counts.not_found}"
    )

    # Annotate mapped HT with per-protein field.
    ht = ht.annotate(**protein_ht[ht[UNIPROT_ID_FIELD]])

    return ht


def _annotate_version_matched(
    ht: hl.Table,
    uniprot_ht: hl.Table,
    fallback_uniprot_ht: hl.Table,
    primary_release: str,
    fallback_release: str,
) -> hl.Table:
    """Annotate a mapped HT with ``uniprot_version_matched`` per protein.

    Computes max ``aa_pos`` per protein, compares against canonical sequence
    lengths from both releases, and annotates each row with the matching
    release label (or missing if neither matches).

    :param ht: Mapped HT (output of ``map_bare_uniprot``).
    :param uniprot_ht: Primary UniProt HT.
    :param fallback_uniprot_ht: Fallback UniProt HT.
    :param primary_release: Label for the primary release.
    :param fallback_release: Label for the fallback release.
    :return: Protein-level HT keyed by ``uniprot_id`` with version info.
    """
    # Compute max scored position per protein.
    protein_ht = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        max_aa_pos=hl.agg.max(ht[AA_POS_FIELD])
    )

    # Get canonical sequence lengths from both releases.
    pc = uniprot_ht.filter(uniprot_ht.isoform_canonical)
    pc = pc.key_by("uniprot_id")
    pc = pc.select(primary_seq_len=hl.len(pc.sequence))

    fc = fallback_uniprot_ht.filter(fallback_uniprot_ht.isoform_canonical)
    fc = fc.key_by("uniprot_id")
    fc = fc.select(fallback_seq_len=hl.len(fc.sequence))

    protein_ht = protein_ht.annotate(
        primary_seq_len=pc[protein_ht[UNIPROT_ID_FIELD]].primary_seq_len,
        fallback_seq_len=fc[protein_ht[UNIPROT_ID_FIELD]].fallback_seq_len,
    )

    # Determine which UniProt version matches.
    protein_ht = protein_ht.annotate(
        uniprot_version_matched=(
            hl.case()
            .when(protein_ht.max_aa_pos == protein_ht.primary_seq_len, primary_release)
            .when(
                protein_ht.max_aa_pos == protein_ht.fallback_seq_len, fallback_release
            )
            .or_missing()
        ),
    )

    return protein_ht


def map_rasp(
    ht: hl.Table,
    uniprot_ht: hl.Table,
    fallback_uniprot_ht: hl.Table,
    primary_release: str = "2021_02",
    fallback_release: str = "2021_03",
) -> hl.Table:
    """
    Map RaSP scores with UniProt version matching and partial score detection.

    Extends ``map_bare_uniprot`` with two additional per-protein annotations:

    - ``uniprot_version_matched``: the UniProt release whose canonical sequence
      length matches the protein's max scored position. Set to
      ``primary_release`` if the primary version matches, ``fallback_release``
      if only the fallback matches, or missing if neither matches (e.g.
      truncated AlphaFold DB v2 structures).
    - ``partial_score``: True if the protein was only partially scored (max
      scored position is less than the canonical sequence length, typically due
      to AlphaFold DB v2 structure truncation at 1,400 residues).

    Output schema::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'rasp_score': float64
            'uniprot_map_id': str
            'uniprot_isoform': str
            'uniprot_version_matched': str
            'partial_score': bool

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported RaSP HT with ``uniprot_id`` and ``aa_pos`` fields.
    :param uniprot_ht: Primary UniProt HT (e.g. 2021_02).
    :param fallback_uniprot_ht: Fallback UniProt HT (e.g. 2021_03).
    :param primary_release: Label for the primary UniProt release.
    :param fallback_release: Label for the fallback UniProt release.
    :return: Mapped HT with ``uniprot_version_matched`` and ``partial_score``.
    """
    ht = map_bare_uniprot(ht, uniprot_ht)

    protein_ht = _annotate_version_matched(
        ht, uniprot_ht, fallback_uniprot_ht, primary_release, fallback_release
    )

    # Partial score: max scored position < canonical seq len.
    canonical_seq_len = hl.coalesce(
        protein_ht.primary_seq_len, protein_ht.fallback_seq_len
    )
    protein_ht = protein_ht.annotate(
        partial_score=protein_ht.max_aa_pos < canonical_seq_len
    )

    protein_ht = protein_ht.select("uniprot_version_matched", "partial_score").cache()

    # Log version matching summary.
    counts = protein_ht.aggregate(
        hl.struct(
            total=hl.agg.count(),
            primary=hl.agg.count_where(
                protein_ht.uniprot_version_matched == primary_release
            ),
            fallback=hl.agg.count_where(
                protein_ht.uniprot_version_matched == fallback_release
            ),
            unmatched=hl.agg.count_where(
                hl.is_missing(protein_ht.uniprot_version_matched)
            ),
            partial=hl.agg.count_where(protein_ht.partial_score),
        )
    )
    logger.info(
        f"RaSP version matching:\n"
        f"  Total proteins:      {counts.total}\n"
        f"  Matched {primary_release}:   {counts.primary}\n"
        f"  Matched {fallback_release}:   {counts.fallback}\n"
        f"  Unmatched:           {counts.unmatched}\n"
        f"  Partial score:       {counts.partial}"
    )

    # Annotate mapped HT with per-protein fields.
    ht = ht.annotate(**protein_ht[ht[UNIPROT_ID_FIELD]])

    return ht


def map_proteinmpnn(
    ht: hl.Table,
    uniprot_ht: hl.Table,
    fallback_uniprot_ht: hl.Table,
    primary_release: str = "2021_02",
    fallback_release: str = "2021_03",
) -> hl.Table:
    """
    Map ProteinMPNN scores with UniProt version matching.

    Extends ``map_bare_uniprot`` with a per-protein ``uniprot_version_matched``
    annotation indicating which UniProt release's canonical sequence length
    matches the protein's max scored position.

    Output schema::

        Row fields:
            'uniprot_id': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'proteinmpnn_llr': float64
            'uniprot_map_id': str
            'uniprot_isoform': str
            'uniprot_version_matched': str

        Key: ['uniprot_id', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported ProteinMPNN HT with ``uniprot_id`` and ``aa_pos``.
    :param uniprot_ht: Primary UniProt HT (e.g. 2021_02).
    :param fallback_uniprot_ht: Fallback UniProt HT (e.g. 2021_03).
    :param primary_release: Label for the primary UniProt release.
    :param fallback_release: Label for the fallback UniProt release.
    :return: Mapped HT with ``uniprot_version_matched``.
    """
    ht = map_bare_uniprot(ht, uniprot_ht)

    protein_ht = _annotate_version_matched(
        ht,
        uniprot_ht,
        fallback_uniprot_ht,
        primary_release,
        fallback_release,
    )

    protein_ht = protein_ht.select("uniprot_version_matched").cache()

    # Log version matching summary.
    counts = protein_ht.aggregate(
        hl.struct(
            total=hl.agg.count(),
            primary=hl.agg.count_where(
                protein_ht.uniprot_version_matched == primary_release
            ),
            fallback=hl.agg.count_where(
                protein_ht.uniprot_version_matched == fallback_release
            ),
            unmatched=hl.agg.count_where(
                hl.is_missing(protein_ht.uniprot_version_matched)
            ),
        )
    )
    logger.info(
        f"ProteinMPNN version matching:\n"
        f"  Total proteins:      {counts.total}\n"
        f"  Matched {primary_release}:   {counts.primary}\n"
        f"  Matched {fallback_release}:   {counts.fallback}\n"
        f"  Unmatched:           {counts.unmatched}"
    )

    # Annotate mapped HT with per-protein field.
    ht = ht.annotate(**protein_ht[ht[UNIPROT_ID_FIELD]])

    return ht


def map_cpt(
    ht: hl.Table,
    uniprot_ht: hl.Table,
    fallback_uniprot_ht: hl.Table,
    primary_release: str = "2021_02",
    fallback_release: str = "2022_02",
) -> hl.Table:
    """
    Map CPT UniProt entry names to accession IDs with version matching.

    CPT files are named by UniProt entry name (e.g. ``TYRO_HUMAN.csv.gz``).
    This function resolves entry names to bare UniProt accession IDs and
    canonical isoform IDs using the UniProt HT, then annotates each protein
    with the UniProt release whose canonical sequence length matches the
    protein's max scored position.

    Adds the following fields:

    - ``uniprot_map_id``: the UniProt HT ``id`` field for the canonical entry
    - ``uniprot_id``: bare UniProt accession (e.g. "P07949"), null if entry
      name not found
    - ``uniprot_isoform``: resolved canonical isoform ID
    - ``entry_name_source``: the UniProt release where the entry name was
      resolved (primary or fallback)
    - ``uniprot_version_matched``: the UniProt release whose canonical sequence
      length matches the protein's max scored position

    Output schema::

        Row fields:
            'uniprot_entry': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'cpt1_score': float64
            'uniprot_map_id': str
            'uniprot_id': str
            'uniprot_isoform': str
            'entry_name_source': str
            'uniprot_version_matched': str

        Key: ['uniprot_entry', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported CPT HT with a ``uniprot_entry`` field.
    :param uniprot_ht: Primary UniProt union HT (unkeyed). Used for entry name
        resolution; entries not found fall back to ``fallback_uniprot_ht``.
    :param fallback_uniprot_ht: Fallback UniProt HT (e.g. 2021_03).
    :param primary_release: Label for the primary UniProt release.
    :param fallback_release: Label for the fallback UniProt release.
    :return: HT with resolved UniProt accession IDs and version matching.
    """
    # Filter to canonical isoforms and key by entry_name for lookup.
    canonical_ht = (
        uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("entry_name").cache()
    )
    fallback_canonical_ht = (
        fallback_uniprot_ht.filter(fallback_uniprot_ht.isoform_canonical)
        .key_by("entry_name")
        .cache()
    )

    # Try primary first, fall back for entry names not found in primary.
    primary = canonical_ht[ht[UNIPROT_ENTRY_FIELD]]
    fallback = fallback_canonical_ht[ht[UNIPROT_ENTRY_FIELD]]
    ht = ht.annotate(
        uniprot_map_id=hl.coalesce(primary.id, fallback.id),
        entry_name_source=hl.if_else(
            hl.is_defined(primary.id), primary_release, fallback_release
        ),
        **{
            UNIPROT_ID_FIELD: hl.coalesce(primary.uniprot_id, fallback.uniprot_id),
            UNIPROT_ISOFORM_FIELD: hl.coalesce(
                primary.uniprot_isoform_id,
                primary.uniprot_id,
                fallback.uniprot_isoform_id,
                fallback.uniprot_id,
            ),
        },
    )

    protein_ht = _annotate_version_matched(
        ht,
        uniprot_ht,
        fallback_uniprot_ht,
        primary_release,
        fallback_release,
    )

    # Propagate entry_name_source to protein level (all rows for a protein
    # share the same source).
    entry_src_ht = ht.group_by(UNIPROT_ID_FIELD).aggregate(
        entry_name_source=hl.agg.take(ht.entry_name_source, 1)[0]
    )
    protein_ht = protein_ht.annotate(
        entry_name_source=entry_src_ht[protein_ht[UNIPROT_ID_FIELD]].entry_name_source,
    )
    protein_ht = protein_ht.select(
        "entry_name_source", "uniprot_version_matched"
    ).cache()

    # Log version matching summary.
    counts = protein_ht.aggregate(
        hl.struct(
            total=hl.agg.count(),
            entry_primary=hl.agg.count_where(
                protein_ht.entry_name_source == primary_release
            ),
            entry_fallback=hl.agg.count_where(
                protein_ht.entry_name_source == fallback_release
            ),
            seq_primary=hl.agg.count_where(
                protein_ht.uniprot_version_matched == primary_release
            ),
            seq_fallback=hl.agg.count_where(
                protein_ht.uniprot_version_matched == fallback_release
            ),
            unmatched=hl.agg.count_where(
                hl.is_missing(protein_ht.uniprot_version_matched)
            ),
        )
    )
    logger.info(
        f"CPT mapping summary:\n"
        f"  Total proteins:              {counts.total}\n"
        f"  Entry name from {primary_release}:  {counts.entry_primary}\n"
        f"  Entry name from {fallback_release}:  {counts.entry_fallback}\n"
        f"  Seq len matched {primary_release}:   {counts.seq_primary}\n"
        f"  Seq len matched {fallback_release}:   {counts.seq_fallback}\n"
        f"  Seq len unmatched:           {counts.unmatched}"
    )

    # Annotate mapped HT with per-protein fields. Drop row-level
    # entry_name_source first to avoid collision with the protein-level version.
    ht = ht.drop("entry_name_source")
    ht = ht.annotate(**protein_ht[ht[UNIPROT_ID_FIELD]])

    return ht


# NP accessions with known aa_ref errors at position 1 (L instead of M).
# Verified against RefSeq protein FASTA (2026-03-10): all three have M at
# position 1, but popEVE data has L. The actual RefSeq sequences match
# UniProt in all releases tested.
_POPEVE_POSITION1_FIX_NPS = hl.literal(
    {"NP_001091974.1", "NP_001230115.1", "NP_951038.1"}
)


def map_popeve(
    ht: hl.Table,
    uniprot_ht: hl.Table,
    fallback_uniprot_ht: hl.Table,
    primary_release: str = "2021_02",
    fallback_release: str = "2025_10",
) -> hl.Table:
    """
    Map popEVE RefSeq NP accessions to UniProt IDs via sequence matching.

    popEVE uses RefSeq NP accessions as protein identifiers, not UniProt IDs.
    This function reconstructs protein sequences from per-position ``aa_ref``
    values, then matches them against UniProt release sequences to resolve
    NP → UniProt ID mappings.

    Three NP accessions (NP_001091974.1, NP_001230115.1, NP_951038.1) have a
    known data error where ``aa_ref`` at position 1 is ``L`` instead of ``M``
    (verified against RefSeq FASTA). These are corrected before sequence
    matching and flagged with ``aa_ref_corrected=True``.

    UniProt 2021_02 is the primary release (matches the AlphaFold DB v2
    proteome used by popEVE's structure-based scoring). 2025_10 is the
    fallback, recovering ~264 additional NPs whose sequences entered UniProt
    after the 2021_02 release. Together, these two releases cover every NP
    that matches any of our five tested releases (2021_02 through 2025_10).
    The ~286 remaining unmatched NPs are genuine RefSeq-only isoforms (283),
    retired NP accessions (4), or were recovered by the L→M correction (3).

    Adds the following per-NP fields:

    - ``uniprot_map_id``: the UniProt HT ``id`` field (e.g. "Q9P1T7-1")
    - ``uniprot_id``: bare UniProt accession matched by sequence, or missing
    - ``uniprot_isoform``: resolved isoform ID (e.g. "Q9P1T7-1")
    - ``uniprot_version_matched``: which UniProt release matched (primary or
      fallback label), or missing if neither
    - ``aa_ref_corrected``: True if ``aa_ref`` at position 1 was corrected
      from L to M for this NP (only at position 1 rows)
    - ``no_uniprot_match``: True if the NP's sequence could not be matched
      to any UniProt entry in either release

    Output schema::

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
            'uniprot_map_id': str
            'uniprot_id': str
            'uniprot_isoform': str
            'uniprot_version_matched': str
            'aa_ref_corrected': bool
            'no_uniprot_match': bool

        Key: ['NP', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported popEVE HT keyed by ``[NP, aa_pos, aa_ref, aa_alt]``.
    :param uniprot_ht: Primary UniProt HT (e.g. 2021_02 union, unkeyed).
    :param fallback_uniprot_ht: Fallback UniProt HT (e.g. 2025_10 union).
    :param primary_release: Label for the primary UniProt release.
    :param fallback_release: Label for the fallback UniProt release.
    :return: Mapped HT with UniProt annotations.
    """
    # Fix known L→M errors at position 1 for 3 NPs.
    is_corrected = (
        _POPEVE_POSITION1_FIX_NPS.contains(ht.NP)
        & (ht[AA_POS_FIELD] == 1)
        & (ht[AA_REF_FIELD] == "L")
    )
    ht = ht.annotate(aa_ref_corrected=is_corrected)
    # Re-key after correcting aa_ref: unkey, fix, re-key.
    ht = ht.key_by()
    ht = ht.annotate(
        **{AA_REF_FIELD: hl.if_else(ht.aa_ref_corrected, "M", ht[AA_REF_FIELD])}
    )
    ht = ht.key_by("NP", AA_POS_FIELD, AA_REF_FIELD, "aa_alt")

    # Reconstruct protein sequences per NP from aa_ref values.
    pos_ht = ht.group_by("NP", AA_POS_FIELD).aggregate(
        aa_ref=hl.agg.take(ht[AA_REF_FIELD], 1)[0]
    )
    seq_ht = pos_ht.group_by("NP").aggregate(
        pairs=hl.agg.collect(hl.struct(pos=pos_ht[AA_POS_FIELD], ref=pos_ht.aa_ref))
    )
    seq_ht = seq_ht.annotate(
        reconstructed_sequence=hl.str("").join(
            hl.sorted(seq_ht.pairs, key=lambda x: x.pos).map(lambda x: x.ref)
        ),
    ).drop("pairs")
    seq_ht = seq_ht.key_by("NP").cache()

    # Match reconstructed sequences against UniProt releases.
    primary_by_seq = uniprot_ht.key_by("sequence").select(
        "id", "uniprot_id", "uniprot_isoform_id"
    )
    fallback_by_seq = fallback_uniprot_ht.key_by("sequence").select(
        "id", "uniprot_id", "uniprot_isoform_id"
    )

    primary_match = primary_by_seq[seq_ht.reconstructed_sequence]
    fallback_match = fallback_by_seq[seq_ht.reconstructed_sequence]

    np_ht = seq_ht.select(
        uniprot_map_id=hl.coalesce(primary_match.id, fallback_match.id),
        **{
            UNIPROT_ID_FIELD: hl.coalesce(
                primary_match.uniprot_id, fallback_match.uniprot_id
            ),
            UNIPROT_ISOFORM_FIELD: hl.coalesce(
                primary_match.uniprot_isoform_id,
                fallback_match.uniprot_isoform_id,
            ),
        },
        uniprot_version_matched=(
            hl.case()
            .when(hl.is_defined(primary_match.uniprot_id), primary_release)
            .when(hl.is_defined(fallback_match.uniprot_id), fallback_release)
            .or_missing()
        ),
        no_uniprot_match=(
            hl.is_missing(primary_match.uniprot_id)
            & hl.is_missing(fallback_match.uniprot_id)
        ),
    ).cache()

    # Log mapping summary.
    counts = np_ht.aggregate(
        hl.struct(
            total=hl.agg.count(),
            primary=hl.agg.count_where(
                np_ht.uniprot_version_matched == primary_release
            ),
            fallback=hl.agg.count_where(
                np_ht.uniprot_version_matched == fallback_release
            ),
            unmatched=hl.agg.count_where(np_ht.no_uniprot_match),
        )
    )
    logger.info(
        f"popEVE sequence matching:\n"
        f"  Total NPs:           {counts.total}\n"
        f"  Matched {primary_release}:   {counts.primary}\n"
        f"  Matched {fallback_release}:   {counts.fallback}\n"
        f"  Unmatched:           {counts.unmatched}"
    )

    # Annotate the row-level HT with per-NP fields.
    ht = ht.annotate(**np_ht[ht.NP])

    return ht


def map_pai3d(
    ht: hl.Table,
    translations_ht: hl.Table,
    uniprot_ht: hl.Table,
    fallback_uniprot_ht: hl.Table,
    primary_release: str = "2021_02",
    fallback_release: str = "2025_10",
) -> hl.Table:
    """
    Map PrimateAI-3D ENST IDs to UniProt IDs via GENCODE v35 translation sequences.

    PrimateAI-3D is keyed by Ensembl transcript ID (ENST) and does not include
    UniProt identifiers. This function resolves ENSTs to UniProt IDs by looking
    up each transcript's full protein sequence from the GENCODE v35 translations
    HT and matching it against UniProt release sequences.

    GENCODE v35 translations are used (rather than reconstructing sequences from
    scored positions) because PrimateAI-3D does not score position 1 (the start
    methionine) for most transcripts, making reconstructed sequences incomplete.

    UniProt 2021_02 is the primary release (matches the AlphaFold DB v1 proteome
    used for PrimateAI-3D's 3D-CNN input structures). 2025_10 is the fallback,
    recovering ~181 additional ENSTs. Together, these two releases cover every
    ENST that matches any of our five tested releases. The ~25 remaining
    unmatched ENSTs (in GENCODE v35) have no UniProt equivalent in any release.
    An additional ~104 PAI3D ENSTs are absent from GENCODE v35 entirely.

    Adds the following per-ENST fields:

    - ``uniprot_map_id``: the UniProt HT ``id`` field (e.g. "Q9P1T7-1")
    - ``uniprot_id``: bare UniProt accession matched by sequence, or missing
    - ``uniprot_isoform``: resolved isoform ID (e.g. "Q9P1T7-1")
    - ``uniprot_version_matched``: which UniProt release matched (primary or
      fallback label), or missing if neither
    - ``no_uniprot_match``: True if the ENST's translation sequence could not
      be matched to any UniProt entry in either release (includes ENSTs not
      found in GENCODE v35 translations)

    Output schema::

        Row fields:
            'enst': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'score_PAI3D': float64
            'percentile_PAI3D': float64
            'uniprot_map_id': str
            'uniprot_id': str
            'uniprot_isoform': str
            'uniprot_version_matched': str
            'no_uniprot_match': bool

        Key: ['enst', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported PrimateAI-3D HT keyed by ``[enst, aa_pos, aa_ref, aa_alt]``.
    :param translations_ht: GENCODE v35 translations HT with ``enst`` key and
        ``sequence`` field.
    :param uniprot_ht: Primary UniProt HT (e.g. 2021_02 union, unkeyed).
    :param fallback_uniprot_ht: Fallback UniProt HT (e.g. 2025_10 union).
    :param primary_release: Label for the primary UniProt release.
    :param fallback_release: Label for the fallback UniProt release.
    :return: Mapped HT with UniProt annotations.
    """
    # Filter translations to PAI3D ENSTs.
    pai3d_ensts = ht.group_by("enst").aggregate()
    tl = translations_ht.filter(hl.is_defined(pai3d_ensts[translations_ht.enst]))
    tl = tl.key_by("enst").select("sequence").cache()

    n_pai3d = pai3d_ensts.count()
    n_in_translations = tl.count()
    logger.info(
        f"PrimateAI-3D ENSTs: {n_pai3d}, "
        f"found in GENCODE v35 translations: {n_in_translations}, "
        f"not found: {n_pai3d - n_in_translations}"
    )

    # Match translation sequences against UniProt releases.
    primary_by_seq = uniprot_ht.key_by("sequence").select(
        "id", "uniprot_id", "uniprot_isoform_id"
    )
    fallback_by_seq = fallback_uniprot_ht.key_by("sequence").select(
        "id", "uniprot_id", "uniprot_isoform_id"
    )

    primary_match = primary_by_seq[tl.sequence]
    fallback_match = fallback_by_seq[tl.sequence]

    enst_ht = tl.select(
        uniprot_map_id=hl.coalesce(primary_match.id, fallback_match.id),
        **{
            UNIPROT_ID_FIELD: hl.coalesce(
                primary_match.uniprot_id, fallback_match.uniprot_id
            ),
            UNIPROT_ISOFORM_FIELD: hl.coalesce(
                primary_match.uniprot_isoform_id,
                fallback_match.uniprot_isoform_id,
            ),
        },
        uniprot_version_matched=(
            hl.case()
            .when(hl.is_defined(primary_match.uniprot_id), primary_release)
            .when(hl.is_defined(fallback_match.uniprot_id), fallback_release)
            .or_missing()
        ),
        no_uniprot_match=(
            hl.is_missing(primary_match.uniprot_id)
            & hl.is_missing(fallback_match.uniprot_id)
        ),
    ).cache()

    # Log mapping summary.
    counts = enst_ht.aggregate(
        hl.struct(
            total=hl.agg.count(),
            primary=hl.agg.count_where(
                enst_ht.uniprot_version_matched == primary_release
            ),
            fallback=hl.agg.count_where(
                enst_ht.uniprot_version_matched == fallback_release
            ),
            unmatched=hl.agg.count_where(enst_ht.no_uniprot_match),
        )
    )
    logger.info(
        f"PrimateAI-3D sequence matching (GENCODE v35 translations):\n"
        f"  Total ENSTs in translations: {counts.total}\n"
        f"  Matched {primary_release}:         {counts.primary}\n"
        f"  Matched {fallback_release}:         {counts.fallback}\n"
        f"  Unmatched:                   {counts.unmatched}"
    )

    # Annotate the row-level HT with per-ENST fields.
    # ENSTs not in translations_ht will get missing for all fields;
    # coalesce no_uniprot_match to True for those.
    ht = ht.annotate(
        uniprot_map_id=enst_ht[ht.enst].uniprot_map_id,
        **{
            UNIPROT_ID_FIELD: enst_ht[ht.enst][UNIPROT_ID_FIELD],
            UNIPROT_ISOFORM_FIELD: enst_ht[ht.enst][UNIPROT_ISOFORM_FIELD],
        },
        uniprot_version_matched=enst_ht[ht.enst].uniprot_version_matched,
        no_uniprot_match=hl.coalesce(enst_ht[ht.enst].no_uniprot_match, True),
    )

    return ht


def map_gmvp(
    ht: hl.Table,
    uniprot_ht: hl.Table,
    fallback_uniprot_ht: hl.Table,
    primary_release: str = "2021_02",
    fallback_release: str = "2025_10",
) -> hl.Table:
    """
    Map gMVP ENST IDs to UniProt IDs via sequence reconstruction.

    gMVP is keyed by Ensembl transcript ID (ENST) and does not include
    UniProt identifiers. This function reconstructs protein sequences from
    per-position ``aa_ref`` values per transcript, then matches against UniProt
    release sequences to resolve ENST → UniProt ID mappings.

    gMVP scores all 20 amino acids at every position (including position 1),
    so sequence reconstruction produces complete sequences.

    Adds the following per-ENST fields:

    - ``uniprot_map_id``: the UniProt HT ``id`` field (e.g. "Q9P1T7-1")
    - ``uniprot_id``: bare UniProt accession matched by sequence, or missing
    - ``uniprot_isoform``: resolved isoform ID (e.g. "Q9P1T7-1")
    - ``uniprot_version_matched``: which UniProt release matched (primary or
      fallback label), or missing if neither
    - ``no_uniprot_match``: True if the ENST's reconstructed sequence could not
      be matched to any UniProt entry in either release

    Output schema::

        Row fields:
            'enst': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'gmvp_score': float64
            'uniprot_map_id': str
            'uniprot_id': str
            'uniprot_isoform': str
            'uniprot_version_matched': str
            'no_uniprot_match': bool

        Key: ['enst', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported gMVP HT keyed by ``[enst, aa_pos, aa_ref, aa_alt]``.
    :param uniprot_ht: Primary UniProt HT (e.g. 2021_02 union, unkeyed).
    :param fallback_uniprot_ht: Fallback UniProt HT (e.g. 2025_10 union).
    :param primary_release: Label for the primary UniProt release.
    :param fallback_release: Label for the fallback UniProt release.
    :return: Mapped HT with UniProt annotations.
    """
    enst = ENSEMBL_TRANSCRIPT_ID_FIELD

    # Reconstruct protein sequences per ENST from aa_ref values.
    pos_ht = ht.group_by(enst, AA_POS_FIELD).aggregate(
        aa_ref=hl.agg.take(ht[AA_REF_FIELD], 1)[0]
    )
    seq_ht = pos_ht.group_by(enst).aggregate(
        pairs=hl.agg.collect(hl.struct(pos=pos_ht[AA_POS_FIELD], ref=pos_ht.aa_ref))
    )
    seq_ht = seq_ht.annotate(
        reconstructed_sequence=hl.str("").join(
            hl.sorted(seq_ht.pairs, key=lambda x: x.pos).map(lambda x: x.ref)
        ),
    ).drop("pairs")
    seq_ht = seq_ht.key_by(enst).cache()

    # Match reconstructed sequences against UniProt releases.
    primary_by_seq = uniprot_ht.key_by("sequence").select(
        "id", "uniprot_id", "uniprot_isoform_id"
    )
    fallback_by_seq = fallback_uniprot_ht.key_by("sequence").select(
        "id", "uniprot_id", "uniprot_isoform_id"
    )

    primary_match = primary_by_seq[seq_ht.reconstructed_sequence]
    fallback_match = fallback_by_seq[seq_ht.reconstructed_sequence]

    enst_ht = seq_ht.select(
        uniprot_map_id=hl.coalesce(primary_match.id, fallback_match.id),
        **{
            UNIPROT_ID_FIELD: hl.coalesce(
                primary_match.uniprot_id, fallback_match.uniprot_id
            ),
            UNIPROT_ISOFORM_FIELD: hl.coalesce(
                primary_match.uniprot_isoform_id,
                fallback_match.uniprot_isoform_id,
            ),
        },
        uniprot_version_matched=(
            hl.case()
            .when(hl.is_defined(primary_match.uniprot_id), primary_release)
            .when(hl.is_defined(fallback_match.uniprot_id), fallback_release)
            .or_missing()
        ),
        no_uniprot_match=(
            hl.is_missing(primary_match.uniprot_id)
            & hl.is_missing(fallback_match.uniprot_id)
        ),
    ).cache()

    # Log mapping summary.
    counts = enst_ht.aggregate(
        hl.struct(
            total=hl.agg.count(),
            primary=hl.agg.count_where(
                enst_ht.uniprot_version_matched == primary_release
            ),
            fallback=hl.agg.count_where(
                enst_ht.uniprot_version_matched == fallback_release
            ),
            unmatched=hl.agg.count_where(enst_ht.no_uniprot_match),
        )
    )
    logger.info(
        f"gMVP sequence matching:\n"
        f"  Total ENSTs:         {counts.total}\n"
        f"  Matched {primary_release}:   {counts.primary}\n"
        f"  Matched {fallback_release}:   {counts.fallback}\n"
        f"  Unmatched:           {counts.unmatched}"
    )

    # Annotate the row-level HT with per-ENST fields.
    ht = ht.annotate(**enst_ht[ht[enst]])

    return ht


def map_am_isoforms(
    ht: hl.Table,
    uniprot_ht: hl.Table,
    fallback_uniprot_ht: hl.Table,
    primary_release: str = "2021_02",
    fallback_release: str = "2025_10",
) -> hl.Table:
    """
    Map AlphaMissense isoform ENSTs to UniProt IDs via sequence reconstruction.

    AlphaMissense isoforms is keyed by ENST (GENCODE v32) and does not include
    UniProt identifiers. This function reconstructs protein sequences from
    per-position ``aa_ref`` values per transcript, then matches against UniProt
    release sequences to resolve ENST → UniProt ID mappings.

    Unlike PrimateAI-3D, AlphaMissense isoforms scores position 1 (start
    methionine), so sequence reconstruction produces complete sequences and
    gives a high match rate (~98.3% against 2021_02 alone).

    UniProt 2021_02 is the primary release (confirmed by the Zenodo data release
    metadata). 2025_10 is the fallback for additional coverage.

    Adds the following per-ENST fields:

    - ``uniprot_map_id``: the UniProt HT ``id`` field (e.g. "Q9P1T7-1")
    - ``uniprot_id``: bare UniProt accession matched by sequence, or missing
    - ``uniprot_isoform``: resolved isoform ID (e.g. "Q9P1T7-1")
    - ``uniprot_version_matched``: which UniProt release matched (primary or
      fallback label), or missing if neither
    - ``no_uniprot_match``: True if the ENST's reconstructed sequence could not
      be matched to any UniProt entry in either release

    Output schema::

        Row fields:
            'enst': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'AM_score': float64
            'enst_orig': str
            'uniprot_map_id': str
            'uniprot_id': str
            'uniprot_isoform': str
            'uniprot_version_matched': str
            'no_uniprot_match': bool

        Key: ['enst', 'aa_pos', 'aa_ref', 'aa_alt']

    :param ht: Imported AM isoforms HT keyed by
        ``[enst, aa_pos, aa_ref, aa_alt]``.
    :param uniprot_ht: Primary UniProt HT (e.g. 2021_02 union, unkeyed).
    :param fallback_uniprot_ht: Fallback UniProt HT (e.g. 2025_10 union).
    :param primary_release: Label for the primary UniProt release.
    :param fallback_release: Label for the fallback UniProt release.
    :return: Mapped HT with UniProt annotations.
    """
    enst = ENSEMBL_TRANSCRIPT_ID_FIELD

    # Reconstruct protein sequences per ENST from aa_ref values.
    pos_ht = ht.group_by(enst, AA_POS_FIELD).aggregate(
        aa_ref=hl.agg.take(ht[AA_REF_FIELD], 1)[0]
    )
    seq_ht = pos_ht.group_by(enst).aggregate(
        pairs=hl.agg.collect(hl.struct(pos=pos_ht[AA_POS_FIELD], ref=pos_ht.aa_ref))
    )
    seq_ht = seq_ht.annotate(
        reconstructed_sequence=hl.str("").join(
            hl.sorted(seq_ht.pairs, key=lambda x: x.pos).map(lambda x: x.ref)
        ),
    ).drop("pairs")
    seq_ht = seq_ht.key_by(enst).cache()

    # Match reconstructed sequences against UniProt releases.
    primary_by_seq = uniprot_ht.key_by("sequence").select(
        "id", "uniprot_id", "uniprot_isoform_id"
    )
    fallback_by_seq = fallback_uniprot_ht.key_by("sequence").select(
        "id", "uniprot_id", "uniprot_isoform_id"
    )

    primary_match = primary_by_seq[seq_ht.reconstructed_sequence]
    fallback_match = fallback_by_seq[seq_ht.reconstructed_sequence]

    enst_ht = seq_ht.select(
        uniprot_map_id=hl.coalesce(primary_match.id, fallback_match.id),
        **{
            UNIPROT_ID_FIELD: hl.coalesce(
                primary_match.uniprot_id, fallback_match.uniprot_id
            ),
            UNIPROT_ISOFORM_FIELD: hl.coalesce(
                primary_match.uniprot_isoform_id,
                fallback_match.uniprot_isoform_id,
            ),
        },
        uniprot_version_matched=(
            hl.case()
            .when(hl.is_defined(primary_match.uniprot_id), primary_release)
            .when(hl.is_defined(fallback_match.uniprot_id), fallback_release)
            .or_missing()
        ),
        no_uniprot_match=(
            hl.is_missing(primary_match.uniprot_id)
            & hl.is_missing(fallback_match.uniprot_id)
        ),
    ).cache()

    # Log mapping summary.
    counts = enst_ht.aggregate(
        hl.struct(
            total=hl.agg.count(),
            primary=hl.agg.count_where(
                enst_ht.uniprot_version_matched == primary_release
            ),
            fallback=hl.agg.count_where(
                enst_ht.uniprot_version_matched == fallback_release
            ),
            unmatched=hl.agg.count_where(enst_ht.no_uniprot_match),
        )
    )
    logger.info(
        f"AM isoforms sequence matching:\n"
        f"  Total ENSTs:         {counts.total}\n"
        f"  Matched {primary_release}:   {counts.primary}\n"
        f"  Matched {fallback_release}:   {counts.fallback}\n"
        f"  Unmatched:           {counts.unmatched}"
    )

    # Annotate the row-level HT with per-ENST fields.
    ht = ht.annotate(**enst_ht[ht[enst]])

    return ht
