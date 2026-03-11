"""Mapping functions for resolving VSM identifiers to UniProt."""

import logging

import hail as hl

from genetics_gym.resources.constants import (
    AA_POS_FIELD,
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
