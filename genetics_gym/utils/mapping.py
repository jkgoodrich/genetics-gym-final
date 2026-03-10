"""Mapping functions for resolving VSM identifiers to UniProt."""

import logging

import hail as hl

from genetics_gym.resources.constants import UNIPROT_ID_FIELD, UNIPROT_ISOFORM_FIELD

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
    "O75030-2"). This function resolves bare accessions to their canonical
    isoform ID (e.g. "O75030-1") using the UniProt sprot HT.

    Adds the following fields:

    - ``uniprot_id``: bare UniProt accession (e.g. "O75030")
    - ``uniprot_isoform``: resolved isoform ID (e.g. "O75030-1")
    - ``original_uniprot_isoform_id``: the original ``uniprot`` value

    :param ht: Imported ESM1B HT with a ``uniprot`` field.
    :param uniprot_ht: UniProt sprot isoform mapping HT (unkeyed).
    :return: HT with resolved UniProt isoform IDs.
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
            # Fall back to the raw uniprot value for entries not in the sprot HT.
            UNIPROT_ID_FIELD: keyed_uniprot.uniprot_id,
            UNIPROT_ISOFORM_FIELD: keyed_uniprot.uniprot_isoform_id,
        },
        original_uniprot_isoform_id=ht.uniprot,
    )
    ht = ht.key_by("uniprot_map_id", "aa_pos", "aa_ref", "aa_alt")

    return ht
