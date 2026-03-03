"""Annotate GENCODE CDS table with UniProt sequence matches across releases.

For each GENCODE transcript, finds all UniProt entries (across all releases
and databases) whose protein sequence exactly matches the GENCODE translation
sequence. The output is the GENCODE CDS table with an added `uniprot_matches`
field (array<struct>).
"""
import argparse
import logging

import hail as hl

from resources.resources import (
    GENCODE_CDS,
    GENCODE_UNIPROT_MAP,
    UNIPROT_MAPPING_RESOURCES,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("make_gencode_uniprot_map")
logger.setLevel(logging.INFO)


def make_gencode_uniprot_map(cds_ht: hl.Table) -> hl.Table:
    """
    Annotate GENCODE CDS table with UniProt sequence matches across all releases.

    Unions all UniProt HTs (sprot + trembl across all releases), groups by protein
    sequence, and annotates each GENCODE transcript with the list of matching
    UniProt entries.

    :param cds_ht: GENCODE CDS Hail Table (gencode_v39_cds.ht), keyed by enst.
    :return: Hail Table with added ``uniprot_matches`` field
        (array<struct{release, db, uniprot_id, entry_name, uniprot_isoform_id,
        isoform_canonical, ensembl_enst_id}>).
    """
    # Load and union all UniProt HTs, tagging each row with release and db.
    parts = []
    for release, dbs in UNIPROT_MAPPING_RESOURCES.items():
        for db, resource in dbs.items():
            logger.info(f"Loading UniProt HT: {release}/{db} from {resource.path}")
            ht = resource.ht()
            ht = ht.select(
                "sequence",
                "uniprot_id",
                "entry_name",
                "uniprot_isoform_id",
                "isoform_canonical",
                "ensembl_enst_id",
            )
            ht = ht.annotate(release=release, db=db)
            ht = ht.key_by()
            parts.append(ht)

    combined = parts[0]
    for part in parts[1:]:
        combined = combined.union(part)

    # Group by sequence → collect all matching UniProt entries per sequence.
    matches_ht = combined.group_by("sequence").aggregate(
        uniprot_matches=hl.agg.collect(
            hl.struct(
                release=combined.release,
                db=combined.db,
                uniprot_id=combined.uniprot_id,
                entry_name=combined.entry_name,
                uniprot_isoform_id=combined.uniprot_isoform_id,
                isoform_canonical=combined.isoform_canonical,
                ensembl_enst_id=combined.ensembl_enst_id,
            )
        )
    )

    # Annotate GENCODE CDS (keyed by enst) with UniProt matches via sequence lookup.
    cds_ht = cds_ht.annotate(
        uniprot_matches=matches_ht[cds_ht.sequence].uniprot_matches
    )

    return cds_ht


def main(args):
    """Main function to create GENCODE-UniProt sequence map."""
    hl.init(
        log="/make_gencode_uniprot_map.log",
        tmp_dir=args.tmp_dir,
    )

    logger.info("Loading GENCODE CDS table.")
    cds_ht = GENCODE_CDS.ht()

    logger.info("Annotating with UniProt sequence matches.")
    ht = make_gencode_uniprot_map(cds_ht)

    logger.info(f"Writing output to {GENCODE_UNIPROT_MAP.path}")
    ht = ht.checkpoint(GENCODE_UNIPROT_MAP.path, overwrite=args.overwrite)
    n_total = ht.count()
    n_matched = ht.filter(hl.is_defined(ht.uniprot_matches)).count()
    logger.info(
        f"Done. {n_total} transcripts total, {n_matched} with UniProt matches."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=(
            "Annotate GENCODE CDS table with UniProt sequence matches across all "
            "releases. Paths are defined in resources/resources.py."
        )
    )
    parser.add_argument(
        "--overwrite",
        help="Whether to overwrite output files.",
        action="store_true",
    )
    parser.add_argument(
        "--tmp-dir",
        help="Temporary directory for Hail.",
        default="gs://gnomad-tmp-4day/genetics_gym/linkers/make_gencode_uniprot_map",
    )

    args = parser.parse_args()
    main(args)
