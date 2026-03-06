"""Create linker tables (GENCODE, UniProt) for Genetics Gym."""

import argparse
import logging

import hail as hl

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_linkers")
logger.setLevel(logging.INFO)


def main(args):
    """Build linker tables for Genetics Gym."""
    hl.init(
        log="/genetics_gym_create_linkers.log",
        tmp_dir=args.tmp_dir,
    )
    overwrite = args.overwrite

    if args.build_gencode_tables:
        from utils.linkers import (
            GENCODE_VERSIONS,
            convert_gencode_transcripts_fasta_to_table,
            explode_gencode_positions,
            make_gencode_cds_table,
        )

        version = args.gencode_version
        if version not in GENCODE_VERSIONS:
            raise ValueError(
                f"GENCODE version {version} not found. "
                f"Available: {list(GENCODE_VERSIONS.keys())}"
            )
        v = GENCODE_VERSIONS[version]
        logger.info(f"Building GENCODE {version} tables...")

        # Build CDS table from GTF.
        cds_ht = make_gencode_cds_table(
            v["gtf_path"], v["cds_path"], overwrite=overwrite
        )
        logger.info(f"CDS table: {cds_ht.count()} rows")

        # Build transcripts table from FASTA.
        transcripts_ht = convert_gencode_transcripts_fasta_to_table(
            v["transcripts_fasta_path"], v["transcripts_path"], overwrite=overwrite
        )
        logger.info(f"Transcripts table: {transcripts_ht.count()} rows")

        # Build translations table from FASTA.
        translations_ht = convert_gencode_transcripts_fasta_to_table(
            v["translations_fasta_path"], v["translations_path"], overwrite=overwrite
        )
        logger.info(f"Translations table: {translations_ht.count()} rows")

        # Build exploded positions table.
        explode_gencode_positions(
            v["cds_path"],
            v["translations_path"],
            v["positions_path"],
            overwrite=overwrite,
        )

    if args.build_uniprot_map:
        from utils.linkers import GENCODE_VERSIONS, make_gencode_uniprot_map

        version = args.gencode_version
        if version not in GENCODE_VERSIONS:
            raise ValueError(
                f"GENCODE version {version} not found. "
                f"Available: {list(GENCODE_VERSIONS.keys())}"
            )
        v = GENCODE_VERSIONS[version]
        logger.info(f"Building GENCODE {version} UniProt map...")
        make_gencode_uniprot_map(
            v["translations_path"],
            v["uniprot_map_path"],
            overwrite=overwrite,
        )

    if args.build_uniprot_isoform_map:
        from utils.uniprot import (
            UNIPROT_INPUT_PATH,
            UNIPROT_ISOFORM_FASTA_PATH,
            UNIPROT_MAPPING_PATH,
            UNIPROT_XML_TAG_PREFIX,
            make_uniprot_isoform_mapping,
        )

        release = args.release
        if release not in UNIPROT_INPUT_PATH:
            raise ValueError(
                f"Release {release} not found. "
                f"Available: {list(UNIPROT_INPUT_PATH.keys())}"
            )
        for db in ["sprot", "trembl"]:
            if db not in UNIPROT_INPUT_PATH[release]:
                raise ValueError(f"Database {db} not found for release {release}")
            logger.info(
                f"Creating UniProt isoform mapping for release {release}, db {db}..."
            )
            ht = make_uniprot_isoform_mapping(
                UNIPROT_INPUT_PATH[release][db],
                tag_prefix=UNIPROT_XML_TAG_PREFIX[release],
                isoform_fasta_path=(
                    UNIPROT_ISOFORM_FASTA_PATH[release] if db == "sprot" else None
                ),
                test_size=args.test_size,
                parse_features=args.parse_features,
            )
            ht.write(UNIPROT_MAPPING_PATH[release][db], overwrite=overwrite)
            logger.info(f"Finished mapping for release {release}, db {db}")

    if args.join_uniprot_mappings:
        from utils.uniprot import UNIPROT_MAPPING_PATH, join_uniprot_isoform_mappings

        if not args.release2:
            raise ValueError("Must specify --release2 when joining mappings")
        release1 = args.release
        release2 = args.release2
        logger.info(f"Joining UniProt mappings: {release1} vs {release2}...")
        ht1 = hl.read_table(UNIPROT_MAPPING_PATH[release1]["sprot"])
        ht1 = ht1.union(hl.read_table(UNIPROT_MAPPING_PATH[release1]["trembl"]))
        ht2 = hl.read_table(UNIPROT_MAPPING_PATH[release2]["sprot"])
        ht2 = ht2.union(hl.read_table(UNIPROT_MAPPING_PATH[release2]["trembl"]))
        ht = join_uniprot_isoform_mappings(
            ht1, ht2, release1=release1, release2=release2
        )
        ht.write(
            UNIPROT_MAPPING_PATH[f"{release1}/{release2}"],
            overwrite=overwrite,
        )
        logger.info(f"Finished joining {release1} vs {release2}")

    if args.extract_human_dat:
        from utils.uniprot import (
            UNIPROT_DAT_PATH,
            UNIPROT_INPUT_PATH,
            extract_human_dat,
        )

        release = args.release
        if release not in UNIPROT_DAT_PATH:
            raise ValueError(
                f"Release {release} not found in UNIPROT_DAT_PATH. "
                f"Available: {list(UNIPROT_DAT_PATH.keys())}"
            )
        extract_human_dat(
            UNIPROT_DAT_PATH[release]["trembl"],
            UNIPROT_INPUT_PATH[release]["trembl"],
            local_input_path=args.local_input_path,
        )
        logger.info(f"Finished extracting human DAT for release {release}")

    if args.build_gencode_v44_cds:
        from resources.resources import GENCODE_V44_CDS_OVERLAP, GENCODE_V44_GTF_PATH
        from utils.linkers import build_gencode_cds_overlap_ht

        logger.info("Building GENCODE v44 CDS overlap table...")
        build_gencode_cds_overlap_ht(
            GENCODE_V44_GTF_PATH,
            GENCODE_V44_CDS_OVERLAP.path,
            overwrite=overwrite,
        )


def get_parser():
    """Build the argument parser for create_linkers."""
    parser = argparse.ArgumentParser(
        description="Create linker tables for Genetics Gym.",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument(
        "--tmp-dir",
        help="Temporary directory for Hail.",
        default="gs://gnomad-tmp-4day/genetics_gym/linkers",
    )
    parser.add_argument(
        "--overwrite",
        help="Whether to overwrite output files.",
        action="store_true",
    )

    # GENCODE tables
    parser.add_argument(
        "--build-gencode-tables",
        help="Build GENCODE CDS, transcripts, translations, and positions tables.",
        action="store_true",
    )
    parser.add_argument(
        "--gencode-version",
        help="GENCODE version to use (default: v39).",
        default="v39",
    )
    parser.add_argument(
        "--build-uniprot-map",
        help="Build GENCODE-UniProt map from translations table.",
        action="store_true",
    )

    # GENCODE v44 CDS overlap
    parser.add_argument(
        "--build-gencode-v44-cds",
        help=(
            "Build the GENCODE v44 CDS overlap table from the GTF. "
            "This pre-builds a locus-level annotation table used by CADD import."
        ),
        action="store_true",
    )

    # UniProt isoform mappings
    parser.add_argument(
        "--build-uniprot-isoform-map",
        help="Build UniProt isoform mapping tables from XML/DAT files.",
        action="store_true",
    )
    parser.add_argument(
        "--release",
        help="UniProt release for isoform mapping (e.g., 2021_04).",
        default=None,
    )
    parser.add_argument(
        "--release2",
        help="Second UniProt release (for joining mappings).",
        default=None,
    )
    parser.add_argument(
        "--test-size",
        type=int,
        default=None,
        help="Limit the number of human entries to process (for testing).",
    )
    parser.add_argument(
        "--parse-features",
        help="Parse FT (Feature Table) lines from UniProt files.",
        action="store_true",
    )
    parser.add_argument(
        "--join-uniprot-mappings",
        help="Join two UniProt isoform mapping releases.",
        action="store_true",
    )
    parser.add_argument(
        "--extract-human-dat",
        help="Extract human entries from a TrEMBL DAT file.",
        action="store_true",
    )
    parser.add_argument(
        "--local-input-path",
        help="Path to a local copy of the TrEMBL DAT file (skips GCS download).",
        default=None,
    )
    return parser


if __name__ == "__main__":
    args = get_parser().parse_args()
    main(args)
