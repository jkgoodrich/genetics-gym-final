"""Create linker tables (GENCODE, UniProt) for Genetics Gym."""

import argparse
import logging

import hail as hl

from resources.resources import (
    BASE_CONTEXT_HT,
    BASE_CONTEXT_RAW_HT,
    COVERAGE_HT,
    GENCODE_VERSIONS,
    METHYLATION_HT,
    MISSENSE_TRANSCRIPT_LINKER,
    MUTATION_RATE_HT,
    UNIPROT_RELEASES,
    VEP_ANNOTATED_CONTEXT,
    get_gencode_resource,
    get_uniprot_resource,
)
from utils.linkers import (
    GENCODE_TRANSLATIONS_COLNAMES,
    build_base_context_ht,
    build_base_context_raw_ht,
    build_gencode_cds_overlap_ht,
    build_missense_transcript_linker,
    convert_fasta_to_table,
    convert_gencode_transcripts_fasta_to_table,
    explode_gencode_positions,
    make_gencode_cds_table,
    make_gencode_uniprot_map,
)
from utils.uniprot import (
    extract_human_dat,
    join_uniprot_isoform_mappings,
    make_uniprot_isoform_mapping,
)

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

    if args.build_base_tables:
        logger.info("Building base context raw table...")
        ht = build_base_context_raw_ht(
            VEP_ANNOTATED_CONTEXT.ht(),
            COVERAGE_HT.ht(),
            METHYLATION_HT.ht(),
            MUTATION_RATE_HT.ht(),
        )
        ht = ht.checkpoint(BASE_CONTEXT_RAW_HT.path, overwrite=overwrite)
        logger.info(f"base_context_raw: {ht.count()} rows")

        logger.info("Building base context table...")
        ht = build_base_context_ht(ht)
        ht = ht.naive_coalesce(5000)
        ht.write(BASE_CONTEXT_HT.path, overwrite=overwrite)

    if args.build_missense_linker:
        logger.info("Building missense transcript linker...")
        ht = build_missense_transcript_linker(BASE_CONTEXT_RAW_HT.ht())
        ht.write(MISSENSE_TRANSCRIPT_LINKER.path, overwrite=overwrite)
        logger.info(f"Missense transcript linker: {ht.count()} rows")

    if args.extract_human_dat:
        release = args.uniprot_release
        extract_human_dat(
            get_uniprot_resource("dat", release, "trembl"),
            get_uniprot_resource("input", release, "trembl"),
            local_input_path=args.uniprot_local_input_path,
        )
        logger.info(f"Finished extracting human DAT for release {release}")

    if args.build_uniprot_isoform_map:
        release = args.uniprot_release
        for db in ["sprot", "trembl"]:
            input_path = get_uniprot_resource("input", release, db)
            tag_prefix = get_uniprot_resource("xml_tag_prefix", release)
            logger.info(
                f"Creating UniProt isoform mapping for release {release}, db {db}..."
            )
            ht = make_uniprot_isoform_mapping(
                input_path,
                tag_prefix=tag_prefix,
                isoform_fasta_path=(
                    get_uniprot_resource("isoform_fasta", release)
                    if db == "sprot"
                    else None
                ),
                test_size=args.uniprot_test_size,
                parse_features=args.uniprot_parse_features,
            )
            ht.write(
                get_uniprot_resource("mapping", release, db).path,
                overwrite=overwrite,
            )
            logger.info(f"Finished mapping for release {release}, db {db}")

    if args.join_uniprot_mappings:
        if not args.uniprot_release2:
            raise ValueError("Must specify --uniprot-release2 when joining mappings")
        release1 = args.uniprot_release
        release2 = args.uniprot_release2
        logger.info(f"Joining UniProt mappings: {release1} vs {release2}...")
        ht1 = get_uniprot_resource("mapping", release1, "sprot").ht()
        ht1 = ht1.union(get_uniprot_resource("mapping", release1, "trembl").ht())
        ht2 = get_uniprot_resource("mapping", release2, "sprot").ht()
        ht2 = ht2.union(get_uniprot_resource("mapping", release2, "trembl").ht())
        ht = join_uniprot_isoform_mappings(
            ht1, ht2, release1=release1, release2=release2
        )
        ht.write(
            get_uniprot_resource("mapping", f"{release1}/{release2}").path,
            overwrite=overwrite,
        )
        logger.info(f"Finished joining {release1} vs {release2}")

    if args.build_gencode_transcripts:
        version = args.gencode_version
        logger.info(f"Building GENCODE {version} transcript-level tables...")
        gtf_ht = hl.experimental.import_gtf(
            get_gencode_resource(version, "gtf"),
            reference_genome="GRCh38",
            skip_invalid_contigs=True,
            force=True,
        )

        transcripts_ht = convert_gencode_transcripts_fasta_to_table(
            get_gencode_resource(version, "transcripts_fasta")
        )
        transcripts_ht = transcripts_ht.checkpoint(
            get_gencode_resource(version, "transcripts").path, overwrite=overwrite
        )
        logger.info(f"Transcripts table: {transcripts_ht.count()} rows")

        translations_ht = convert_fasta_to_table(
            get_gencode_resource(version, "translations_fasta"),
            GENCODE_TRANSLATIONS_COLNAMES,
        )
        translations_ht = translations_ht.checkpoint(
            get_gencode_resource(version, "translations").path, overwrite=overwrite
        )
        logger.info(f"Translations table: {translations_ht.count()} rows")

        cds_ht = make_gencode_cds_table(transcripts_ht, translations_ht, gtf_ht)
        cds_ht = cds_ht.checkpoint(
            get_gencode_resource(version, "cds").path, overwrite=overwrite
        )
        logger.info(f"CDS table: {cds_ht.count()} rows")

    if args.build_gencode_positions:
        version = args.gencode_version
        logger.info(f"Building GENCODE {version} positions table...")
        ht = explode_gencode_positions(get_gencode_resource(version, "cds").ht())
        ht = ht.checkpoint(
            get_gencode_resource(version, "positions").path, overwrite=overwrite
        )
        logger.info(f"Positions table: {ht.count()} rows")

    if args.build_gencode_cds_overlap:
        version = args.gencode_version
        logger.info(f"Building GENCODE {version} CDS overlap table...")
        ht = build_gencode_cds_overlap_ht(
            hl.experimental.import_gtf(
                get_gencode_resource(version, "gtf"),
                reference_genome="GRCh38",
                skip_invalid_contigs=True,
                force=True,
            )
        )
        ht = ht.checkpoint(
            get_gencode_resource(version, "cds_overlap").path, overwrite=overwrite
        )
        logger.info(f"CDS overlap: {ht.count()} loci")

    if args.build_gencode_uniprot_map:
        version = args.gencode_version
        logger.info(f"Building GENCODE {version} UniProt map...")
        cds_ht = get_gencode_resource(version, "cds").ht()

        # Load and union all UniProt mapping HTs.
        parts = []
        for release in UNIPROT_RELEASES:
            for db in ["sprot", "trembl"]:
                logger.info(f"Loading UniProt HT: {release}/{db}")
                ht = get_uniprot_resource("mapping", release, db).ht()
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
        uniprot_ht = parts[0]
        for part in parts[1:]:
            uniprot_ht = uniprot_ht.union(part)

        ht = make_gencode_uniprot_map(cds_ht, uniprot_ht)
        ht.write(get_gencode_resource(version, "uniprot_map").path, overwrite=overwrite)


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

    # Base context tables
    parser.add_argument(
        "--build-base-tables",
        help=(
            "Build base context tables (everything_raw + everything) from the\n"
            "VEP v105 annotated context. Annotates coverage, methylation, mutation\n"
            "rate, and processes VEP consequences."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--build-missense-linker",
        help=(
            "Build missense variant × transcript linker from everything_raw.\n"
            "Requires everything_raw.ht to exist (run --build-base-tables first)."
        ),
        action="store_true",
    )

    # UniProt isoform mappings
    parser.add_argument(
        "--extract-human-dat",
        help="Extract human entries from a TrEMBL DAT file.",
        action="store_true",
    )
    parser.add_argument(
        "--uniprot-local-input-path",
        help="Path to a local copy of the TrEMBL DAT file (skips GCS download).",
        default=None,
    )
    parser.add_argument(
        "--build-uniprot-isoform-map",
        help="Build UniProt isoform mapping tables from XML/DAT files.",
        action="store_true",
    )
    parser.add_argument(
        "--uniprot-release",
        help="UniProt release for isoform mapping (e.g., 2021_04).",
        default=None,
        choices=UNIPROT_RELEASES,
    )
    parser.add_argument(
        "--uniprot-release2",
        help="Second UniProt release (for joining mappings).",
        default=None,
        choices=UNIPROT_RELEASES,
    )
    parser.add_argument(
        "--uniprot-test-size",
        type=int,
        default=None,
        help="Limit the number of human entries to process (for testing).",
    )
    parser.add_argument(
        "--uniprot-parse-features",
        help="Parse FT (Feature Table) lines from UniProt files.",
        action="store_true",
    )
    parser.add_argument(
        "--join-uniprot-mappings",
        help="Join two UniProt isoform mapping releases.",
        action="store_true",
    )

    # GENCODE tables
    parser.add_argument(
        "--build-gencode-transcripts",
        help=(
            "Build GENCODE transcript-level tables (transcripts, translations, CDS)\n"
            "from FASTA and GTF inputs for the specified version."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--build-gencode-positions",
        help=(
            "Build GENCODE positions table by exploding the CDS table.\n"
            "Requires the CDS table to exist (run --build-gencode-transcripts first)."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--build-gencode-cds-overlap",
        help="Build GENCODE locus-level CDS overlap table from GTF.",
        action="store_true",
    )
    parser.add_argument(
        "--gencode-version",
        help="GENCODE version to use (default: v39).",
        default="v39",
        choices=GENCODE_VERSIONS,
    )
    parser.add_argument(
        "--build-gencode-uniprot-map",
        help=(
            "Build GENCODE-UniProt map by matching GENCODE CDS sequences against\n"
            "all UniProt releases. Each transcript is annotated with matching\n"
            "UniProt entries tagged by release and database."
        ),
        action="store_true",
    )

    return parser


if __name__ == "__main__":
    args = get_parser().parse_args()
    main(args)
