"""Create linker tables (GENCODE, UniProt) for Genetics Gym."""

import argparse
import logging

import hail as hl

from resources.resources import (
    COVERAGE_HT_PATH,
    EVERYTHING,
    EVERYTHING_RAW,
    METHYLATION_HT_PATH,
    MISSENSE_TRANSCRIPT_LINKER,
    MUTATION_RATE_HT_PATH,
    UNIPROT_MAPPING_RESOURCES,
    VEP_ANNOTATED_CONTEXT,
)
from utils.linkers import (
    COLNAMES_TRANSLATIONS,
    GENCODE_VERSIONS,
    build_everything_ht,
    build_everything_raw_ht,
    build_gencode_cds_overlap_ht,
    build_missense_transcript_linker,
    convert_fasta_to_table,
    convert_gencode_transcripts_fasta_to_table,
    explode_gencode_positions,
    make_gencode_cds_table,
    make_gencode_uniprot_map,
)
from utils.uniprot import (
    UNIPROT_DAT_PATH,
    UNIPROT_INPUT_PATH,
    UNIPROT_ISOFORM_FASTA_PATH,
    UNIPROT_MAPPING_PATH,
    UNIPROT_XML_TAG_PREFIX,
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
        logger.info("Building base context table (everything_raw)...")
        context_ht = VEP_ANNOTATED_CONTEXT.ht()
        cov_ht = hl.read_table(COVERAGE_HT_PATH)
        meth_ht = hl.read_table(METHYLATION_HT_PATH)
        mut_ht = hl.read_table(MUTATION_RATE_HT_PATH)
        raw_ht = build_everything_raw_ht(context_ht, cov_ht, meth_ht, mut_ht)
        raw_ht = raw_ht.checkpoint(EVERYTHING_RAW.path, overwrite=overwrite)
        logger.info(f"everything_raw: {raw_ht.count()} rows")

        logger.info("Building everything table...")
        ht = build_everything_ht(raw_ht)
        ht = ht.naive_coalesce(5000)
        ht.write(EVERYTHING.path, overwrite=overwrite)

    if args.build_missense_linker:
        logger.info("Building missense transcript linker...")
        raw_ht = hl.read_table(EVERYTHING_RAW.path)
        ht = build_missense_transcript_linker(raw_ht)
        ht.write(MISSENSE_TRANSCRIPT_LINKER.path, overwrite=overwrite)
        logger.info(f"Missense transcript linker: {ht.count()} rows")

    if args.extract_human_dat:
        release = args.uniprot_release
        if release not in UNIPROT_DAT_PATH:
            raise ValueError(
                f"Release {release} not found in UNIPROT_DAT_PATH. "
                f"Available: {list(UNIPROT_DAT_PATH.keys())}"
            )
        extract_human_dat(
            UNIPROT_DAT_PATH[release]["trembl"],
            UNIPROT_INPUT_PATH[release]["trembl"],
            local_input_path=args.uniprot_local_input_path,
        )
        logger.info(f"Finished extracting human DAT for release {release}")

    if args.build_uniprot_isoform_map:
        release = args.uniprot_release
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
                test_size=args.uniprot_test_size,
                parse_features=args.uniprot_parse_features,
            )
            ht.write(UNIPROT_MAPPING_PATH[release][db], overwrite=overwrite)
            logger.info(f"Finished mapping for release {release}, db {db}")

    if args.join_uniprot_mappings:
        if not args.uniprot_release2:
            raise ValueError("Must specify --uniprot-release2 when joining mappings")
        release1 = args.uniprot_release
        release2 = args.uniprot_release2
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

    if args.build_gencode_tables:
        version = args.gencode_version
        v = GENCODE_VERSIONS[version]
        logger.info(f"Building GENCODE {version} tables...")

        # Build transcript-level tables (requires FASTA + GTF inputs).
        if "transcripts_fasta" in v:
            gtf_ht = hl.experimental.import_gtf(
                v["gtf"],
                reference_genome="GRCh38",
                skip_invalid_contigs=True,
                force=True,
            )

            transcripts_ht = convert_gencode_transcripts_fasta_to_table(
                v["transcripts_fasta"]
            )
            transcripts_ht = transcripts_ht.checkpoint(
                v["transcripts"].path, overwrite=overwrite
            )
            logger.info(f"Transcripts table: {transcripts_ht.count()} rows")

            translations_ht = convert_fasta_to_table(
                v["translations_fasta"], COLNAMES_TRANSLATIONS
            )
            translations_ht = translations_ht.checkpoint(
                v["translations"].path, overwrite=overwrite
            )
            logger.info(f"Translations table: {translations_ht.count()} rows")

            cds_ht = make_gencode_cds_table(transcripts_ht, translations_ht, gtf_ht)
            cds_ht = cds_ht.checkpoint(v["cds"].path, overwrite=overwrite)
            logger.info(f"CDS table: {cds_ht.count()} rows")

            if "positions" in v:
                positions_ht = explode_gencode_positions(cds_ht)
                positions_ht = positions_ht.checkpoint(
                    v["positions"].path, overwrite=overwrite
                )
                logger.info(f"Positions table: {positions_ht.count()} rows")

        # Build locus-level CDS overlap table (requires only GTF).
        if "cds_overlap" in v:
            logger.info(f"Building GENCODE {version} CDS overlap table...")
            gtf_ht = hl.experimental.import_gtf(
                v["gtf"],
                reference_genome="GRCh38",
                skip_invalid_contigs=True,
                force=True,
            )
            cds_overlap_ht = build_gencode_cds_overlap_ht(gtf_ht)
            cds_overlap_ht = cds_overlap_ht.checkpoint(
                v["cds_overlap"].path, overwrite=overwrite
            )
            logger.info(f"CDS overlap: {cds_overlap_ht.count()} loci")

    if args.build_gencode_uniprot_map:
        version = args.gencode_version
        v = GENCODE_VERSIONS[version]
        if "cds" not in v or "uniprot_map" not in v:
            raise ValueError(
                f"GENCODE version {version} does not have CDS and UniProt map "
                f"resources needed for --build-gencode-uniprot-map."
            )
        logger.info(f"Building GENCODE {version} UniProt map...")
        cds_ht = hl.read_table(v["cds"].path)

        # Load and union all UniProt mapping HTs.
        parts = []
        for release, dbs in UNIPROT_MAPPING_RESOURCES.items():
            for db, resource in dbs.items():
                logger.info(f"Loading UniProt HT: {release}/{db}")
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
        uniprot_ht = parts[0]
        for part in parts[1:]:
            uniprot_ht = uniprot_ht.union(part)

        uniprot_map_ht = make_gencode_uniprot_map(cds_ht, uniprot_ht)
        uniprot_map_ht.write(v["uniprot_map"].path, overwrite=overwrite)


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
        choices=list(UNIPROT_INPUT_PATH.keys()),
    )
    parser.add_argument(
        "--uniprot-release2",
        help="Second UniProt release (for joining mappings).",
        default=None,
        choices=list(UNIPROT_INPUT_PATH.keys()),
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
        "--build-gencode-tables",
        help=(
            "Build GENCODE tables for the specified version. Builds transcript-level\n"
            "tables (CDS, transcripts, translations, positions) if FASTA inputs are\n"
            "available, and a locus-level CDS overlap table if configured."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--gencode-version",
        help="GENCODE version to use (default: v39).",
        default="v39",
        choices=list(GENCODE_VERSIONS.keys()),
    )
    parser.add_argument(
        "--build-gencode-uniprot-map",
        help=(
            "Build GENCODE-UniProt map by matching GENCODE CDS sequences against\n"
            "all UniProt releases in UNIPROT_MAPPING_RESOURCES. Each transcript is\n"
            "annotated with matching UniProt entries tagged by release and database."
        ),
        action="store_true",
    )

    return parser


if __name__ == "__main__":
    args = get_parser().parse_args()
    main(args)
