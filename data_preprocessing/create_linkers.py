"""Create linker tables (GENCODE, UniProt) for Genetics Gym."""

import argparse
import logging

import hail as hl
from gnomad.resources.grch38.reference_data import vep_context

from genetics_gym.resources.constants import (
    GENCODE_VERSIONS,
    LINKER_GENCODE_VERSION,
    LINKER_VEP_VERSION,
    REFSEQ_RELEASES,
    TEST_GENE_INTERVALS,
    UNIPROT_DAT_RELEASES,
    UNIPROT_DBS,
    UNIPROT_RELEASES,
)
from genetics_gym.resources.paths import LINKER_TMP_DIR
from genetics_gym.resources.resources import (
    AF2_ACCESSION_IDS_PATH,
    AF2_CANONICAL_FASTA_PATH,
    AF2_ISOFORM_FASTA_PATH,
    AF2_SEQUENCES,
    GENCODE_VERSION_MAP,
    MISSENSE_TRANSCRIPT_LINKER,
    get_gencode_input_path,
    get_gencode_resource,
    get_refseq_input_path,
    get_refseq_resource,
    get_uniprot_dat_path,
    get_uniprot_input_path,
    get_uniprot_isoform_fasta_path,
    get_uniprot_mapping,
    get_uniprot_xml_tag_prefix,
)
from genetics_gym.utils.linkers import (
    GENCODE_TRANSLATIONS_COLNAMES,
    annotate_uniprot_conflict_status,
    annotate_version_map_uniprot_matches,
    build_alphafold2_sequences,
    build_gencode_cds_overlap_ht,
    build_gencode_version_map,
    build_missense_transcript_linker,
    convert_fasta_to_table,
    convert_gencode_transcripts_fasta_to_table,
    convert_refseq_fasta_to_table,
    convert_uniprot_fasta_to_table,
    explode_gencode_positions,
    extract_gencode_transcript_tags,
    import_gencode_gtf,
    make_gencode_cds_table,
    make_gencode_uniprot_map,
)
from genetics_gym.utils.uniprot import (
    extract_uniprot_human_dat,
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

    if args.extract_trembl_uniprot_human_dat:
        release = args.extract_human_trembl_release
        extract_uniprot_human_dat(
            get_uniprot_dat_path(release),
            get_uniprot_input_path(release, "trembl"),
            local_input_path=args.uniprot_local_input_path,
        )
        logger.info(f"Finished extracting human DAT for release {release}")

    if args.build_uniprot_map:
        for release in args.uniprot_releases:
            hts = []
            for db in UNIPROT_DBS:
                if db == "sprot":
                    input_path = get_uniprot_input_path(release, db)
                    tag_prefix = get_uniprot_xml_tag_prefix(release)
                    logger.info(
                        f"Creating UniProt isoform mapping for release {release}, db {db}..."
                    )
                    ht = make_uniprot_isoform_mapping(
                        input_path,
                        tag_prefix=tag_prefix,
                        isoform_fasta_path=(
                            get_uniprot_isoform_fasta_path(release)
                            if db == "sprot"
                            else None
                        ),
                        test_size=args.uniprot_test_size,
                        parse_features=True,
                    )
                    ht = ht.annotate(release=release, db=db)
                    ht = ht.checkpoint(
                        get_uniprot_mapping(release, db).path,
                        overwrite=overwrite,
                    )
                else:
                    ht = get_uniprot_mapping(release, db).ht()
                hts.append(ht)
                logger.info(f"Finished mapping for release {release}, db {db}")

            ht = hts[0].union(hts[1])
            ht.write(get_uniprot_mapping(release).path, overwrite=overwrite)
            logger.info(f"Finished unioning mappings for release {release}")

    if args.build_refseq_proteins:
        for release in args.refseq_releases:
            logger.info(f"Building RefSeq {release} protein table...")
            fasta_path = get_refseq_input_path(release)
            res = get_refseq_resource(release)
            ht = convert_refseq_fasta_to_table(fasta_path)
            ht = ht.checkpoint(res.path, overwrite=overwrite)
            logger.info(f"RefSeq {release} protein table: {ht.count()} rows")

    if args.build_gencode_transcripts:
        for version in args.gencode_versions:
            logger.info(f"Building GENCODE {version} transcript-level tables...")
            gtf_ht = import_gencode_gtf(get_gencode_input_path(version, "gtf"))

            tc_path = get_gencode_input_path(version, "transcripts_fasta")
            tc_res = get_gencode_resource(version, "transcripts")
            tc_ht = convert_gencode_transcripts_fasta_to_table(tc_path)
            tc_ht = tc_ht.checkpoint(tc_res.path, overwrite=overwrite)
            logger.info(f"Transcripts table: {tc_ht.count()} rows")

            tl_path = get_gencode_input_path(version, "translations_fasta")
            tl_res = get_gencode_resource(version, "translations")
            tl_ht = convert_fasta_to_table(tl_path, GENCODE_TRANSLATIONS_COLNAMES)
            tl_ht = tl_ht.checkpoint(tl_res.path, overwrite=overwrite)
            logger.info(f"Translations table: {tl_ht.count()} rows")

            cds_res = get_gencode_resource(version, "cds")
            cds_ht = make_gencode_cds_table(tc_ht, tl_ht, gtf_ht)
            cds_ht = cds_ht.checkpoint(cds_res.path, overwrite=overwrite)
            logger.info(f"CDS table: {cds_ht.count()} rows")

    if args.build_gencode_positions:
        for version in args.gencode_versions:
            logger.info(f"Building GENCODE {version} positions table...")
            cds_res = get_gencode_resource(version, "cds")
            pos_res = get_gencode_resource(version, "positions")
            ht = explode_gencode_positions(cds_res.ht())
            ht = ht.checkpoint(pos_res.path, overwrite=overwrite)
            logger.info(f"Positions table: {ht.count()} rows")

    if args.build_gencode_cds_overlap:
        for version in args.gencode_versions:
            logger.info(f"Building GENCODE {version} CDS overlap table...")
            gtf_ht = import_gencode_gtf(get_gencode_input_path(version, "gtf"))
            cds_overlap_res = get_gencode_resource(version, "cds_overlap")
            ht = build_gencode_cds_overlap_ht(gtf_ht)
            ht = ht.checkpoint(cds_overlap_res.path, overwrite=overwrite)
            logger.info(f"CDS overlap: {ht.count()} loci")

    if args.build_gencode_uniprot_map:
        version = args.gencode_uniprot_map_version
        logger.info(f"Building GENCODE {version} UniProt map...")
        ht = make_gencode_uniprot_map(
            get_gencode_resource(version, "cds").ht(),
            [get_uniprot_mapping(release).ht() for release in UNIPROT_RELEASES],
        )
        ht.write(get_gencode_resource(version, "uniprot_map").path, overwrite=overwrite)
        logger.info(f"Finished building GENCODE {version} UniProt map")

    if args.query_uniprot_conflicts:
        from genetics_gym.utils.uniprot import (
            _create_reasons_table,
            _get_uniprot_entry_status,
        )

        version = args.gencode_uniprot_map_version
        logger.info(f"Querying UniProt API for conflicting IDs in {version} map...")
        map_ht = get_gencode_resource(version, "uniprot_map").ht()

        # Find transcripts with multiple distinct uniprot_ids.
        map_ht = map_ht.annotate(
            _n_distinct=hl.len(
                hl.set(map_ht.uniprot_match_by_seq.map(lambda x: x.uniprot_id))
            )
        )
        conflict_ht = map_ht.filter(map_ht._n_distinct > 1)

        # Collect all conflicting IDs.
        conflicting_ids = conflict_ht.aggregate(
            hl.agg.explode(
                lambda x: hl.agg.collect_as_set(x.uniprot_id),
                conflict_ht.uniprot_match_by_seq,
            )
        )
        n_conflicts = conflict_ht.count()
        logger.info(
            f"Found {len(conflicting_ids)} distinct UniProt IDs across "
            f"{n_conflicts} transcripts with conflicts"
        )

        # Query UniProt API for each conflicting ID.
        reasons = {}
        for i, acc in enumerate(sorted(conflicting_ids), 1):
            if i % 100 == 0:
                logger.info(f"  Progress: {i}/{len(conflicting_ids)} IDs queried")
            reasons[acc] = _get_uniprot_entry_status(acc)
        logger.info(f"Finished querying {len(conflicting_ids)} IDs")

        status_ht = _create_reasons_table(reasons, "uniprot_id")
        # Re-read the map HT fresh to avoid accumulated lazy expressions.
        map_ht = get_gencode_resource(version, "uniprot_map").ht()
        map_ht = annotate_uniprot_conflict_status(map_ht, status_ht)
        map_ht.write(
            get_gencode_resource(version, "uniprot_map").path, overwrite=overwrite
        )
        logger.info("Finished annotating UniProt conflict status")

    if args.build_gencode_version_map:
        version_hts = {}
        for version in args.gencode_versions:
            # Try to read from checkpointed tables first (built by
            # --build-gencode-transcripts). Fall back to parsing FASTAs.
            tc_res = get_gencode_resource(version, "transcripts")
            tl_res = get_gencode_resource(version, "translations")
            try:
                logger.info(f"Reading checkpointed GENCODE {version} tables...")
                tc_ht = tc_res.ht().key_by("enst")
                tl_ht = tl_res.ht().key_by("enst")
            except Exception:
                logger.info(f"No checkpointed tables for {version}, parsing FASTAs...")
                tc_path = get_gencode_input_path(version, "transcripts_fasta")
                tl_path = get_gencode_input_path(version, "translations_fasta")
                tc_ht = convert_gencode_transcripts_fasta_to_table(tc_path).key_by(
                    "enst"
                )
                tl_ht = convert_fasta_to_table(
                    tl_path, GENCODE_TRANSLATIONS_COLNAMES
                ).key_by("enst")

            gtf_path = get_gencode_input_path(version, "gtf")
            tag_ht = extract_gencode_transcript_tags(gtf_path)

            ht = tl_ht.select(
                "ensg",
                "enst_version",
                "ensg_version",
                protein_sequence=tl_ht.sequence,
                cds_sequence=tc_ht[tl_ht.enst].cds_sequence,
                is_mane_select=tag_ht[tl_ht.enst].is_mane_select,
                is_canonical=tag_ht[tl_ht.enst].is_canonical,
            )
            version_hts[version] = ht

        ht = build_gencode_version_map(version_hts)
        ht = ht.checkpoint(GENCODE_VERSION_MAP.path, overwrite=overwrite)
        logger.info(f"GENCODE version map: {ht.count()} transcripts")

    if args.annotate_version_map_uniprot:
        logger.info("Annotating version map with UniProt release matches...")
        ht = hl.read_table(GENCODE_VERSION_MAP.path)
        uniprot_hts = [
            get_uniprot_mapping(release).ht() for release in UNIPROT_RELEASES
        ]
        ht = annotate_version_map_uniprot_matches(ht, uniprot_hts)
        tmp_path = hl.utils.new_temp_file("version_map_uniprot", "ht")
        ht = ht.checkpoint(tmp_path)
        logger.info(f"Checkpointed to {tmp_path}, writing to final path...")
        ht.write(GENCODE_VERSION_MAP.path, overwrite=overwrite)
        logger.info("Finished annotating version map with UniProt matches")

    if args.build_alphafold2_sequences:
        logger.info("Building AlphaFold2 sequences table...")
        canonical_ht = convert_uniprot_fasta_to_table(AF2_CANONICAL_FASTA_PATH)
        isoform_ht = convert_uniprot_fasta_to_table(AF2_ISOFORM_FASTA_PATH)
        accession_ht = hl.import_table(
            AF2_ACCESSION_IDS_PATH,
            no_header=True,
            delimiter=",",
        )
        accession_ht = accession_ht.select(
            accession=accession_ht.f0,
            af_start=hl.int32(accession_ht.f1),
            af_end=hl.int32(accession_ht.f2),
            af_entry_id=accession_ht.f3,
            af_version=hl.int32(accession_ht.f4),
        )
        ht = build_alphafold2_sequences(canonical_ht, isoform_ht, accession_ht)
        ht = ht.checkpoint(AF2_SEQUENCES.path, overwrite=overwrite)
        n_total = ht.count()
        n_isoform = ht.filter(ht.is_isoform).count()
        logger.info(
            f"AlphaFold2 sequences: {n_total} total ({n_total - n_isoform} "
            f"canonical, {n_isoform} isoforms)"
        )

    if args.build_missense_linker:
        logger.info("Building missense transcript linker...")
        ht = vep_context.versions[LINKER_VEP_VERSION].ht()
        ht = ht.naive_coalesce(5000)
        if args.test_gene:
            gene_interval = TEST_GENE_INTERVALS[args.test_gene]
            ht = hl.filter_intervals(
                ht, [hl.parse_locus_interval(gene_interval, reference_genome="GRCh38")]
            )
            logger.info(f"Filtered context to {args.test_gene} ({gene_interval})")
        ht = build_missense_transcript_linker(ht)
        uniprot_map_ht = get_gencode_resource(
            LINKER_GENCODE_VERSION, "uniprot_map"
        ).ht()
        uniprot_map_ht = uniprot_map_ht.select(
            "aalength",
            "cds_len",
            "gtf_cds_len",
            "cds_len_mismatch",
            "cds_len_not_div_by_3",
            "uniprot_match_by_seq",
        )
        ht = ht.annotate(**uniprot_map_ht[ht.enst])
        ht = ht.checkpoint(MISSENSE_TRANSCRIPT_LINKER.path, overwrite=overwrite)
        logger.info(f"Missense transcript linker: {ht.count()} rows")


def get_parser():
    """Build the argument parser for create_linkers."""
    parser = argparse.ArgumentParser(
        description="Create linker tables for Genetics Gym.",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument(
        "--tmp-dir",
        help="Temporary directory for Hail.",
        default=LINKER_TMP_DIR,
    )
    parser.add_argument(
        "--overwrite",
        help="Whether to overwrite output files.",
        action="store_true",
    )

    # TrEMBL DAT human extraction.
    parser.add_argument(
        "--extract-trembl-uniprot-human-dat",
        help="Extract human entries from a UniProt TrEMBL DAT file.",
        action="store_true",
    )
    parser.add_argument(
        "--extract-human-trembl-release",
        help="UniProt release for --extract-trembl-uniprot-human-dat.",
        default=None,
        choices=UNIPROT_DAT_RELEASES,
    )
    parser.add_argument(
        "--uniprot-local-input-path",
        help="Path to a local copy of the TrEMBL DAT file (skips GCS download).",
        default=None,
    )

    # UniProt mappings.
    parser.add_argument(
        "--build-uniprot-map",
        help="Build UniProt isoform mapping tables from XML/DAT files.",
        action="store_true",
    )
    parser.add_argument(
        "--uniprot-releases",
        help="UniProt release(s) for isoform mapping (default: all).",
        nargs="+",
        default=UNIPROT_RELEASES,
        choices=UNIPROT_RELEASES,
    )
    parser.add_argument(
        "--uniprot-test-size",
        type=int,
        default=None,
        help="Limit the number of human entries to process (for testing).",
    )

    # RefSeq proteins.
    parser.add_argument(
        "--build-refseq-proteins",
        help="Build RefSeq protein table from FASTA files.",
        action="store_true",
    )
    parser.add_argument(
        "--refseq-releases",
        help="RefSeq release(s) to process (default: all).",
        nargs="+",
        default=REFSEQ_RELEASES,
        choices=REFSEQ_RELEASES,
    )

    # GENCODE tables.
    parser.add_argument(
        "--build-gencode-transcripts",
        help=(
            "Build GENCODE transcript-level tables (transcripts, translations, CDS)\n"
            "from FASTA and GTF inputs for the specified version(s)."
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
        "--gencode-versions",
        help="GENCODE version(s) to process (default: all).",
        nargs="+",
        default=GENCODE_VERSIONS,
        choices=GENCODE_VERSIONS,
    )

    # GENCODE-UniProt map.
    parser.add_argument(
        "--build-gencode-uniprot-map",
        help=(
            "Build GENCODE-UniProt map by matching GENCODE CDS sequences against\n"
            "all UniProt releases. Each transcript is annotated with matching\n"
            "UniProt entries tagged by release and database."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--gencode-uniprot-map-version",
        help="GENCODE version for --build-gencode-uniprot-map (default: v39).",
        default=LINKER_GENCODE_VERSION,
        choices=GENCODE_VERSIONS,
    )
    parser.add_argument(
        "--query-uniprot-conflicts",
        help=(
            "Query UniProt API for transcripts where multiple different\n"
            "uniprot_ids share the same protein sequence (replacements,\n"
            "same-protein genes). Adds uniprot_conflict_status field."
        ),
        action="store_true",
    )

    # GENCODE version map.
    parser.add_argument(
        "--build-gencode-version-map",
        help=(
            "Build cross-GENCODE-version transcript map. For each Ensembl\n"
            "transcript, collects per-version protein/CDS sequences and\n"
            "version numbers. Uses --gencode-versions to select versions."
        ),
        action="store_true",
    )

    parser.add_argument(
        "--annotate-version-map-uniprot",
        help=(
            "Annotate the GENCODE version map with UniProt release matches.\n"
            "For each version's protein sequence, records which UniProt\n"
            "releases matched. Enables gencode_version_sequence_change\n"
            "detection at combine time without extra joins."
        ),
        action="store_true",
    )

    # AlphaFold2 sequences.
    parser.add_argument(
        "--build-alphafold2-sequences",
        help=(
            "Build AlphaFold2 sequences table from canonical and isoform\n"
            "UniProt FASTA files (UP000005640_9606)."
        ),
        action="store_true",
    )

    # Missense transcript linker.
    parser.add_argument(
        "--build-missense-linker",
        help=(
            "Build missense variant × transcript linker directly from the\n"
            "VEP v105 annotated context."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--test-gene",
        help="Filter VEP context to a test gene interval using filter_intervals.",
        default=None,
        choices=list(TEST_GENE_INTERVALS.keys()),
    )

    return parser


if __name__ == "__main__":
    args = get_parser().parse_args()
    main(args)
