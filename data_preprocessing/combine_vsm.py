"""Combine all imported/mapped scores onto the missense transcript linker."""

import argparse
import logging

import hail as hl

from genetics_gym.resources.constants import (
    COMBINE_KEY_GROUPS,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    KEY_GROUPS,
    LINKER_KEY_FIELDS,
    TEST_GENE_INTERVALS,
    UNIPROT_ID_FIELD,
)
from genetics_gym.resources.paths import (
    COMBINED_VSM_BASE_PATH,
    COMBINED_VSM_PARTITIONS_PATH,
    COMBINED_VSM_PATH,
    GENCODE_LINKER_BASE,
    IMPORTED_VSM_PATH,
    MAPPED_VSM_PATH,
    MISSENSE_TRANSCRIPT_LINKER_PATH,
    TMP_DIR,
)
from genetics_gym.utils.combining import (
    _REKEY_MAP,
    _rekey_score_ht,
    combine_scores,
    rekey_base_linker,
    union_alphamissense,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_combine")
logger.setLevel(logging.INFO)

# Scores that have a mapped HT (all others use imported HT).
# am_canonical and am_isos are not listed here — they are handled
# specially via union_alphamissense when "alphamissense" is requested.
MAPPED_SCORES = {
    "esm1b",
    "misfit",
    "popeve",
    "rasp",
    "cpt",
    "proteinmpnn",
    "pai3d",
    "gmvp",
}


def _get_score_path(score_name):
    """Return the GCS path for a score's HT (mapped if available, else imported)."""
    if score_name in MAPPED_SCORES:
        return f"{MAPPED_VSM_PATH}/{score_name}.ht"
    return f"{IMPORTED_VSM_PATH}/{score_name}.ht"


def main(args):
    """Combine scores onto the missense transcript linker."""
    hl.init(
        log="/genetics_gym_combine_vsm.log",
        tmp_dir=args.tmp_dir,
    )
    overwrite = args.overwrite
    test_gene = args.test_gene

    resources = args.resources
    if args.all_resources:
        resources = list(COMBINE_KEY_GROUPS.keys())

    # ---- Step 1: Rekey and partition the base linker ----
    if args.rekey_and_partition:
        logger.info("Rekeying and partitioning base linker...")
        ht = hl.read_table(MISSENSE_TRANSCRIPT_LINKER_PATH)

        ht = rekey_base_linker(ht)

        # Checkpoint to tmp, compute partition intervals, then re-read.
        tmp_path = hl.utils.new_temp_file("vsm_base_keyed", "ht")
        ht = ht.checkpoint(tmp_path)
        logger.info(f"Base linker rekeyed. Rows: {ht.count()}")

        hl.experimental.write_expression(
            ht._calculate_new_partitions(1000),
            COMBINED_VSM_PARTITIONS_PATH,
            overwrite=overwrite,
        )
        partition_intervals = hl.experimental.read_expression(
            COMBINED_VSM_PARTITIONS_PATH
        )
        ht = hl.read_table(tmp_path, _intervals=hl.eval(partition_intervals))
        ht = ht.checkpoint(COMBINED_VSM_BASE_PATH, overwrite=overwrite)
        logger.info("Finished rekeying and partitioning base linker.")

    # ---- Step 2: Create subset key partition intervals ----
    if args.create_subset_partitions:
        logger.info("Creating subset key partitions...")
        partition_intervals = hl.experimental.read_expression(
            COMBINED_VSM_PARTITIONS_PATH
        )
        # Key groups whose fields are all in the base key can be projected
        # from the base partition intervals. Protein-keyed groups
        # (aa_substitution_uniprot_map) contain uniprot_map_id which is NOT
        # in the base key — those score HTs are read without _intervals.
        linker_key_set = set(LINKER_KEY_FIELDS)
        for key_name, keys in KEY_GROUPS.items():
            # Only create partitions for key groups actually used by scores.
            if key_name not in COMBINE_KEY_GROUPS.values():
                continue

            # Skip key groups with fields not in the base key.
            if not all(f in linker_key_set for f in keys):
                logger.info(
                    f"  Skipping {key_name} partitions (fields not in base key)"
                )
                continue

            key_group_partitions = [
                hl.utils.interval.Interval(
                    start=interval.start.select(*keys),
                    end=interval.end.select(*keys),
                    includes_start=True,
                    includes_end=False,
                    point_type=partition_intervals[0].start.select(*keys).dtype,
                )
                for interval in hl.eval(partition_intervals)
            ]
            out_path = f"{GENCODE_LINKER_BASE}/vsm_base_{key_name}_partitions.he"
            hl.experimental.write_expression(
                key_group_partitions,
                out_path,
                overwrite=overwrite,
            )
            logger.info(f"  Wrote {key_name} partitions to {out_path}")
        logger.info("Finished creating subset key partitions.")

    # ---- Step 3: Combine scores ----
    if args.combine:
        logger.info("Combining scores...")
        base_ht = hl.read_table(COMBINED_VSM_BASE_PATH)
        test_cache_dir = args.test_cache_dir
        write_cache = args.write_test_cache
        use_cache = test_cache_dir and not write_cache

        if test_gene:
            gene_interval = TEST_GENE_INTERVALS[test_gene]
            locus_interval = hl.parse_locus_interval(
                gene_interval, reference_genome="GRCh38"
            )
            base_ht = hl.filter_intervals(base_ht, [locus_interval])

        if test_gene and not use_cache:
            # Collect distinct IDs from uniprot_match_by_seq for filtering
            # protein-keyed score HTs.
            test_map_ids = base_ht.aggregate(
                hl.agg.explode(
                    lambda x: hl.agg.collect_as_set(x.id),
                    base_ht.uniprot_match_by_seq,
                )
            )
            test_ensts = base_ht.aggregate(hl.agg.collect_as_set(base_ht.enst))
            logger.info(
                f"Filtered base linker to {test_gene} ({gene_interval}), "
                f"uniprot_map_ids={test_map_ids}, ensts={test_ensts}"
            )

        # Key groups whose first key field is locus-based.
        _LOCUS_KEY_GROUPS = {"locus", "variant", "variant_transcript", "variant_aa"}
        # Key groups whose fields are all in the base key — only these have
        # subset partition intervals written in step 2.
        linker_key_set = set(LINKER_KEY_FIELDS)

        score_hts = {}

        # Handle alphamissense separately: union am_canonical and am_isos
        # with canonical priority, re-keyed to (uniprot_map_id, aa_pos,
        # aa_ref, aa_alt).
        if "alphamissense" in (resources or []):
            if use_cache:
                cache_path = f"{test_cache_dir}/alphamissense.ht"
                logger.info(f"  Reading cached alphamissense from {cache_path}...")
                score_hts["alphamissense"] = hl.read_table(cache_path)
            else:
                combine_key = KEY_GROUPS[COMBINE_KEY_GROUPS["alphamissense"]]

                canonical_path = f"{MAPPED_VSM_PATH}/am_canonical.ht"
                logger.info(f"  Reading am_canonical from {canonical_path}...")
                canonical_ht = hl.read_table(canonical_path)
                canonical_ht = canonical_ht.key_by()
                canonical_ht = canonical_ht.drop(UNIPROT_ID_FIELD)
                canonical_ht = canonical_ht.key_by(*combine_key)

                isos_path = f"{MAPPED_VSM_PATH}/am_isos.ht"
                logger.info(f"  Reading am_isos from {isos_path}...")
                isos_ht = hl.read_table(isos_path)
                isos_ht = isos_ht.key_by()
                isos_ht = isos_ht.drop(ENSEMBL_TRANSCRIPT_ID_FIELD)
                isos_ht = isos_ht.key_by(*combine_key)

                if test_gene:
                    canonical_ht = canonical_ht.filter(
                        hl.literal(test_map_ids).contains(canonical_ht.uniprot_map_id)
                    )
                    canonical_ht = canonical_ht.checkpoint(
                        hl.utils.new_temp_file("test_am_canonical", "ht")
                    )
                    isos_ht = isos_ht.filter(
                        hl.literal(test_map_ids).contains(isos_ht.uniprot_map_id)
                    )
                    isos_ht = isos_ht.checkpoint(
                        hl.utils.new_temp_file("test_am_isos", "ht")
                    )
                    logger.info(
                        f"    am_canonical filtered to {test_gene}: "
                        f"{canonical_ht.count()} rows"
                    )
                    logger.info(
                        f"    am_isos filtered to {test_gene}: "
                        f"{isos_ht.count()} rows"
                    )

                am_ht = union_alphamissense(canonical_ht, isos_ht)
                if write_cache:
                    cache_path = f"{test_cache_dir}/alphamissense.ht"
                    am_ht = am_ht.checkpoint(cache_path, overwrite=overwrite)
                    logger.info(f"  Cached alphamissense to {cache_path}")
                score_hts["alphamissense"] = am_ht

        for score_name in resources or []:
            # alphamissense already handled above.
            if score_name == "alphamissense":
                continue

            if use_cache:
                cache_path = f"{test_cache_dir}/{score_name}.ht"
                logger.info(f"  Reading cached {score_name} from {cache_path}...")
                score_hts[score_name] = hl.read_table(cache_path)
                continue

            key_group = COMBINE_KEY_GROUPS[score_name]
            key_fields = KEY_GROUPS[key_group]
            can_use_intervals = score_name not in _REKEY_MAP and all(
                f in linker_key_set for f in key_fields
            )

            score_path = _get_score_path(score_name)
            logger.info(f"  Reading {score_name} from {score_path}...")
            if can_use_intervals:
                partitions_path = (
                    f"{GENCODE_LINKER_BASE}/vsm_base_{key_group}_partitions.he"
                )
                partition_intervals = hl.experimental.read_expression(partitions_path)
                score_ht = hl.read_table(
                    score_path, _intervals=hl.eval(partition_intervals)
                )
            else:
                score_ht = hl.read_table(score_path)

            score_ht = _rekey_score_ht(score_name, score_ht)

            if test_gene:
                if key_group in _LOCUS_KEY_GROUPS:
                    score_ht = hl.filter_intervals(score_ht, [locus_interval])
                elif key_group == "aa_substitution_uniprot_map":
                    score_ht = score_ht.filter(
                        hl.literal(test_map_ids).contains(score_ht.uniprot_map_id)
                    )
                elif key_group == "aa_substitution_transcript":
                    score_ht = score_ht.filter(
                        hl.literal(test_ensts).contains(score_ht.enst)
                    )
                score_ht = score_ht.checkpoint(
                    hl.utils.new_temp_file(f"test_{score_name}", "ht")
                )
                logger.info(
                    f"    {score_name} filtered to {test_gene}: "
                    f"{score_ht.count()} rows"
                )

            if write_cache:
                cache_path = f"{test_cache_dir}/{score_name}.ht"
                score_ht = score_ht.checkpoint(cache_path, overwrite=overwrite)
                logger.info(f"  Cached {score_name} to {cache_path}")

            score_hts[score_name] = score_ht

        base_ht = combine_scores(base_ht, score_hts)

        base_ht.describe()
        base_ht = base_ht.checkpoint(COMBINED_VSM_PATH, overwrite=overwrite)
        base_ht.show()

        logger.info("Finished combining scores.")


def get_parser():
    """Build the argument parser for combine_vsm."""
    parser = argparse.ArgumentParser(
        description="Combine scores onto the missense transcript linker.",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument(
        "--tmp-dir",
        help="Temporary directory for Hail.",
        default=TMP_DIR,
    )
    parser.add_argument(
        "--overwrite",
        help="Overwrite existing output files.",
        action="store_true",
    )
    parser.add_argument(
        "--test-gene",
        help="Filter base linker to a test gene interval.",
        default=None,
        choices=list(TEST_GENE_INTERVALS.keys()),
    )
    parser.add_argument(
        "--rekey-and-partition",
        help="Rekey the base linker and compute partition intervals.",
        action="store_true",
    )
    parser.add_argument(
        "--create-subset-partitions",
        help="Create subset key partition intervals for each key group.",
        action="store_true",
    )
    parser.add_argument(
        "--combine",
        help="Combine scores onto the rekeyed base linker.",
        action="store_true",
    )
    parser.add_argument(
        "--test-cache-dir",
        help="GCS directory for cached test-gene score HTs. Use with\n"
        "--write-test-cache to populate, then without to re-use.",
        default=None,
    )
    parser.add_argument(
        "--write-test-cache",
        help="Write filtered score HTs to --test-cache-dir (first run).\n"
        "Omit on subsequent runs to read from cache.",
        action="store_true",
    )
    parser.add_argument(
        "--all-resources",
        help="Combine all scores.",
        action="store_true",
    )
    parser.add_argument(
        "--resources",
        choices=list(COMBINE_KEY_GROUPS.keys()),
        nargs="+",
        help="Scores to combine. Choices are:\n\n"
        + "\n".join([f"- {key}" for key in COMBINE_KEY_GROUPS.keys()]),
        default=None,
    )
    return parser


if __name__ == "__main__":
    args = get_parser().parse_args()
    main(args)
