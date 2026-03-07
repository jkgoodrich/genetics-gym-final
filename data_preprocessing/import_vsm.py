"""Import missense variant scores (VSMs) into Hail Tables."""

import argparse
import logging

import hail as hl

from genetics_gym.resources.constants import KEY_GROUPS, SCORE_FIELDS, SCORE_KEY_GROUPS
from genetics_gym.resources.paths import IMPORTED_VSM_PATH, TMP_DIR
from genetics_gym.utils.importing import get_scores_config, import_score

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_import")
logger.setLevel(logging.INFO)


def main(args):
    """Import missense scores for Genetics Gym."""
    hl.init(
        log="/genetics_gym_import_vsm.log",
        tmp_dir=args.tmp_dir,
    )
    overwrite = args.overwrite
    scores_config = get_scores_config()

    resources = args.resources
    if args.all_resources:
        resources = list(scores_config.keys())

    for r in resources or []:
        resource_info = scores_config[r]
        logger.info(f"Importing {r}...")
        ht = import_score(
            resource_info["path"],
            import_func=resource_info.get("import_func"),
            import_args=resource_info.get("import_args"),
            parse_func=resource_info.get("parse_func"),
            parse_args=resource_info.get("parse_args"),
            rename_fields=resource_info.get("rename_fields"),
            key_by_fields=resource_info.get(
                "key_by_fields", KEY_GROUPS[SCORE_KEY_GROUPS[r]]
            ),
            select_fields=resource_info.get("select_fields", SCORE_FIELDS[r]),
            naive_coalesce_partitions=resource_info.get(
                "naive_coalesce_partitions", 1000
            ),
            repartition_partitions=resource_info.get("repartition_partitions"),
        )
        ht = ht.checkpoint(
            f"{IMPORTED_VSM_PATH}/{r}.ht",
            overwrite=overwrite,
        )
        logger.info(f"Finished importing {r}.\n")


def get_parser():
    """Build the argument parser for import_vsm."""
    parser = argparse.ArgumentParser(
        description="Import missense variant scores into Hail Tables.",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument(
        "--tmp-dir",
        help="Temporary directory for Hail.",
        default=TMP_DIR,
    )
    parser.add_argument(
        "--overwrite", help="Whether to overwrite output files.", action="store_true"
    )
    parser.add_argument(
        "--all-resources",
        help="Import all scores.",
        action="store_true",
    )
    parser.add_argument(
        "--resources",
        choices=list(get_scores_config().keys()),
        nargs="+",
        help="Scores to import. Choices are:\n\n"
        + "\n".join([f"- {key}" for key in get_scores_config().keys()]),
        default=None,
    )
    return parser


if __name__ == "__main__":
    args = get_parser().parse_args()
    main(args)
