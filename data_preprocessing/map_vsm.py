"""Map (join) imported VSM tables with linker tables."""

import argparse
import logging

import hail as hl

from genetics_gym.resources.paths import TMP_DIR

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_map")
logger.setLevel(logging.INFO)


def main(args):
    """Join imported VSM tables with linker tables."""
    hl.init(
        log="/genetics_gym_map_vsm.log",
        tmp_dir=args.tmp_dir,
    )
    # TODO: Implement join logic for VSM tables with linker tables.
    logger.info("map_vsm.py is a placeholder — join logic not yet implemented.")


def get_parser():
    """Build the argument parser for map_vsm."""
    parser = argparse.ArgumentParser(
        description="Join imported VSM tables with linker tables.",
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
        "--resources",
        nargs="+",
        help="Scores to map.",
        default=None,
    )
    return parser


if __name__ == "__main__":
    args = get_parser().parse_args()
    main(args)
