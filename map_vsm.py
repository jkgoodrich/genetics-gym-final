"""Map (join) imported VSM tables with linker tables."""

import argparse
import logging

import hail as hl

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
        tmp_dir="gs://gnomad-tmp-4day",
    )
    # TODO: Implement join logic for VSM tables with linker tables.
    logger.info("map_vsm.py is a placeholder — join logic not yet implemented.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Join imported VSM tables with linker tables.",
        formatter_class=argparse.RawTextHelpFormatter,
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

    args = parser.parse_args()
    main(args)
