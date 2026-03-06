"""Validate imported missense variant scores (VSMs)."""
import argparse
import logging

import hail as hl

from utils.importing import get_scores_config
from utils.validation import (
    VALIDATORS,
    COVERAGE_VALIDATORS,
    SEQUENCE_VALIDATORS,
    log_uniprot_validation_summary,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_validation")
logger.setLevel(logging.INFO)


def main(args):
    """Validate imported missense scores for Genetics Gym."""
    hl.init(
        log="/genetics_gym_validate_vsm.log",
        tmp_dir="gs://gnomad-tmp-4day",
    )
    overwrite = args.overwrite
    scores_config = get_scores_config()

    resources = args.resources
    if args.all_resources:
        resources = list(scores_config.keys())

    for r in resources or []:
        ht = hl.read_table(
            f"gs://gnomad-julia/genetics_gym/imported_vsm/{r}.ht"
        )

        if r in VALIDATORS:
            validate_func, label = VALIDATORS[r]
            logger.info(f"Validating {label} UniProt mapping...")
            ht = validate_func(ht)
            ht = ht.checkpoint(
                f"gs://gnomad-julia/genetics_gym/vsm_validation/{r}_uniprot_mapping.ht",
                overwrite=overwrite,
            )
            log_uniprot_validation_summary(
                ht, label, query_reasons=args.query_reasons
            )

        if r in COVERAGE_VALIDATORS:
            validate_func, log_func, label = COVERAGE_VALIDATORS[r]
            logger.info(f"Validating {label} coverage...")
            ht = validate_func(ht)
            ht = ht.checkpoint(
                f"gs://gnomad-julia/genetics_gym/vsm_validation/{r}_coverage.ht",
                overwrite=overwrite,
            )
            log_func(ht, label)

        if r in SEQUENCE_VALIDATORS:
            validate_func, log_func, label = SEQUENCE_VALIDATORS[r]
            logger.info(f"Validating {label} sequence → UniProt mapping...")
            ht = validate_func(ht)
            ht = ht.checkpoint(
                f"gs://gnomad-julia/genetics_gym/vsm_validation/{r}_sequence.ht",
                overwrite=overwrite,
            )
            log_func(ht, label)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Validate imported missense variant scores.",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument(
        "--overwrite", help="Whether to overwrite output files.", action="store_true"
    )
    parser.add_argument(
        "--all-resources",
        help="Validate all scores.",
        action="store_true",
    )
    parser.add_argument(
        "--resources",
        choices=list(get_scores_config().keys()),
        nargs="+",
        help="Scores to validate. Choices are:\n\n"
        + "\n".join([f"- {key}" for key in get_scores_config().keys()]),
        default=None,
    )
    parser.add_argument(
        "--query-reasons",
        help=(
            "Query the UniProt API for problematic entries (not found or sequence "
            "length mismatch) to explain why they may not match (deleted, merged, "
            "sequence updated, etc.). Adds one HTTP call per unique problematic ID."
        ),
        action="store_true",
    )

    args = parser.parse_args()
    main(args)
