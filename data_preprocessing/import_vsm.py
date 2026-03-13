"""Import, map, and validate missense variant scores (VSMs)."""

import argparse
import logging

import hail as hl

from genetics_gym.resources.constants import (
    KEY_GROUPS,
    SCORE_FIELDS,
    SCORE_KEY_GROUPS,
    SCORE_UNIPROT_VERSIONS,
)
from genetics_gym.resources.paths import (
    IMPORTED_VSM_PATH,
    MAPPED_VSM_PATH,
    TMP_DIR,
    VSM_VALIDATION_PATH,
)
from genetics_gym.resources.resources import get_gencode_resource, get_uniprot_mapping
from genetics_gym.utils.importing import (
    get_af_db_v2_uniprot_ids,
    get_scores_config,
    import_score,
)
from genetics_gym.utils.mapping import (
    map_am_isoforms,
    map_bare_uniprot,
    map_cpt,
    map_esm1b,
    map_gmvp,
    map_misfit,
    map_pai3d,
    map_popeve,
    map_proteinmpnn,
    map_rasp,
)
from genetics_gym.utils.validation import (
    COVERAGE_VALIDATORS,
    SEQUENCE_VALIDATORS,
    VALIDATORS,
    log_uniprot_validation_summary,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_import")
logger.setLevel(logging.INFO)

MAPPERS = {
    "esm1b": (map_esm1b, "ESM1B"),
    "misfit": (map_misfit, "MisFit"),
    "popeve": (map_popeve, "popEVE"),
    "rasp": (map_rasp, "RaSP"),
    "cpt": (map_cpt, "CPT"),
    "proteinmpnn": (map_proteinmpnn, "ProteinMPNN"),
    "pai3d": (map_pai3d, "PrimateAI-3D"),
    "am_isos": (map_am_isoforms, "AlphaMissense isoforms"),
    "am_canonical": (map_bare_uniprot, "AlphaMissense canonical"),
    "gmvp": (map_gmvp, "gMVP"),
}
"""Registry of mapping functions: {resource: (map_func, label)}."""


def main(args):
    """Import, map, and validate missense scores for Genetics Gym."""
    hl.init(
        log="/genetics_gym_import_vsm.log",
        tmp_dir=args.tmp_dir,
    )
    overwrite = args.overwrite
    scores_config = get_scores_config()

    resources = args.resources
    if args.all_resources:
        resources = list(scores_config.keys())

    # Load AlphaFold DB v2 UniProt IDs once if needed for RaSP/ProteinMPNN filtering.
    af_v2_ids = None
    if resources and {"rasp", "proteinmpnn"} & set(resources):
        af_v2_ids = get_af_db_v2_uniprot_ids()

    for r in resources or []:
        # -- Import --
        if args.do_import:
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

        # -- Map --
        if args.do_map and r in MAPPERS:
            map_func, label = MAPPERS[r]
            logger.info(f"Mapping {label}...")

            if not args.do_import:
                ht = hl.read_table(f"{IMPORTED_VSM_PATH}/{r}.ht")

            uniprot_config = SCORE_UNIPROT_VERSIONS[r]
            uniprot_ht = get_uniprot_mapping(
                uniprot_config["release"], uniprot_config["db"]
            ).ht()

            # For RaSP/ProteinMPNN, filter UniProt HT to AlphaFold DB v2 proteins.
            if r in ("rasp", "proteinmpnn") and af_v2_ids is not None:
                uniprot_ht = uniprot_ht.filter(
                    hl.is_defined(af_v2_ids[uniprot_ht.uniprot_id])
                )

            if r in ("rasp", "proteinmpnn"):
                fallback_uniprot_ht = get_uniprot_mapping("2021_03", None).ht()
                ht = map_func(ht, uniprot_ht, fallback_uniprot_ht)
            elif r in ("popeve", "am_isos", "gmvp"):
                fallback_uniprot_ht = get_uniprot_mapping("2025_10", None).ht()
                ht = map_func(ht, uniprot_ht, fallback_uniprot_ht)
            elif r == "pai3d":
                translations_ht = get_gencode_resource("v35", "translations").ht()
                fallback_uniprot_ht = get_uniprot_mapping("2025_10", None).ht()
                ht = map_func(ht, translations_ht, uniprot_ht, fallback_uniprot_ht)
            elif r == "cpt":
                fallback_uniprot_ht = get_uniprot_mapping("2022_02", None).ht()
                ht = map_func(ht, uniprot_ht, fallback_uniprot_ht)
            else:
                ht = map_func(ht, uniprot_ht)
            ht = ht.checkpoint(
                f"{MAPPED_VSM_PATH}/{r}.ht",
                overwrite=overwrite,
            )
            logger.info(f"Finished mapping {label}.\n")

        # -- Validate --
        if args.do_validate:
            if not (args.do_import or args.do_map):
                input_path = (
                    f"{MAPPED_VSM_PATH}/{r}.ht"
                    if r in MAPPERS
                    else f"{IMPORTED_VSM_PATH}/{r}.ht"
                )
                ht = hl.read_table(input_path)

            # Each validator produces a different output schema, so use
            # separate variables to avoid overwriting the input HT.
            if r in VALIDATORS:
                validate_func, vlabel = VALIDATORS[r]
                logger.info(f"Validating {vlabel} UniProt mapping...")
                validate_kwargs = {}
                if r in ("rasp", "proteinmpnn") and af_v2_ids is not None:
                    validate_kwargs["af_v2_ids"] = af_v2_ids
                val_ht = validate_func(ht, **validate_kwargs)
                val_ht = val_ht.checkpoint(
                    f"{VSM_VALIDATION_PATH}/{r}_uniprot_mapping.ht",
                    overwrite=overwrite,
                )
                log_uniprot_validation_summary(
                    val_ht, vlabel, query_reasons=args.query_reasons
                )

            if r in COVERAGE_VALIDATORS:
                validate_func, log_func, vlabel = COVERAGE_VALIDATORS[r]
                logger.info(f"Validating {vlabel} coverage...")
                cov_ht = validate_func(ht)
                cov_ht = cov_ht.checkpoint(
                    f"{VSM_VALIDATION_PATH}/{r}_coverage.ht",
                    overwrite=overwrite,
                )
                log_func(cov_ht, vlabel)

            if r in SEQUENCE_VALIDATORS:
                validate_func, log_func, vlabel = SEQUENCE_VALIDATORS[r]
                logger.info(f"Validating {vlabel} sequence → UniProt mapping...")
                seq_ht = validate_func(ht)
                seq_ht = seq_ht.checkpoint(
                    f"{VSM_VALIDATION_PATH}/{r}_sequence.ht",
                    overwrite=overwrite,
                )
                log_func(seq_ht, vlabel)


def get_parser():
    """Build the argument parser for import_vsm."""
    parser = argparse.ArgumentParser(
        description="Import, map, and validate missense variant scores.",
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
        help="Process all scores.",
        action="store_true",
    )
    parser.add_argument(
        "--resources",
        choices=list(get_scores_config().keys()),
        nargs="+",
        help="Scores to process. Choices are:\n\n"
        + "\n".join([f"- {key}" for key in get_scores_config().keys()]),
        default=None,
    )

    # Pipeline steps
    parser.add_argument(
        "--import",
        dest="do_import",
        help="Import raw scores into Hail Tables.",
        action="store_true",
    )
    parser.add_argument(
        "--map",
        dest="do_map",
        help="Map imported scores to UniProt identifiers.",
        action="store_true",
    )
    parser.add_argument(
        "--validate",
        dest="do_validate",
        help="Validate mapped/imported scores.",
        action="store_true",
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
    return parser


if __name__ == "__main__":
    args = get_parser().parse_args()
    main(args)
