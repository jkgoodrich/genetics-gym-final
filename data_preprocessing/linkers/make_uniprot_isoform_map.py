"""Make UniProt isoform mapping tables."""
import argparse
import gzip
import logging
import os
import tempfile
from typing import Any, Dict, List, Optional, Tuple
import xml.etree.ElementTree as ET

import hail as hl
import requests

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("make_uniprot_map")
logger.setLevel(logging.INFO)

# UniProt API constants.
UNIPROTKB_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{acc}"
UNISAVE_STATUS_URL = "https://rest.uniprot.org/unisave/{acc}/status"
UNISAVE_ENTRY_URL = "https://rest.uniprot.org/unisave/{acc}"

# NOTE: These have been removed after extracting human entries from the DAT files to 
# reduce storage costs.
UNIPROT_DAT_PATH = {
    "2021_02": {
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_02/uniprot_trembl.dat.gz"
    },
    "2021_03": {
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_03/uniprot_trembl.dat.gz"
    },
    "2021_04": {
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_04/uniprot_trembl.dat.gz"
    },
    "2022_01": {
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2022_01/uniprot_trembl.dat.gz"
    },
    "2022_02": {
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2022_02/uniprot_trembl.dat.gz"
    },
}

UNIPROT_INPUT_PATH = {
    "2021_02": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_02/uniprot_sprot.xml.gz",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_02/uniprot_trembl_human.dat.gz",
    },
    "2021_03": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_03/uniprot_sprot.xml.gz",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_03/uniprot_trembl_human.dat.gz",
    },
    "2021_04": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_04/uniprot_sprot.xml.gz",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_04/uniprot_trembl_human.dat.gz",
    },
    "2022_01": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2022_01/uniprot_sprot.xml.gz",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2022_01/uniprot_trembl_human.dat.gz",
    },
    "2022_02": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2022_02/uniprot_sprot.xml.gz",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2022_02/uniprot_trembl_human.dat.gz",
    },
    "2025_10": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2025_10/uniprot_sprot_human.xml.gz",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2025_10/uniprot_trembl_human.xml.gz",
    },
}
UNIPROT_ISOFORM_FASTA_PATH = {
    "2021_02": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_02/uniprot_sprot_varsplic.fasta.gz",
    "2021_03": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_03/uniprot_sprot_varsplic.fasta.gz",
    "2021_04": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2021_04/uniprot_sprot_varsplic.fasta.gz",
    "2022_01": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2022_01/uniprot_sprot_varsplic.fasta.gz",
    "2022_02": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2022_02/uniprot_sprot_varsplic.fasta.gz",
    "2025_10": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-only2025_10/uniprot_sprot_varsplic.fasta.gz",
}
UNIPROT_MAPPING_PATH = {
    "2021_02": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2021_02.ht",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2021_02.ht",
    },
    "2021_03": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2021_03.ht",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2021_03.ht",
    },
    "2021_04": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2021_04.ht",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2021_04.ht",
    },
    "2022_01": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2022_01.ht",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2022_01.ht",
    },
    "2022_02": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2022_02.ht",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2022_02.ht",
    },
    "2025_10": {
        "sprot": "gs://gnomad-julia/genetics_gym/resources/uniprot_sprot-2025_10.ht",
        "trembl": "gs://gnomad-julia/genetics_gym/resources/uniprot_trembl-2025_10.ht",
    },
    "2021_02/2025_10": "gs://gnomad-julia/genetics_gym/resources/uniprot-2021_02_vs_2025_10.ht",
    "2021_04/2025_10": "gs://gnomad-julia/genetics_gym/resources/uniprot-2021_04_vs_2025_10.ht",
}
UNIPROT_XML_TAG_PREFIX = {
    "2021_02": "{http://uniprot.org/uniprot}",
    "2021_03": "{http://uniprot.org/uniprot}",
    "2021_04": "{http://uniprot.org/uniprot}",
    "2022_01": "{http://uniprot.org/uniprot}",
    "2022_02": "{http://uniprot.org/uniprot}",
    "2025_10": "{https://uniprot.org/uniprot}",
}


def _install_pigz():
    """Try to install pigz via apt-get."""
    import subprocess
    try:
        result = subprocess.run(
            ["sudo", "apt-get", "install", "-y", "pigz"],
            capture_output=True, text=True, timeout=60,
        )
        if result.returncode == 0:
            logger.info("Installed pigz successfully")
            return True
        logger.warning(f"apt-get install pigz failed: {result.stderr}")
    except Exception as e:
        logger.warning(f"Could not install pigz: {e}")
    return False


def _find_decompressor():
    """Return best available decompressor: pigz > gzip."""
    import subprocess
    for cmd in ["pigz", "gzip"]:
        try:
            subprocess.run([cmd, "--version"], capture_output=True, check=True)
            return cmd
        except (subprocess.CalledProcessError, FileNotFoundError):
            continue
    return None


def extract_human_dat(
    gcs_input_path: str,
    gcs_output_path: str,
    local_input_path: Optional[str] = None,
):
    """
    Extract the human entries from a gzipped UniProt DAT file.

    Uses pigz for parallel decompression/compression when available (installed
    automatically via apt-get if missing). Falls back to system gzip, which is
    still faster than Python's gzip module. Skips buffering non-human entries
    to save memory (~95%+ of TrEMBL is non-human).

    :param gcs_input_path: The path to the input DAT file in GCS.
    :param gcs_output_path: The path to the output DAT file in GCS.
    :param local_input_path: Optional path to a local copy of the input file
        (skips the GCS download if provided).
    """
    import subprocess

    # --- Download input if not already local ---
    if local_input_path and os.path.exists(local_input_path):
        local_file_path = local_input_path
        logger.info(f"Using existing local file: {local_file_path}")
    else:
        local_file = tempfile.NamedTemporaryFile(delete=False, suffix=".dat.gz")
        local_file_path = local_file.name
        local_file.close()
        logger.info(f"Running: gsutil cp {gcs_input_path} {local_file_path}")
        result = subprocess.run(
            ["gsutil", "cp", gcs_input_path, local_file_path],
            capture_output=True, text=True,
        )
        if result.returncode != 0:
            raise RuntimeError(
                f"gsutil cp failed: {result.stderr}\nstdout: {result.stdout}"
            )

    local_output = tempfile.NamedTemporaryFile(delete=False, suffix=".dat.gz")
    local_output_path = local_output.name
    local_output.close()

    input_size = os.path.getsize(local_file_path)
    logger.info(f"Input file size: {input_size / (1024**3):.2f} GB")

    # --- Find best decompressor ---
    decompressor = _find_decompressor()
    if decompressor != "pigz":
        logger.info("pigz not found, attempting to install...")
        if _install_pigz():
            decompressor = "pigz"
    if decompressor is None:
        raise RuntimeError("Neither pigz nor gzip found on PATH")

    compressor = "pigz" if decompressor == "pigz" else "gzip"
    logger.info(f"Using {decompressor} for decompression, {compressor} for compression")

    # --- Stream-filter human entries ---
    decompress = subprocess.Popen(
        [decompressor, "-dc", local_file_path],
        stdout=subprocess.PIPE,
        bufsize=4 * 1024 * 1024,
    )
    out_fh = open(local_output_path, "wb")
    compress = subprocess.Popen(
        [compressor],
        stdin=subprocess.PIPE,
        stdout=out_fh,
        bufsize=4 * 1024 * 1024,
    )
    infile = decompress.stdout
    outfile = compress.stdin

    n_entries = 0
    n_human = 0
    buf = []
    is_human = False
    skip = False

    for line in infile:
        if line.startswith(b"//"):
            if is_human:
                buf.append(line)
                outfile.write(b"".join(buf))
                n_human += 1
            n_entries += 1
            if n_entries % 5_000_000 == 0:
                logger.info(f"Processed {n_entries:,} entries, {n_human:,} human")
            buf = []
            is_human = False
            skip = False
            continue

        if skip:
            continue

        if line.startswith(b"OS   "):
            os_value = line[5:].strip()
            if os_value.startswith(b"Homo sapiens"):
                is_human = True
            else:
                skip = True
                buf = []
                continue

        buf.append(line)

    if buf and is_human:
        outfile.write(b"".join(buf))
        n_human += 1

    outfile.close()
    compress.wait()
    decompress.wait()
    out_fh.close()

    logger.info(f"Done. {n_human:,} human entries out of {n_entries:,} total")

    output_size = os.path.getsize(local_output_path)
    logger.info(f"Output file size: {output_size / (1024**3):.4f} GB")

    # --- Upload to GCS ---
    logger.info(f"Running: gsutil cp {local_output_path} {gcs_output_path}")
    result = subprocess.run(
        ["gsutil", "cp", local_output_path, gcs_output_path],
        capture_output=True, text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"gsutil cp failed: {result.stderr}\nstdout: {result.stdout}"
        )

    logger.info(f"Finished extracting human entries to {gcs_output_path}")

    # --- Cleanup ---
    if local_input_path is None or local_file_path != local_input_path:
        os.remove(local_file_path)
    os.remove(local_output_path)
    logger.info("Temporary local files cleaned up")


########################################################################################
# Helper functions for parsing UniProt XML and FASTA files.
########################################################################################
def _parse_isoform_fasta(fasta_path: str) -> Dict[str, str]:
    """
    Parse UniProt isoform FASTA file and return a dictionary mapping
    isoform IDs (e.g., 'P31946-2') to their sequences.
    
    FASTA header format: >sp|P31946-2|1433B_HUMAN ...
    
    Supports both local files and distributed filesystems (GCS, HDFS, S3) via Hail's
    hadoop_open. Use gs://bucket/path for Google Cloud Storage.

    :param fasta_path: The path to the UniProt isoform FASTA file (local or distributed).
    :return: A dictionary mapping isoform IDs to their sequences.
    """
    logger.info(f"Starting to parse FASTA file: {fasta_path}")
    isoform_sequences = {}
    current_isoform_id = None
    current_sequence_lines = []
    current_is_human = False
    
    # FASTA file is always gzipped - read and auto-decompress.
    with hl.utils.hadoop_open(fasta_path, mode="rb") as gcs_file:
        for line in gcs_file:
            line = line.decode('utf-8').strip()
            if line.startswith(">"):
                # Save previous sequence if exists and is human.
                if current_isoform_id and current_sequence_lines and current_is_human:
                    isoform_sequences[current_isoform_id] = "".join(current_sequence_lines)
                
                # Parse new header: >sp|P31946-2|1433B_HUMAN ...
                # Remove '>' and split by '|'.
                parts = line[1:].split("|")
                if len(parts) >= 2:
                    current_isoform_id = parts[1]
                    # Check if this is a human sequence by looking for "_HUMAN" in the entry name
                    # Format: >sp|P31946-2|1433B_HUMAN ...
                    current_is_human = len(parts) >= 3 and "_HUMAN" in parts[2]
                    current_sequence_lines = []
                else:
                    current_isoform_id = None
                    current_is_human = False
            elif current_isoform_id and line and current_is_human:
                current_sequence_lines.append(line)
        
        # Process the last sequence if it's human.
        if current_isoform_id and current_sequence_lines and current_is_human:
            isoform_sequences[current_isoform_id] = "".join(current_sequence_lines)
    
    logger.info(
        f"Finished parsing FASTA file. Parsed {len(isoform_sequences)} isoform sequences."    )
    return isoform_sequences


def _parse_ft_lines(
    entry_lines: List[str],
) -> List[Dict[str, Any]]:
    """
    Parse FT (Feature Table) lines from a UniProt .dat file entry.

    The FT lines provide a precise means for annotation of the sequence data,
    describing regions or sites of interest such as posttranslational modifications,
    binding sites, enzyme active sites, local secondary structure, variants, etc.

    FT line format::

        FT   <TYPE>         <Location>
        FT                  /<Qualifier>="<Value>"

    Feature types include: INIT_MET, SIGNAL, PROPEP, TRANSIT, CHAIN, PEPTIDE,
    TOPO_DOM, TRANSMEM, INTRAMEM, DOMAIN, REPEAT, ZN_FING, DNA_BIND, REGION,
    COILED, MOTIF, COMPBIAS, ACT_SITE, BINDING, SITE, NON_STD, MOD_RES, LIPID,
    CARBOHYD, DISULFID, CROSSLNK, VAR_SEQ, VARIANT, MUTAGEN, UNSURE, CONFLICT,
    NON_CONS, NON_TER, HELIX, STRAND, TURN.

    :param entry_lines: List of lines for a single .dat file entry.
    :return: List of feature dictionaries, each containing keys: feature_type,
        location, start, end, and any parsed qualifiers (note, evidence, id, etc.).
    """
    features = []
    current_feature = None
    current_qualifier_name = None
    current_qualifier_value_parts = []

    def _save_qualifier():
        """Save the current qualifier to the current feature."""
        nonlocal current_qualifier_name, current_qualifier_value_parts
        if current_feature is not None and current_qualifier_name is not None:
            # Join multi-line values and strip outer quotes.
            value = " ".join(current_qualifier_value_parts)
            if value.startswith('"') and value.endswith('"'):
                value = value[1:-1]
            elif value.startswith('"'):
                value = value[1:]
            current_feature[current_qualifier_name] = value
        current_qualifier_name = None
        current_qualifier_value_parts = []

    def _save_feature():
        """Save the current feature to the features list."""
        nonlocal current_feature
        if current_feature is not None:
            _save_qualifier()
            features.append(current_feature)
        current_feature = None

    for line in entry_lines:
        if isinstance(line, bytes):
            line = line.decode('utf-8').rstrip()
        else:
            line = line.rstrip()

        # Only process FT lines.
        if not line.startswith("FT   "):
            continue

        content = line[5:]  # Remove "FT   " prefix.

        if not content:
            continue

        if content[0] != ' ':
            # New feature line: "TYPE         location".
            _save_feature()

            parts = content.split()
            feature_type = parts[0] if parts else None
            location_str = parts[1] if len(parts) > 1 else None

            # Parse location into start/end positions.
            start = None
            end = None
            if location_str:
                loc = location_str
                # Remove isoform prefix if present (e.g., "P31946-2:1..26").
                if ':' in loc:
                    _, loc = loc.split(':', 1)

                if '..' in loc:
                    start_str, end_str = loc.split('..', 1)
                    # Strip uncertainty markers (<, >, ?).
                    start_str = start_str.lstrip('<>?')
                    end_str = end_str.lstrip('<>?')
                    try:
                        start = int(start_str) if start_str else None
                    except ValueError:
                        start = None
                    try:
                        end = int(end_str) if end_str else None
                    except ValueError:
                        end = None
                else:
                    pos_str = loc.lstrip('<>?')
                    try:
                        pos = int(pos_str) if pos_str else None
                        start = pos
                        end = pos
                    except ValueError:
                        pass

            current_feature = {
                "feature_type": feature_type,
                "location": location_str,
                "start": start,
                "end": end,
            }
        else:
            # Continuation line: qualifier or qualifier value continuation.
            stripped = content.strip()
            if stripped.startswith('/'):
                # New qualifier.
                _save_qualifier()

                if '=' in stripped:
                    q_name, q_value = stripped.split('=', 1)
                    q_name = q_name[1:]  # Remove leading '/'.
                    current_qualifier_name = q_name
                    current_qualifier_value_parts = [q_value]
                else:
                    # Boolean qualifier (no value).
                    q_name = stripped[1:]
                    if current_feature is not None:
                        current_feature[q_name] = True
            else:
                # Continuation of current qualifier value.
                if current_qualifier_name is not None:
                    current_qualifier_value_parts.append(stripped)

    # Save the last feature.
    _save_feature()

    return features


def _parse_xml_features(
    elem: ET.Element,
    tag_prefix: str = "",
) -> List[Dict[str, Any]]:
    """
    Parse feature elements from a UniProt XML entry.

    :param elem: The UniProt XML element.
    :param tag_prefix: The prefix for the UniProt XML tags.
    :return: List of feature dictionaries with keys: feature_type, location,
        start, end, and any qualifiers (note, evidence, id).
    """
    features = []
    tag_feature = f"{tag_prefix}feature"
    tag_location = f"{tag_prefix}location"
    tag_position = f"{tag_prefix}position"
    tag_begin = f"{tag_prefix}begin"
    tag_end = f"{tag_prefix}end"
    tag_original = f"{tag_prefix}original"
    tag_variation = f"{tag_prefix}variation"

    for feature_elem in elem.findall(tag_feature):
        feature_type = feature_elem.get("type", "")
        description = feature_elem.get("description", "")
        evidence = feature_elem.get("evidence", "")
        feature_id = feature_elem.get("id", "")

        # Parse location.
        start = None
        end = None
        location_str = None
        loc_elem = feature_elem.find(tag_location)
        if loc_elem is not None:
            pos_elem = loc_elem.find(tag_position)
            begin_elem = loc_elem.find(tag_begin)
            end_elem = loc_elem.find(tag_end)

            if pos_elem is not None:
                pos = pos_elem.get("position")
                try:
                    start = int(pos) if pos else None
                    end = start
                    location_str = pos
                except (ValueError, TypeError):
                    pass
            else:
                begin_pos = (
                    begin_elem.get("position") if begin_elem is not None else None
                )
                end_pos = (
                    end_elem.get("position") if end_elem is not None else None
                )
                try:
                    start = int(begin_pos) if begin_pos else None
                except (ValueError, TypeError):
                    pass
                try:
                    end = int(end_pos) if end_pos else None
                except (ValueError, TypeError):
                    pass
                location_str = f"{begin_pos or '?'}..{end_pos or '?'}"

        # Parse original/variation for VARIANT features.
        original = None
        variation = None
        orig_elem = feature_elem.find(tag_original)
        var_elem = feature_elem.find(tag_variation)
        if orig_elem is not None and orig_elem.text:
            original = orig_elem.text
        if var_elem is not None and var_elem.text:
            variation = var_elem.text

        # Build note from description and variant info.
        note = description
        if original and variation:
            variant_note = f"{original} -> {variation}"
            note = (
                f"{variant_note} ({description})" if description else variant_note
            )

        feature_dict = {
            "feature_type": feature_type,
            "location": location_str,
            "start": start,
            "end": end,
        }
        if note:
            feature_dict["note"] = note
        if evidence:
            feature_dict["evidence"] = evidence
        if feature_id:
            feature_dict["id"] = feature_id

        features.append(feature_dict)

    return features


def _process_uniprot_entry(
    elem: ET.Element,
    isoform_sequences: Dict[str, str],
    tag_prefix: str = "",
    parse_features: bool = False,
) -> List[Dict[str, Any]]:
    """
    Process a UniProt entry and return a list of dictionaries containing entry information.
    
    For entries with isoforms, returns one dictionary per isoform. For entries without
    isoforms, returns a single dictionary for the canonical entry.

    :param elem: The UniProt XML element.
    :param isoform_sequences: A dictionary mapping isoform IDs to their sequences.
    :param tag_prefix: The prefix for the UniProt XML tags.
    :param parse_features: Whether to parse FT (Feature Table) data from the entry.
        If True, a 'features' field containing JSON-encoded feature data will be
        included in each returned dictionary. Defaults to False.
    :return: A list of dictionaries, each containing entry information for one isoform.
    """
    tag_accession = f"{tag_prefix}accession"
    tag_name = f"{tag_prefix}name"
    tag_sequence = f"{tag_prefix}sequence"
    tag_comment = f"{tag_prefix}comment"
    tag_isoform = f"{tag_prefix}isoform"
    tag_id = f"{tag_prefix}id"
    tag_db_reference = f"{tag_prefix}dbReference"
    
    # Extract basic entry-level information that is shared across all isoforms.
    accession_elem = elem.find(tag_accession)
    name_elem = elem.find(tag_name)
    sequence_elem = elem.find(tag_sequence)
    
    # Extract protein existence (PE) - stored as an attribute on the entry element
    protein_existence = elem.attrib.get("existence")
    
    # Extract Ensembl ENST IDs from dbReference elements
    ensembl_enst_ids = []
    for db_ref in elem.findall(tag_db_reference):
        db_type = db_ref.get("type")
        if db_type == "Ensembl":
            # Look for transcript ID in properties
            # Property type can be "transcript ID" or "transcript"
            for prop in db_ref.findall(f"{tag_prefix}property"):
                prop_type = prop.get("type")
                if prop_type in ["transcript ID", "transcript"]:
                    enst_id = prop.get("value")
                    if enst_id and enst_id.startswith("ENST"):
                        ensembl_enst_ids.append(enst_id)
            # Also check if the id attribute itself is an ENST ID (less common)
            db_id = db_ref.get("id")
            if db_id and db_id.startswith("ENST") and db_id not in ensembl_enst_ids:
                ensembl_enst_ids.append(db_id)
    
    base_entry_info = {
        "dataset": elem.attrib.get("dataset"),
        "entry_created": elem.attrib.get("created"),
        "entry_modified": elem.attrib.get("modified"),
        "entry_version": elem.attrib.get("version"),
        "uniprot_id": accession_elem.text if accession_elem is not None else None,
        "entry_name": name_elem.text if name_elem is not None else None,
        # Canonical sequence from XML.
        "sequence": sequence_elem.text if sequence_elem is not None else None,
        "protein_existence": protein_existence if protein_existence else "None",
        "ensembl_enst_id": ";".join(ensembl_enst_ids) if ensembl_enst_ids else "None",
    }

    # Parse feature table if requested.
    if parse_features:
        base_entry_info["features"] = _parse_xml_features(elem, tag_prefix)
    
    # Find alternative products comments, which contain isoform information.
    alternative_products = [
        x for x in elem.findall(tag_comment) if x.get("type") == "alternative products"
    ]
    
    all_entry_info = []
    
    # Process isoforms if they exist.
    if len(alternative_products) > 0:
        # Extract all isoform elements from the first alternative products comment.
        isoform_elems = alternative_products[0].findall(tag_isoform)
        isoform_id_of_canonical = None
        all_isoform_info = []
        
        for isoform_elem in isoform_elems:
            id_elem = isoform_elem.find(tag_id)
            uniprot_isoform_id = id_elem.text if id_elem is not None else None
            
            # Determine if this isoform is the canonical (displayed) one.
            # The canonical isoform has type="displayed" in its sequence element.
            seq_elem = isoform_elem.find(tag_sequence)
            isoform_is_canonical = (
                seq_elem is not None and seq_elem.get("type") == "displayed"
            )
            
            # Create a copy of base entry info for this isoform and add the 
            # isoform-specific information.
            isoform_info = {
                **base_entry_info,
                "id": uniprot_isoform_id,
                "uniprot_isoform_id": uniprot_isoform_id,
                "isoform_canonical": isoform_is_canonical,
                "has_isoforms": True,
            }
            
            # Get sequence: canonical isoforms use the sequence from XML,
            # non-canonical isoforms get their sequence from the FASTA file.
            if isoform_is_canonical:
                # Canonical isoform: use sequence from XML (already in base_entry_info).
                isoform_id_of_canonical = uniprot_isoform_id
            else:
                # Non-canonical isoform: look up sequence in FASTA file.
                isoform_sequence = isoform_sequences.get(uniprot_isoform_id) if uniprot_isoform_id else None
                if isoform_sequence is None:
                    isoform_sequence = "None"
                    logger.debug(
                        f"Sequence not found in FASTA for non-canonical isoform "
                        f"{uniprot_isoform_id} (entry: {base_entry_info['uniprot_id']})"
                    )
                isoform_info["sequence"] = isoform_sequence
            
            all_isoform_info.append(isoform_info)
        
        # Add the canonical isoform ID to all isoform entries.
        all_entry_info = [
            {**isoform_info, "id_of_canonical_isoform": isoform_id_of_canonical}
            for isoform_info in all_isoform_info
        ]
    else:
        # No isoforms: create a single entry for the canonical protein.
        all_entry_info.append(
            {
                **base_entry_info,
                "id": base_entry_info["uniprot_id"],
                "uniprot_isoform_id": "None",
                "isoform_canonical": True,
                "has_isoforms": False,
                "id_of_canonical_isoform": "None",
            }
        )

    return all_entry_info


def _parse_uniprot_dat_entry(
    entry_lines: List[str],
    isoform_sequences: Optional[Dict[str, str]] = None,
    parse_features: bool = False,
) -> List[Dict[str, Any]]:
    """
    Parse a single UniProt .dat file entry and return a list of dictionaries.
    
    Each entry has fields like:
   
        - ID: entry name
        - AC: accession numbers (semicolon-separated)
        - DT: dates (created, modified)
        - DE: description
        - OS: organism species
        - CC: comments (including alternative products for isoforms)
        - FT: feature table (parsed when parse_features=True)
        - SQ: sequence
    
    :param entry_lines: List of lines for a single entry.
    :param isoform_sequences: Optional dictionary mapping isoform IDs to their 
        sequences.
    :param parse_features: Whether to parse FT (Feature Table) lines from the
        entry. If True, a 'features' field containing JSON-encoded feature data
        will be included in each returned dictionary. Defaults to False.
    :return: List of dictionaries, one per isoform (or one for entries without isoforms).
    """
    entry_data = {}
    current_field = None
    current_value = []
    alternative_products_lines = []
    in_alternative_products = False
    
    # Parse the entry line by line.
    for line in entry_lines:
        # Handle both bytes and strings
        if isinstance(line, bytes):
            line = line.decode('utf-8').rstrip()
        else:
            line = line.rstrip()
        if not line:
            continue
        
        # Check if this is a new field (starts with 2 uppercase letters followed by 
        # spaces).
        if len(line) >= 5 and line[0:2].isupper() and line[2:5] == "   ":
            # Save previous field.
            if current_field and current_value:
                field_value = "\n".join(current_value).strip()
                # For fields that can have multiple lines (like DT and DR), append instead of overwrite
                if current_field in entry_data and current_field in ["DT", "DR"]:
                    entry_data[current_field] = entry_data[current_field] + "\n" + field_value
                else:
                    entry_data[current_field] = field_value
            
            # Start new field.
            current_field = line[0:2]
            current_value = [line[5:]] if len(line) > 5 else []
            
            # Check if we're entering alternative products comment.
            if current_field == "CC" and "ALTERNATIVE PRODUCTS" in line.upper():
                in_alternative_products = True
                alternative_products_lines = [line[5:]]
            elif current_field == "CC" and in_alternative_products:
                alternative_products_lines.append(line[5:])
            elif current_field != "CC":
                in_alternative_products = False
        else:
            # Continuation of current field.
            if current_field:
                if current_field == "CC" and in_alternative_products:
                    alternative_products_lines.append(line)
                else:
                    current_value.append(line)
    
    # Save last field.
    if current_field and current_value:
        field_value = "\n".join(current_value).strip()
        # For fields that can have multiple lines (like DT and DR), append instead of overwrite
        if current_field in entry_data and current_field in ["DT", "DR"]:
            entry_data[current_field] = entry_data[current_field] + "\n" + field_value
        else:
            entry_data[current_field] = field_value
    
    # Extract basic information.
    entry_name = entry_data.get("ID", "").split()[0] if entry_data.get("ID") else None
    ac_line = entry_data.get("AC", "")
    uniprot_id = ac_line.split(";")[0].strip() if ac_line else None
    
    # Parse dates.
    # DT format in .dat files:
    #   DT   DD-MMM-YYYY, integrated into UniProtKB/TrEMBL.  (created date)
    #   DT   DD-MMM-YYYY, sequence version N.                (modified date, sequence version)
    #   DT   DD-MMM-YYYY, entry version N.                    (entry version)
    dt_lines = entry_data.get("DT", "").split("\n")
    entry_created = None
    entry_modified = None
    entry_version = None
    
    for dt_line in dt_lines:
        dt_line = dt_line.strip()
        if not dt_line:
            continue
        
        # Split by comma to get date and description
        parts = dt_line.split(",", 1)
        if not parts:
            continue
        
        date_part = parts[0].strip()
        desc_part = parts[1].strip() if len(parts) > 1 else ""
        
        # First DT line is usually "integrated into UniProtKB" (created date)
        if "integrated into" in desc_part.lower():
            entry_created = date_part
        # Second DT line is usually "sequence version N" (modified date)
        elif "sequence version" in desc_part.lower():
            entry_modified = date_part
            # Extract sequence version number
            try:
                version_str = desc_part.split("sequence version")[-1].strip().rstrip(".")
                entry_version = int(version_str)
            except (ValueError, IndexError):
                pass
        # Third DT line is "entry version N" (entry version, if sequence version wasn't found)
        elif "entry version" in desc_part.lower() and entry_version is None:
            try:
                version_str = desc_part.split("entry version")[-1].strip().rstrip(".")
                entry_version = int(version_str)
            except (ValueError, IndexError):
                pass
    
    # Extract dataset from ID line (Swiss-Prot or TrEMBL)
    dataset = None
    if entry_data.get("ID"):
        id_parts = entry_data.get("ID", "").split()
        if len(id_parts) >= 2:
            dataset = "Swiss-Prot" if id_parts[1] == "reviewed" else "TrEMBL"
    
    # Extract protein existence (PE field)
    # Format: "PE   1: Evidence at protein level;"
    protein_existence = "None"
    pe_line = entry_data.get("PE", "")
    if pe_line:
        # Extract the number before the colon
        pe_match = pe_line.split(":")[0].strip()
        if pe_match:
            protein_existence = pe_match
    
    # Extract Ensembl ENST IDs from DR (database reference) lines
    # Format: "DR   Ensembl; ENST00000123456; ENSP00000123456; ENSG00000123456."
    # The DR field value stored in entry_data has the "DR   " prefix removed
    # Multiple DR lines are stored with newlines between them
    ensembl_enst_ids = []
    dr_field = entry_data.get("DR", "")
    if dr_field:
        # DR field may contain multiple references, each on a new line
        # Each line format: "Ensembl; ENST00000123456; ENSP00000123456; ENSG00000123456."
        # Note: continuation lines (without "DR   " prefix) are also included
        for dr_line in dr_field.split("\n"):
            dr_line = dr_line.strip()
            if not dr_line:
                continue
            # Check if this line contains an Ensembl reference
            # The line might be: "Ensembl; ENST00000123456; ENSP00000123456; ENSG00000123456."
            # or a continuation line that starts with spaces
            if "Ensembl;" in dr_line:
                # Find everything after "Ensembl;"
                ensembl_part = dr_line.split("Ensembl;", 1)[1].strip()
                # Split by semicolon to get the parts: [ENST, ENSP, ENSG]
                parts = [p.strip().rstrip(".") for p in ensembl_part.split(";")]
                if len(parts) >= 1:
                    # First part after "Ensembl;" is the ENST ID
                    enst_id = parts[0].strip()
                    if enst_id and enst_id.startswith("ENST"):
                        if enst_id not in ensembl_enst_ids:  # Avoid duplicates
                            ensembl_enst_ids.append(enst_id)
    
    # Extract sequence
    sq_line = entry_data.get("SQ", "")
    sequence = None
    if sq_line:
        # SQ line format: "SQ   SEQUENCE   1234 AA;  56789 MW;  ABCDEF0123456789 CRC64;"
        # Sequence follows on subsequent lines
        sequence_lines = []
        in_sequence = False
        for line in entry_lines:
            # Handle both bytes and strings
            if isinstance(line, bytes):
                line = line.decode('utf-8').rstrip()
            else:
                line = line.rstrip()
            if line.startswith("SQ   "):
                in_sequence = True
                continue
            elif in_sequence:
                if line.strip() == "//":
                    break
                # Sequence lines are space-separated amino acids
                sequence_lines.extend(line.strip().split())
        sequence = "".join(sequence_lines) if sequence_lines else None
    
    base_entry_info = {
        "dataset": dataset,
        "entry_created": entry_created,
        "entry_modified": entry_modified,
        "entry_version": entry_version,
        "uniprot_id": uniprot_id,
        "entry_name": entry_name,
        "sequence": sequence,
        "protein_existence": protein_existence,
        "ensembl_enst_id": ";".join(ensembl_enst_ids) if ensembl_enst_ids else "None",
    }

    # Parse feature table if requested.
    if parse_features:
        base_entry_info["features"] = _parse_ft_lines(entry_lines)
    
    # Parse alternative products for isoforms
    all_entry_info = []
    if alternative_products_lines:
        # Parse isoform information from alternative products comment
        isoform_info_list = []
        current_isoform = None
        isoform_id_of_canonical = None
        
        for line in alternative_products_lines:
            line = line.strip()
            if not line:
                continue
            
            # Look for isoform IDs (format: "IsoId=XXXXX-Y;")
            if "IsoId=" in line:
                # Extract isoform ID
                for part in line.split(";"):
                    if "IsoId=" in part:
                        isoform_id = part.split("IsoId=")[1].strip()
                        if isoform_id:
                            current_isoform = {
                                "id": isoform_id,
                                "canonical": "Note=" in line and "displayed" in line.lower(),
                            }
                            if current_isoform["canonical"]:
                                isoform_id_of_canonical = isoform_id
                            isoform_info_list.append(current_isoform)
                            break
            
            # Check if this is the canonical isoform
            if current_isoform and "Note=" in line and "displayed" in line.lower():
                current_isoform["canonical"] = True
                isoform_id_of_canonical = current_isoform["id"]
        
        if isoform_info_list:
            # Create entries for each isoform
            for isoform_info in isoform_info_list:
                isoform_entry = {
                    **base_entry_info,
                    "id": isoform_info["id"],
                    "uniprot_isoform_id": isoform_info["id"],
                    "isoform_canonical": isoform_info["canonical"],
                    "has_isoforms": True,
                }
                
                # Get sequence: canonical uses entry sequence, non-canonical from FASTA
                if isoform_info["canonical"]:
                    # Canonical isoform uses sequence from entry
                    pass  # Already set in base_entry_info
                else:
                    # Non-canonical isoform: look up in FASTA
                    isoform_sequence = isoform_sequences.get(isoform_info["id"])
                    if isoform_sequence is None:
                        isoform_sequence = "None"
                        logger.debug(
                            f"Sequence not found in FASTA for non-canonical isoform "
                            f"{isoform_info['id']} (entry: {uniprot_id})"
                        )
                    isoform_entry["sequence"] = isoform_sequence
                
                isoform_entry["id_of_canonical_isoform"] = isoform_id_of_canonical or "None"
                all_entry_info.append(isoform_entry)
        else:
            # No isoforms found in alternative products, use canonical entry.
            all_entry_info.append({
                **base_entry_info,
                "id": uniprot_id,
                "uniprot_isoform_id": "None",
                "isoform_canonical": True,
                "has_isoforms": False,
                "id_of_canonical_isoform": "None",
            })
    else:
        # No alternative products: single canonical entry.
        all_entry_info.append({
            **base_entry_info,
            "id": uniprot_id,
            "uniprot_isoform_id": "None",
            "isoform_canonical": True,
            "has_isoforms": False,
            "id_of_canonical_isoform": "None",
        })

    return all_entry_info


def make_uniprot_isoform_mapping(
    uniprot_file_path: str,
    tag_prefix: str = "",
    isoform_fasta_path: Optional[str] = None,
    test_size: Optional[int] = None,
    parse_features: bool = False,
) -> hl.Table:
    """
    Make a UniProt isoform mapping table.
    
    Processes a UniProt XML or .dat file and extracts information about human protein entries,
    including their isoforms. For each entry, creates one row per isoform (or one row
    for entries without isoforms).
    
    Supports both local files and distributed filesystems (GCS, HDFS, S3) via Hail's
    hadoop_open. Use gs://bucket/path for Google Cloud Storage. This allows the function
    to run on Dataproc with files stored in GCS buckets.
    
    Automatically detects file format based on extension (.xml/.xml.gz for XML, .dat/.dat.gz for DAT).
    
    Output table schema:
    
        ----------------------------------------
        Row fields:
            'id': str
            'uniprot_id': str
            'dataset': str
            'entry_name': str
            'entry_created': str
            'entry_modified': str
            'entry_version': int32
            'uniprot_isoform_id': str
            'isoform_canonical': bool
            'has_isoforms': bool
            'sequence': str
            'id_of_canonical_isoform': str
            'protein_existence': str
            'ensembl_enst_id': str
            'features': array<struct{feature_type, location, start, end,
                note, evidence, feature_id}> (only when parse_features=True)
        ----------------------------------------
        Key: []
        ----------------------------------------

    :param uniprot_file_path: The path to the UniProt XML or .dat file (local or distributed).
    :param tag_prefix: The prefix for the UniProt XML tags (e.g., 
        "{http://uniprot.org/uniprot}"). Only used for XML files. Defaults to an empty string.
    :param isoform_fasta_path: Optional path to the UniProt isoform FASTA file (local or distributed).
        If provided, non-canonical isoform sequences will be extracted from this file.
        Defaults to None.
    :param test_size: Optional limit on the number of human entries to process. If provided,
        processing will stop after this many human entries. Useful for testing. Defaults to None.
    :param parse_features: Whether to parse FT (Feature Table) lines and include
        them as an array<struct> 'features' column in the output. Features are
        written to a separate TSV, imported, and joined as a properly typed Hail
        array of structs. Defaults to False.
    :return: A Hail Table containing the UniProt isoform mapping.
    """
    # Load isoform sequences from FASTA file if provided.
    # This dictionary maps isoform IDs (e.g., "P31946-2") to their amino acid sequences.
    isoform_sequences = {}
    if isoform_fasta_path:
        logger.info(f"Loading isoform sequences from {isoform_fasta_path}")
        isoform_sequences = _parse_isoform_fasta(isoform_fasta_path)
        logger.info(f"Loaded {len(isoform_sequences)} isoform sequences")
        
    # Define the column headers for the output TSV file.
    header_fields = [
        "id",                        # Unique identifier (isoform ID or uniprot_id).
        "uniprot_id",                # UniProt accession number.
        "dataset",                   # UniProt dataset (e.g., "Swiss-Prot", "TrEMBL").
        "entry_name",                # UniProt entry name.
        "entry_created",             # Date the entry was created.
        "entry_modified",            # Date the entry was last modified.
        "entry_version",             # Version number of the entry.
        "uniprot_isoform_id",        # Isoform identifier (e.g., "P31946-2").
        "isoform_canonical",         # Boolean: True if this is the canonical isoform.
        "has_isoforms",              # Boolean: True if the entry has multiple isoforms.
        "sequence",                  # Amino acid sequence.
        "id_of_canonical_isoform",   # ID of the canonical isoform.
        "protein_existence",        # Protein existence level (PE field).
        "ensembl_enst_id",           # Ensembl transcript ID (semicolon-separated if multiple).
    ]

    # Feature table columns (written to a separate TSV when parse_features=True).
    # These are imported separately and joined as an array<struct> field.
    feature_fields = [
        "entry_id",       # Links to 'id' in the main table.
        "feature_type",   # e.g., VARIANT, DOMAIN, SIGNAL, CHAIN, MOD_RES.
        "location",       # Raw location string (e.g., "1..26", "<1..15").
        "start",          # Parsed start position.
        "end",            # Parsed end position.
        "note",           # Feature description/note.
        "evidence",       # Evidence codes.
        "feature_id",     # Feature identifier (e.g., "VAR_009122").
    ]
    
    # Detect file format based on extension
    is_dat_file = uniprot_file_path.endswith('.dat') or uniprot_file_path.endswith('.dat.gz')
    is_xml_file = uniprot_file_path.endswith('.xml') or uniprot_file_path.endswith('.xml.gz')
    
    if not (is_dat_file or is_xml_file):
        # Try to infer from path
        if '.dat' in uniprot_file_path.lower():
            is_dat_file = True
        elif '.xml' in uniprot_file_path.lower():
            is_xml_file = True
        else:
            raise ValueError(
                f"Cannot determine file format from path: {uniprot_file_path}. "
                f"Expected .xml, .xml.gz, .dat, or .dat.gz extension."
            )
    
    file_format = "DAT" if is_dat_file else "XML"
    logger.info(f"Processing UniProt {file_format} file from {uniprot_file_path}")
    
    if test_size:
        logger.info(f"TEST MODE: Processing only first {test_size} human entries")
    
    logger.info("Copying gzipped file from GCS to local disk using gsutil...")
    local_file_file = tempfile.NamedTemporaryFile(delete=False, suffix=".xml.gz")
    local_file_path = local_file_file.name
    local_file_file.close()

    import subprocess
    
    # Copy gzipped file from GCS to local disk using gsutil.
    logger.info(f"Running: gsutil cp {uniprot_file_path} {local_file_path}")
    result = subprocess.run(
        ["gsutil", "cp", uniprot_file_path, local_file_path],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"gsutil cp failed: {result.stderr}\nstdout: {result.stdout}"
        )
    
    # Open output file and write header row.

    temp_output_path = hl.utils.new_temp_file("uniprot_isoform_mapping", "txt")
    logger.info(f"Writing output to {temp_output_path}")
    temp_features_path = None
    if parse_features:
        temp_features_path = hl.utils.new_temp_file("uniprot_features", "txt")
        logger.info(f"Writing features to {temp_features_path}")
    
    try:
        # Open XML file from local disk.
        with gzip.open(local_file_path, "rb") as file, \
             hl.utils.hadoop_open(temp_output_path, mode="w") as o:
            _ = o.write("\t".join(header_fields) + "\n")
            
            human_entries_processed = 0
            total_isoforms_written = 0
            
            # Buffer writes for better performance (write in batches)
            write_buffer = []
            BUFFER_SIZE = 5000  
            
            # Pre-define tab and newline for use in both XML and DAT processing.
            tab = "\t"
            newline = "\n"

            # Features file setup (separate TSV, one row per feature).
            features_handle = None
            features_write_buffer = []
            if parse_features and temp_features_path:
                features_handle = hl.utils.hadoop_open(
                    temp_features_path, mode="w"
                )
                features_handle.write(tab.join(feature_fields) + newline)

            if is_xml_file:
                context = ET.iterparse(file, events=("end",))
                # Pre-compile entry tag for faster comparison
                entry_tag = f"{tag_prefix}entry"
                organism_tag = f"{tag_prefix}organism"
                name_tag = f"{tag_prefix}name"
                
                for _, elem in context:
                    # Check if this element is a UniProt entry (use pre-compiled tag).
                    if elem.tag == entry_tag:
                        # Extract organism information to filter for human entries only.
                        # Optimize: check organism first before processing entry
                        organism_elem = elem.find(organism_tag)
                        is_human = False
                        if organism_elem is not None:
                            # Check for "Human" without building full list.
                            for name_elem in organism_elem.findall(name_tag):
                                name_type = name_elem.get("type")
                                name_text = name_elem.text
                                if name_type == "common" and name_text == "Human":
                                    is_human = True
                        if is_human:
                            human_entries_processed += 1
                            # Process this human entry to extract all isoform information.
                            # Returns a list of dictionaries, one per isoform (or one for 
                            # entries without isoforms).
                            all_entry_info = _process_uniprot_entry(
                                elem, isoform_sequences, tag_prefix=tag_prefix,
                                parse_features=parse_features,
                            )
                            
                            # Buffer rows instead of writing immediately
                            for entry_dict in all_entry_info:
                                # Extract values in the same order as header_fields.
                                # Use get with default to avoid KeyError
                                row_values = [str(entry_dict.get(field, "")) for field in header_fields]
                                # Join with tabs and add to buffer
                                write_buffer.append(tab.join(row_values) + newline)
                                total_isoforms_written += 1
                                
                                # Write features to separate file.
                                if features_handle is not None:
                                    eid = str(entry_dict.get("id", ""))
                                    for feat in entry_dict.get("features", []):
                                        features_write_buffer.append(tab.join([
                                            eid,
                                            str(feat.get("feature_type", "")),
                                            str(feat.get("location", "")),
                                            str(feat.get("start", "")) if feat.get("start") is not None else "",
                                            str(feat.get("end", "")) if feat.get("end") is not None else "",
                                            str(feat.get("note", "")),
                                            str(feat.get("evidence", "")),
                                            str(feat.get("id", "")),
                                        ]) + newline)
                            
                            # Write buffers when they reach threshold
                            if len(write_buffer) >= BUFFER_SIZE:
                                o.write("".join(write_buffer))
                                write_buffer = []
                            if features_handle and len(features_write_buffer) >= BUFFER_SIZE:
                                features_handle.write("".join(features_write_buffer))
                                features_write_buffer = []
                            
                            # Log progress every 1000 human entries.
                            if human_entries_processed % 1000 == 0:
                                logger.info(
                                    f"Processed {human_entries_processed} human entries, "
                                    f"written {total_isoforms_written} isoform rows"
                                )
                                            
                            # Stop processing if we've reached the test size limit.
                            if test_size and human_entries_processed >= test_size:
                                logger.info(
                                    f"Reached test size limit of {test_size} human entries. "
                                    f"Stopping processing."
                                )
                                break
                        
                        # Clear the element from memory to free up space during iteration.
                        # This is important for large XML files to avoid memory issues.
                        elem.clear()
            else:
                # Process DAT file
                current_entry_lines = []
                is_human = False
                
                for line in file:
                    line_str = line.decode('utf-8').rstrip()
                    
                    # Check if this is the start of a new entry (ID line)
                    if line_str.startswith("ID   "):
                        # Process previous entry if exists and is human
                        if current_entry_lines and is_human:
                            human_entries_processed += 1
                            all_entry_info = _parse_uniprot_dat_entry(
                                current_entry_lines, isoform_sequences,
                                parse_features=parse_features,
                            )
                            # Buffer rows
                            for entry_dict in all_entry_info:
                                row_values = [str(entry_dict.get(field, "")) for field in header_fields]
                                write_buffer.append(tab.join(row_values) + newline)
                                total_isoforms_written += 1
                                
                                # Write features to separate file.
                                if features_handle is not None:
                                    eid = str(entry_dict.get("id", ""))
                                    for feat in entry_dict.get("features", []):
                                        features_write_buffer.append(tab.join([
                                            eid,
                                            str(feat.get("feature_type", "")),
                                            str(feat.get("location", "")),
                                            str(feat.get("start", "")) if feat.get("start") is not None else "",
                                            str(feat.get("end", "")) if feat.get("end") is not None else "",
                                            str(feat.get("note", "")),
                                            str(feat.get("evidence", "")),
                                            str(feat.get("id", "")),
                                        ]) + newline)
                            
                            # Write buffer when it reaches threshold (flush more frequently to reduce memory)
                            if len(write_buffer) >= BUFFER_SIZE:
                                o.write("".join(write_buffer))
                                write_buffer = []
                                o.flush()  # Force flush to disk to free memory
                            if features_handle and len(features_write_buffer) >= BUFFER_SIZE:
                                features_handle.write("".join(features_write_buffer))
                                features_write_buffer = []
                                features_handle.flush()
                            
                            # Log progress every 1000 human entries
                            if human_entries_processed % 1000 == 0:
                                logger.info(
                                    f"Processed {human_entries_processed} human entries, "
                                    f"written {total_isoforms_written} isoform rows"
                                )
                            
                            # Stop processing if we've reached the test size limit
                            if test_size and human_entries_processed >= test_size:
                                logger.info(
                                    f"Reached test size limit of {test_size} human entries. "
                                    f"Stopping processing."
                                )
                                break
                        
                        # Start new entry
                        current_entry_lines = [line_str]
                        is_human = False
                    elif line_str == "//":
                        # End of entry marker - add it to current entry
                        if current_entry_lines:
                            current_entry_lines.append(line_str)
                    elif line_str.startswith("OS   "):
                        # Organism species line - check if human
                        # Only match "Homo sapiens" as the organism name (not "Human" in descriptions)
                        # OS line format: "OS   Organism name (description)."
                        # For human: "OS   Homo sapiens (Human)."
                        os_value = line_str[5:].strip()  # Remove "OS   " prefix
                        if os_value.startswith("Homo sapiens"):
                            is_human = True
                        if current_entry_lines:
                            current_entry_lines.append(line_str)
                    elif current_entry_lines:
                        # Continuation of current entry
                        current_entry_lines.append(line_str)
                
                # Process last entry if exists and wasn't already processed
                # (only if we haven't reached the test size limit and entry is complete with //)
                if current_entry_lines and is_human and current_entry_lines[-1] == "//":
                    if not (test_size and human_entries_processed >= test_size):
                        human_entries_processed += 1
                        all_entry_info = _parse_uniprot_dat_entry(
                            current_entry_lines, isoform_sequences,
                            parse_features=parse_features,
                        )
                        for entry_dict in all_entry_info:
                            row_values = [str(entry_dict.get(field, "")) for field in header_fields]
                            write_buffer.append(tab.join(row_values) + newline)
                            total_isoforms_written += 1
                            
                            # Write features to separate file.
                            if features_handle is not None:
                                eid = str(entry_dict.get("id", ""))
                                for feat in entry_dict.get("features", []):
                                    features_write_buffer.append(tab.join([
                                        eid,
                                        str(feat.get("feature_type", "")),
                                        str(feat.get("location", "")),
                                        str(feat.get("start", "")) if feat.get("start") is not None else "",
                                        str(feat.get("end", "")) if feat.get("end") is not None else "",
                                        str(feat.get("note", "")),
                                        str(feat.get("evidence", "")),
                                        str(feat.get("id", "")),
                                    ]) + newline)

            # Write any remaining buffered rows.
            if write_buffer:
                o.write("".join(write_buffer))
            if features_handle and features_write_buffer:
                features_handle.write("".join(features_write_buffer))
                features_write_buffer = []
            
            logger.info(
                f"Completed {file_format} processing. Processed "
                f"{human_entries_processed} human entries, wrote "
                f"{total_isoforms_written} isoform rows"
            )
    finally:
        # Close features file handle if open.
        if features_handle is not None:
            try:
                features_handle.close()
            except Exception:
                pass
        # Clean up temporary local file.
        if os.path.exists(local_file_path):
            logger.info(f"Cleaning up temporary local file: {local_file_path}")
            os.unlink(local_file_path)

    ht = hl.import_table(
        temp_output_path, impute=True, missing="None", min_partitions=100
    )

    # If features were parsed, import them as a separate table, group by
    # entry ID, collect into an array<struct>, and join to the main table.
    if parse_features and temp_features_path:
        logger.info("Importing features table and joining to main table...")
        features_ht = hl.import_table(
            temp_features_path, impute=True, missing="None", min_partitions=100,
        )
        # Group features by entry_id and collect into array<struct>.
        features_ht = features_ht.group_by("entry_id").aggregate(
            features=hl.agg.collect(
                hl.struct(
                    feature_type=features_ht.feature_type,
                    location=features_ht.location,
                    start=features_ht.start,
                    end=features_ht.end,
                    note=features_ht.note,
                    evidence=features_ht.evidence,
                    feature_id=features_ht.feature_id,
                )
            )
        )
        features_ht = features_ht.key_by("entry_id")
        ht = ht.annotate(features=features_ht[ht.id].features)
        logger.info("Features joined successfully.")

    return ht


########################################################################################
# Helper functions for querying UniProt APIs.
########################################################################################
def _get(
    url: str, 
    params: Optional[Dict[str, str]] = None, 
    timeout: int = 20
) -> Dict[str, Any]:
    """
    Make a GET request to the UniProt API.
    
    :param url: The URL to make the GET request to.
    :param params: The parameters to pass to the GET request.
    :param timeout: The timeout for the GET request.
    :return: The JSON response from the GET request.
    """
    r = requests.get(
        url, params=params, headers={"Accept": "application/json"}, timeout=timeout
    )
    r.raise_for_status()
    
    return r.json()


def _release_from_unisave_entry(
    acc: str,
) -> Tuple[Optional[str], Optional[str], Optional[str]]:
    """
    Get release information from the UniProt Unisave database.
    
    Unisave is UniProt's version history database that tracks all changes to entries
    over time. This function extracts:
    1. The first release when the entry appeared in Swiss-Prot
    2. The release when the sequence version last changed
    3. The latest sequence version number
    
    :param acc: The accession number of the UniProt entry.
    :return: A tuple of (first_release, sequence_version_change_release, 
        latest_sequence_version). If the entry is not found, returns (None, None, None) 
        for all three values.
    """
    # Query Unisave API to get version history for this accession.
    try:
        data = _get(UNISAVE_ENTRY_URL.format(acc=acc), {"format": "json"})
    except requests.HTTPError:
        logger.debug(f"Unisave entry not found for accession: {acc}")
        return None, None, None
    
    # Extract results from the API response.
    results = data.get("results") or []
    
    # Filter to only Swiss-Prot entries (exclude TrEMBL).
    # Swiss-Prot is the manually curated database, while TrEMBL is automatically 
    # annotated.
    results = [r for r in results if r["database"] == "Swiss-Prot"]
    if not results:
        # No Swiss-Prot entries found.
        logger.debug(f"No Swiss-Prot entries found in Unisave for accession: {acc}")
        return None, None, None
    
    # Find the earliest entry version (first time this entry appeared in Swiss-Prot).
    # Use 1e20 as default for entries without entryVersion to ensure they're sorted 
    # last.
    #first = min(results, key=lambda r: r.get("entryVersion", 1e20))
    rel = results[-1].get("lastRelease")
    
    # Find when the sequence version last changed.
    # The results are typically ordered by release, with the latest first.
    latest_seq_version = results[0].get("sequenceVersion")
    
    # Walk backwards through results to find the first instance of the current sequence 
    # version. This tells us when the sequence was last updated (the release where the 
    # current sequence version was first introduced).
    first_instance_of_seq_version = results[0]
    for r in results:
        if r.get("sequenceVersion") != latest_seq_version:
            break
        else:
            first_instance_of_seq_version = r
    
    # Get the release where the current sequence version was first introduced.
    seq_version_change = first_instance_of_seq_version.get("lastRelease")
    
    return (
        rel if rel else None,
        seq_version_change if seq_version_change else None,
        latest_seq_version,
    )


def _create_default_reasons_struct() -> hl.Struct:
    """
    Create a default reasons struct with missing values.
    
    :return: A default reasons struct with missing values.
    """
    return hl.Struct(
        found_in_uniprotkb=False,
        active=None,
        first_release_in_swissprot=None,
        inactive_info=hl.Struct(
            reason=None,
            deleted_reason=None,
            deleted_release=None,
            merged_into=None,
            demerged_from=None,
            first_release_inactive=None,
        ),
        replacement_info=hl.Struct(
            replaced_other_entry=None,
            first_release_of_replacement=None,
        ),
        last_sequence_update_release=None,
        sequence_version=None,
    )


def _get_uniprot_entry_status(acc: str) -> hl.Struct:
    """
    Get comprehensive status and history information for a UniProt entry.
    
    This function queries multiple UniProt APIs to gather information about:

        - Whether the entry is active or inactive (and why)
        - Merge/demerge history (if the entry was merged into another or split)
        - Replacement history (if the entry replaced another entry)
        - Release information (when it first appeared, when sequence was last updated)
        - Sequence version information
    
    :param acc: The accession number of the UniProt entry.
    :return: A Hail Struct containing all status and history information for the entry.
    """
    # Query UniProtKB API to get current entry information.
    try:
        entry = _get(UNIPROTKB_ENTRY_URL.format(acc=acc))
    except requests.HTTPError as e:
        # Entry not found in UniProtKB - return default struct with all None values.
        status_code = e.response.status_code if hasattr(e, 'response') and e.response else None
        logger.debug(f"UniProtKB entry not found for accession {acc} (status: {status_code})")
        return _create_default_reasons_struct()

    # Extract inactive reason information from the entry.
    # An entry can be inactive for various reasons: merged, demerged, deleted, etc.
    inactive = entry.get("inactiveReason") or {}
    reason = (inactive.get("inactiveReasonType") or "").lower()
    deleted_reason = inactive.get("deletedReason") or None
    
    # Get merge/demerge target from the entry itself (if available).
    # This is the accession that this entry was merged into or demerged from.
    targets_from_entry = inactive.get("mergeDemergeTo") or inactive.get("mergedInto") or None
    
    # Extract sequence version from entry audit information.
    audit = entry.get("entryAudit")
    sequence_version = audit.get("sequenceVersion") if audit else None

    # Query Unisave status API to get event history (merges, replacements, etc.).
    # This provides historical information that may not be in the current entry.
    merged_targets, merged_releases = [], []
    replaced_targets, replaced_releases = [], []
    deleted_release = None
    deleted_reason_from_status = None
    try:
        status = _get(UNISAVE_STATUS_URL.format(acc=acc), {"format": "json"})
        
        # Process events from the status history.
        for ev in status.get("events", []):
            event_type = ev.get("eventType", "").lower()
            
            if event_type == "merged":
                # This entry was merged into another entry.
                if ev.get("targetAccession"):
                    merged_targets.append(ev["targetAccession"])
                if ev.get("release"):
                    merged_releases.append(ev["release"])
            
            if event_type == "replacing":
                # This entry replaced another entry (or entries).
                if ev.get("targetAccession"):
                    replaced_targets.append(ev["targetAccession"])
                if ev.get("release"):
                    replaced_releases.append(ev["release"])

            if event_type == "deleted":
                # This entry was deleted.
                deleted_release = ev.get("release")
                deleted_reason_from_status = ev.get("deletedReason")
                
    except requests.HTTPError:
        # Unisave status not available - continue without event history.
        logger.debug(f"Unisave status not available for accession: {acc}")
        pass
    
    # Process merge/demerge information.
    # If the reason is "merged" or "demerged" and we have release information,
    # use the earliest release date. Otherwise, clear the merge information.
    if reason in {"merged", "demerged"} and merged_releases:
        #merged_releases = sorted(set(merged_releases))[0]
        merged_releases = merged_releases[-1]
    else:
        merged_releases = None
        merged_targets = None
        
    # Process replacement information.
    # If this entry replaced other entries, get the earliest replacement release.
    if replaced_targets:
        #replaced_releases = sorted(set(replaced_releases))[0]
        replaced_releases = replaced_releases[-1]
    else:
        replaced_releases = None
        replaced_targets = None

    # Get release information from Unisave (first release, sequence update release, 
    # etc.).
    rel, seq_version_change, latest_seq_version = _release_from_unisave_entry(acc)
        
    # Build and return the comprehensive status struct.
    return hl.Struct(
        found_in_uniprotkb=True,
        active=not bool(inactive),
        first_release_in_swissprot=rel,
        inactive_info=hl.Struct(
            reason=reason or None,
            deleted_reason=deleted_reason or deleted_reason_from_status,
            deleted_release=deleted_release,
            merged_into=targets_from_entry,
            demerged_from=merged_targets,
            first_release_inactive=merged_releases,
        ),
        replacement_info=hl.Struct(
            replaced_other_entry=replaced_targets,
            first_release_of_replacement=replaced_releases,
        ),
        last_sequence_update_release=seq_version_change,
        sequence_version=sequence_version or latest_seq_version,
    )


def _get_uniprot_reasons_schema(key_field_name: str = "id") -> hl.tstruct:
    """
    Get the schema for UniProt reasons table.
    
    :param key_field_name: The name of the field to use as the key.
    :return: The schema for the UniProt reasons table.
    """
    return hl.tstruct(
        **{key_field_name: hl.tstr},
        found_in_uniprotkb=hl.tbool,
        active=hl.tbool,
        first_release_in_swissprot=hl.tstr,
        inactive_info=hl.tstruct(
            reason=hl.tstr,
            deleted_reason=hl.tstr,
            deleted_release=hl.tstr,
            merged_into=hl.tarray(hl.tstr),
            demerged_from=hl.tarray(hl.tstr),
            first_release_inactive=hl.tstr,
        ),
        replacement_info=hl.tstruct(
            replaced_other_entry=hl.tarray(hl.tstr),
            first_release_of_replacement=hl.tstr,
        ),
        last_sequence_update_release=hl.tstr,
        sequence_version=hl.tint32,
    )

def _create_reasons_table(
    reasons: hl.StructExpression,
    key_field_name: str,
) -> hl.Table:
    """
    Create a Hail table from a Hail StructExpression of reasons.
    
    :param reasons: A Hail StructExpression of reasons.
    :param key_field_name: The name of the field to use as the key.
    :return: A Hail table from a Hail StructExpression of reasons.
    """
    schema = _get_uniprot_reasons_schema(key_field_name)
    
    table_data = []
    for key, value in reasons.items():
        # Value from get_uniprot_entry_status is always an hl.Struct
        # Annotate it with the key field.
        struct = value.annotate(**{key_field_name: key})
        table_data.append(struct)
    
    return (
        hl.Table.parallelize(table_data, schema=schema)
        .key_by(key_field_name)
        .cache()
    )


def _collect_reasons_for_ids(field_expr) -> Dict[str, hl.Struct]:
    """
    Collect unique IDs from a table and query UniProt API for reasons.
    
    :param field_expr: The field expression to collect unique IDs from.
    :return: A dictionary of reasons, keyed by the specified field.
    """
    logger.info("Collecting unique IDs for UniProt API queries...")
    ids = field_expr.collect()
    unique_ids = list(set(ids))
    logger.info(f"Querying UniProt API for {len(unique_ids)} unique IDs...")
    
    reasons_dict = {}
    for i, acc in enumerate(unique_ids, 1):
        if i % 100 == 0:
            logger.info(f"Progress: {i}/{len(unique_ids)} IDs queried")
        reasons_dict[acc] = _get_uniprot_entry_status(acc)
    
    logger.info(f"Completed querying UniProt API for {len(unique_ids)} IDs")
    return reasons_dict


def _add_matched_uniprot_info(
    info_array1: hl.ArrayExpression,
    info_array2: hl.ArrayExpression,
    field_to_match: str = "sequence",
    filter_to_no_match: bool = False,
) -> hl.ArrayExpression:
    """
    Add matched UniProt information to an array of UniProt information.
    
    :param info_array1: The first array of UniProt information.
    :param info_array2: The second array of UniProt information.
    :param field_to_match: The field to match on.
    :param filter_to_no_match: Whether to filter to no match.
    :return: An array of UniProt information with matched UniProt information.
    """
    info_array = info_array1.map(
        lambda x: hl.struct(
            uniprot_info=x,
            matched_uniprot_info=info_array2.find(
                lambda y: y[field_to_match] == x[field_to_match]
            )
        )
    )
    if filter_to_no_match:
        info_array = info_array.filter(
            lambda x: hl.is_missing(x.matched_uniprot_info)
        )
    
    return info_array


def _determine_matched_entries(
    ht: hl.Table,
    group_by_field: str,
    field_to_match: str = "sequence",
    release1: str = "1",
    release2: str = "2",
) -> Tuple[hl.Table, hl.Table]:
    """
    Match entries between two UniProt releases based on a grouping field and matching field.
    
    This function identifies which entries from release1 have corresponding entries in
    release2 (and vice versa) by:

        1. Grouping entries by a common field (e.g., "entry_name", "uniprot_id", or 
            "uniprot_isoform_id")
        2. Separating entries by release
        3. Matching entries between releases based on a specified field (e.g., 
            "sequence", "uniprot_isoform_id")
        4. Returning both matched and unmatched entries
    
    :param ht: The table containing entries from both releases (with uniprot_info.release).
    :param group_by_field: The field to group by (e.g., "entry_name", "uniprot_id").
        Entries with the same value in this field are considered potential matches.
    :param field_to_match: The field to match on (e.g., "sequence", "uniprot_isoform_id").
        Entries must have matching values in this field to be considered a match.
    :param release1: The release identifier for the first set of entries.
    :param release2: The release identifier for the second set of entries.
    :return: A tuple of (matched_table, unmatched_table). Matched entries have both
        uniprot_info and matched_uniprot_info populated. Unmatched entries have
        matched_uniprot_info as missing.
    """
    # Select the grouping field and separate entries by release.
    ht = ht.select(
        **{group_by_field: ht.uniprot_info[group_by_field]},
        info_1=hl.or_missing(ht.uniprot_info.release == release1, ht.uniprot_info),
        info_2=hl.or_missing(ht.uniprot_info.release == release2, ht.uniprot_info),
    )
    
    # Group by the grouping field and collect all entries from each release.
    ht = ht.group_by(group_by_field).aggregate(
        info_1=hl.agg.filter(hl.is_defined(ht.info_1), hl.agg.collect(ht.info_1)),
        info_2=hl.agg.filter(hl.is_defined(ht.info_2), hl.agg.collect(ht.info_2)),
    )
    
    # Match entries from release1 to release2 based on field_to_match.
    info1_expr = _add_matched_uniprot_info(
        ht.info_1, ht.info_2, field_to_match=field_to_match
    )
    
    # Match entries from release2 to release1.
    # This catches entries that only exist in release2 or weren't matched in the 
    # previous step. The filter_to_no_match=True means we only keep entries from 
    # release2 that don't have a match in release1 (to avoid duplicates).
    info2_expr = _add_matched_uniprot_info(
        ht.info_2, ht.info_1, field_to_match=field_to_match, filter_to_no_match=True
    )
    
    # Combine both directions of matching and explode to individual rows.
    # Each row now has uniprot_info (from one release) and matched_uniprot_info
    # (from the other release, if a match was found).
    ht = ht.select(_=info1_expr.extend(info2_expr)).explode("_")
    ht = ht.annotate(**ht._).key_by()
    
    # Select only the fields we need for the output.
    ht = ht.select(
        uniprot_info=ht.uniprot_info,
        matched_uniprot_info=ht.matched_uniprot_info,
    )
    
    # Split into matched and unmatched entries.
    matched_ht = ht.filter(hl.is_defined(ht.matched_uniprot_info)).cache()
    unmatched_ht = ht.filter(hl.is_missing(ht.matched_uniprot_info)).cache()
    
    return matched_ht, unmatched_ht


def join_uniprot_isoform_mappings(
    ht1: hl.Table,
    ht2: hl.Table,
    release1: str = "1",
    release2: str = "2",
) -> hl.Table:
    """
    Join two UniProt isoform mapping tables and identify matches/mismatches.
    
    This function compares entries from two different UniProt releases to identify:
    
        - Which entries match between releases (using multiple matching strategies)
        - Which entries are new, removed, or changed
        - Detailed comparison of matched entries (sequence, names, IDs, etc.)
        - Reasons for mismatches (merges, demerges, replacements, etc.)
    
    Matching is performed using three progressive strategies:

        1. Match by entry_name and sequence (most specific)
        2. Match by uniprot_id and sequence (for entries where name changed)
        3. Match by uniprot_id and uniprot_isoform_id (for entries where sequence changed)
    
    :param ht1: The first UniProt isoform mapping table (from release1).
    :param ht2: The second UniProt isoform mapping table (from release2).
    :param release1: The release identifier for the first table (e.g., "2022_01"). 
        Default is "1".
    :param release2: The release identifier for the second table (e.g., "2025_04").
        Default is "2".
    :return: A Hail table with matched and unmatched entries.
    """
    logger.info(f"Starting join of UniProt isoform mappings: {release1} vs {release2}")
    initial_count_1 = ht1.count()
    initial_count_2 = ht2.count()
    logger.info(f"Input table sizes: release {release1}: {initial_count_1} rows, release {release2}: {initial_count_2} rows")
    
    # Filter out rows with missing sequences (required for matching).
    ht1 = ht1.filter(hl.is_defined(ht1.sequence))
    ht2 = ht2.filter(hl.is_defined(ht2.sequence))
    
    filtered_count_1 = ht1.count()
    filtered_count_2 = ht2.count()
    if filtered_count_1 < initial_count_1 or filtered_count_2 < initial_count_2:
        logger.warning(
            f"Filtered out rows with missing sequences: "
            f"release {release1}: {initial_count_1 - filtered_count_1} rows, "
            f"release {release2}: {initial_count_2 - filtered_count_2} rows"
        )

    # Annotate each table with its release identifier before joining.
    # This allows us to distinguish entries from different releases after union.
    ht1 = ht1.select(uniprot_info=ht1.row.annotate(release=release1))
    ht2 = ht2.select(uniprot_info=ht2.row.annotate(release=release2))

    # Union the two tables into a single table for processing.
    ht = ht1.union(ht2)

    # Matching strategy 1: Match by entry_name and sequence.
    # This catches entries where both the name and sequence are unchanged.
    logger.info("Matching strategy 1: entry_name and sequence")
    matched_ht, ht = _determine_matched_entries(
        ht, "entry_name", release1=release1, release2=release2
    )
    
    # Matching strategy 2: Match by uniprot_id and sequence.
    # This catches entries where the entry_name changed but uniprot_id and sequence
    # remained the same (e.g., due to renaming).
    logger.info("Matching strategy 2: uniprot_id and sequence")
    matched_ht2, ht = _determine_matched_entries(
        ht, "uniprot_id", release1=release1, release2=release2
    )
    
    # Matching strategy 3: Match by uniprot_id and uniprot_isoform_id.
    # This catches entries where the sequence changed but the isoform ID remained
    # the same (e.g., sequence corrections or updates).
    logger.info("Matching strategy 3: uniprot_id and uniprot_isoform_id")
    matched_ht3, ht = _determine_matched_entries(
        ht, "uniprot_id", 
        field_to_match="uniprot_isoform_id", 
        release1=release1, 
        release2=release2,
    )

    # Log matching statistics for debugging and monitoring.
    c1 = matched_ht.count()
    c2 = matched_ht2.count()
    c3 = matched_ht3.count()
    logger.info(
        f"Number of rows matched by entry_name and sequence: {c1}\n"
        f"Number of rows matched by uniprot_id and sequence: {c2}\n"
        f"Number of rows matched by uniprot_id and uniprot_isoform_id: {c3}\n"
        f"Total number of rows matched: {c1 + c2 + c3}\n"
        f"Total number of rows unmatched: {ht.count()}"
    )

    # Combine matched_ht3 with remaining unmatched entries.
    # These will be annotated with reasons for why they don't match, matched_ht3 is
    # included because the sequences don't match between the two releases, so we want
    # to confirm that there was a sequence change.
    ht = matched_ht3.union(ht).cache()
    unmatched_count = ht.count()
    logger.info(f"Querying UniProt API for {unmatched_count} unmatched entries...")
    
    # Query UniProt API to get reasons for unmatched entries.
    # This helps explain why entries might not match (merged, demerged, replaced, etc.).
    logger.info("Collecting reasons by id...")
    reasons_by_id = _collect_reasons_for_ids(ht.uniprot_info.id)
    logger.info("Collecting reasons by uniprot_id...")
    reasons_by_uniprot_id = _collect_reasons_for_ids(ht.uniprot_info.uniprot_id)

    # Create lookup tables keyed by id and uniprot_id for efficient annotation.
    logger.info("Creating lookup tables for reasons...")
    reasons_id_ht = _create_reasons_table(reasons_by_id, "id")
    uniprot_reasons_id_ht = _create_reasons_table(reasons_by_uniprot_id, "uniprot_id")
    logger.info(f"Created lookup tables: {reasons_id_ht.count()} entries by id, {uniprot_reasons_id_ht.count()} entries by uniprot_id")

    # Annotate with reasons for mismatches.
    ht = ht.annotate(
        reasons_for_mismatch=hl.struct(
            by_id=reasons_id_ht[ht.uniprot_info.id],
            by_uniprot_id=uniprot_reasons_id_ht[ht.uniprot_info.uniprot_id],
        )
    ).cache()

    # Combine all matched entries from all three strategies.
    # matched_ht and matched_ht2 don't have reasons_for_mismatch yet, so we'll add it 
    # below.
    logger.info("Combining all matched entries...")
    ht = matched_ht.union(matched_ht2).union(ht, unify=True)
    final_count = ht.count()
    logger.info(f"Final joined table contains {final_count} rows")
    
    # Select final fields and annotate all entries with reasons_for_mismatch.
    # This ensures all entries (matched and unmatched) have the reasons information.
    ht = ht.select(
        **{
            f"{release1}_id": hl.or_missing(
                ht.uniprot_info.release == release1,
                ht.uniprot_info.id,
            ),
            f"{release1}_uniprot_id": hl.or_missing(
                ht.uniprot_info.release == release1,
                ht.uniprot_info.uniprot_id,
            ),
            f"{release2}_id": hl.if_else(
                ht.uniprot_info.release == release2,
                ht.uniprot_info.id,
                ht.matched_uniprot_info.id,
            ),
            f"{release2}_uniprot_id": hl.if_else(
                ht.uniprot_info.release == release2,
                ht.uniprot_info.uniprot_id,
                ht.matched_uniprot_info.uniprot_id,
            ),
        },
        uniprot_info=ht.uniprot_info,
        matched_uniprot_info=ht.matched_uniprot_info,
        reasons_for_mismatch=ht.reasons_for_mismatch,
    )
    
    # Add boolean match indicators for each field of interest.
    # These flags show which specific fields match between the two releases.
    fields_to_check_for_match = [
        "sequence",
        "entry_name",
        "uniprot_id",
        "has_isoforms",
        "uniprot_isoform_id",
    ]
    ht = ht.annotate(
        **{
            f"{field}_match": ht.uniprot_info[field] == ht.matched_uniprot_info[field]
            for field in fields_to_check_for_match
        }
    )

    logger.info(f"Completed join of UniProt isoform mappings")
    return ht


def main(args):
    """Main function to run UniProt isoform mapping operations."""
    hl.init(
        log="/make_uniprot_mapping.log",
        tmp_dir=args.tmp_dir,
    )
    if args.extract_human_dat:
        if not args.release in UNIPROT_DAT_PATH:
            raise ValueError(f"Release {args.release} not found in UNIPROT_DAT_PATH")
        extract_human_dat(
            UNIPROT_DAT_PATH[args.release]["trembl"],
            UNIPROT_INPUT_PATH[args.release]["trembl"],
            local_input_path=args.local_input_path,
        )
        logger.info(f"Finished extracting human DAT file for release {args.release}")
    
    if args.make_mappings:
        releases = [args.release] + ([args.release2] if args.release2 else [])
        for release in releases:
            for db in ["sprot", "trembl"]:
                if not release in UNIPROT_INPUT_PATH:
                    raise ValueError(f"Release {release} not found in UNIPROT_INPUT_PATH")
                if not db in UNIPROT_INPUT_PATH[release]:
                    raise ValueError(f"Database {db} not found in UNIPROT_INPUT_PATH[release]")
                logger.info(f"Creating UniProt isoform mapping for release {release} and database {db}")
                ht = make_uniprot_isoform_mapping(
                    UNIPROT_INPUT_PATH[release][db],
                    tag_prefix=UNIPROT_XML_TAG_PREFIX[release],
                    isoform_fasta_path=UNIPROT_ISOFORM_FASTA_PATH[release] if db == "sprot" else None,
                    test_size=args.test_size,
                    parse_features=args.parse_features,
                )
                ht.write(UNIPROT_MAPPING_PATH[release][db], overwrite=args.overwrite)
                logger.info(f"Finished creating mapping for release {release} and database {db}")
    
    if args.join_mappings:
        if not args.release2:
            logger.error("Must specify release2 when joining mappings")
        else:
            logger.info(
                f"Joining UniProt isoform mappings for releases {args.release} and "
                f"{args.release2}"
            )
            ht1 = hl.read_table(UNIPROT_MAPPING_PATH[args.release]["sprot"])
            ht1 = ht1.union(hl.read_table(UNIPROT_MAPPING_PATH[args.release]["trembl"]))
            ht2 = hl.read_table(UNIPROT_MAPPING_PATH[args.release2]["sprot"])
            ht2 = ht2.union(hl.read_table(UNIPROT_MAPPING_PATH[args.release2]["trembl"]))
            ht = join_uniprot_isoform_mappings(
                ht1, ht2, release1=args.release, release2=args.release2
            )
            ht.write(
                UNIPROT_MAPPING_PATH[f"{args.release}/{args.release2}"], 
                overwrite=args.overwrite,
            )
            logger.info(
                f"Finished joining mappings for releases {args.release} and "
                f"{args.release2}"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Create and join UniProt isoform mapping tables."
    )
    parser.add_argument(
        "--tmp-dir",
        help="Temporary directory for Hail.",
        default="gs://gnomad-tmp-4day/genetics_gym/linkers/make_uniprot_isoform_map",
    )
    parser.add_argument(
        "--overwrite", 
        help="Whether to overwrite output files.", 
        action="store_true",
    )
    parser.add_argument(
        "--release", 
        help="The release to make UniProt isoform mappings for.", 
        required=True,
    )
    parser.add_argument(
        "--release2", 
        help="The release to join UniProt isoform mappings with.", 
        default=None,
    )
    parser.add_argument(
        "--test-size",
        type=int,
        default=None,
        help=(
            "Limit the number of human entries to process (for testing). "
            "If specified, processing will stop after this many human entries.",
        ),
    )
    parser.add_argument(
        "--extract-human-dat",
        help="Extract human DAT file.",
        action="store_true",
    )
    parser.add_argument(
        "--local-input-path",
        help=(
            "Path to a local copy of the TrEMBL DAT file on the driver node "
            "(skips GCS download). E.g. /home/user/uniprot_trembl.dat.gz"
        ),
        default=None,
    )
    parser.add_argument(
        "--make-mappings", 
        help="Make UniProt isoform mappings.", 
        action="store_true",
    )
    parser.add_argument(
        "--parse-features",
        help=(
            "Parse FT (Feature Table) lines from .dat or XML files and include "
            "a JSON-encoded 'features' column in the output Hail Table. Feature "
            "types include VARIANT, DOMAIN, SIGNAL, CHAIN, MOD_RES, BINDING, etc."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--join-mappings", 
        help="Join UniProt isoform mappings.", 
        action="store_true",
    )
    
    args = parser.parse_args()
    main(args)
