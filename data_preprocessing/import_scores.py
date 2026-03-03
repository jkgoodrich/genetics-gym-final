import argparse
import logging
from typing import Any, Callable, Dict, List, Optional

import hail as hl

from resources.constants import (
    AA_ALT_FIELD,
    AA_POS_FIELD,
    AA_REF_FIELD,
    ENSEMBL_GENE_ID_FIELD,
    ENSEMBL_PROTEIN_ID_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    ESM1B_SCORE_FIELD,
    ESM_1V_SCORE_FIELD,
    GENE_SYMBOL_FIELD,
    KEY_GROUPS,
    PHYLOP_SCORE_FIELD,
    POLYPHEN_SCORE_FIELD,
    SCORE_FIELDS,
    SCORE_KEY_GROUPS,
    SIFT_SCORE_FIELD,
    UNIPROT_ID_FIELD,
    UNIPROT_ISOFORM_FIELD,
)
from resources.resources import (
    AF2_UNIPROT_ISOFORM_MAPPING,
    AM_HG38_PATH,
    AM_ISOFORMS_PATH,
    CADD_PATH,
    VEP_ANNOTATED_CONTEXT,
    CPT_PATH,
    ESM1B_PATH,
    GPN_MSA_PATH,
    MISFIT_MAPPING_PATH,
    MISFIT_PATH,
    MPC,
    PHYLOP,
    POPEVE_PATH,
    PRIMATEAI3D_PATH,
    PROTEINMPNN,
    RASP,
    REVEL_PATH,
    UNIPROT_MAPPING_RESOURCES,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_missense_scores_import")
logger.setLevel(logging.INFO)


def import_score(
    path: str,
    import_func: Optional[Callable[[str], hl.Table]] = None,
    import_args: Optional[Dict[str, Any]] = None,
    parse_func: Optional[Callable[[hl.Table], hl.Table]] = None,
    parse_args: Optional[Dict[str, Any]] = None,
    rename_fields: Optional[Dict[str, str]] = None,
    key_by_fields: Optional[List[str]] = None,
    select_fields: Optional[List[str]] = None,
    naive_coalesce_partitions: Optional[int] = None,
    repartition_partitions: Optional[int] = None,
) -> hl.Table:
    """
    Import a score from a path and parse it into a Hail Table.

    .. note::

        The actions related to the parameters are performed in the order they are
        listed in the function definition. Therefore, parse functions are run before
        renaming fields, renaming fields are run before keying by fields, and keying by
        fields are run before selecting fields.

    :param path: The path to the score.
    :param import_func: The function to use to import the score.
    :param import_args: The arguments to pass to the import function.
    :param parse_func: The function to use to parse the score.
    :param parse_args: The arguments to pass to the parse function.
    :param rename_fields: The fields to rename.
    :param key_by_fields: The fields to key by.
    :param select_fields: The fields to select.
    :param naive_coalesce_partitions: The number of partitions to coalesce to.
    :param repartition_partitions: The number of partitions to repartition to.
    :return: A Hail Table with the score.
    """
    if import_func is None:
        import_func = hl.import_table

    ht = import_func(path, **(import_args or {}))

    if parse_func is not None:
        ht = parse_func(ht, **(parse_args or {}))

    if rename_fields is not None:
        ht = ht.rename(rename_fields)

    if repartition_partitions is not None:
        ht = ht.repartition(repartition_partitions, shuffle=True)
    elif naive_coalesce_partitions is not None:
        ht = ht.naive_coalesce(naive_coalesce_partitions)

    if key_by_fields is not None:
        # Use new shuffle method to prevent shuffle errors.
        hl._set_flags(use_new_shuffle="1")
        ht = ht.cache().key_by(*key_by_fields)
        hl._set_flags(use_new_shuffle=None)

    if select_fields is not None:
        ht = ht.select(*select_fields)

    return ht


def parse_esm1b(ht: hl.Table) -> hl.Table:
    """
    Parse the ESM1b score.

    Original file format (example filename: O75030_LLR.txt.bgz):

        aa_alt    aa_pos    aa_ref    esm_score    uniprot
        A         1         M         -7.342       O75030
        C         1         M         -8.368       O75030
        D         1         M         -7.976       O75030

    Expected `ht` input format:

        aa_alt    aa_pos    aa_ref    esm_score    uniprot
        A         1         M         -7.342       O75030
        C         1         M         -8.368       O75030
        D         1         M         -7.976       O75030

    Output schema when run through `import_score` with `get_scores_config()["esm1b"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_id': str
            'uniprot_isoform': str
            'esm1b': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_id']
        ----------------------------------------

    .. note::

        - This score includes values for all isoforms of the protein.
        - The Uniprot release used for this score was the 2021_04 release.
        - Only Swiss-Prot entries were included in this score, no TrEMBL.
        - The 'uniprot' field is the Uniprot isoform ID for all non-canonical isoforms,
          but the canonical isoform has the Uniprot ID without the isoform number.
        - The amino acid position is 1-based.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the ESM1b score.
    """
    # ESM1B was scored using the UniProt 2021_04 Swiss-Prot release.
    # Build a uniprot_id → canonical isoform_id mapping from the HT.
    uniprot_ht = UNIPROT_MAPPING_RESOURCES["2021_04"]["sprot"].ht()
    canonical_ht = uniprot_ht.filter(uniprot_ht.isoform_canonical).key_by("uniprot_id")

    # The ESM1B 'uniprot' field is:
    #   - a bare UniProt accession (e.g. "O75030") for canonical isoforms
    #   - a full isoform ID (e.g. "O75030-2") for non-canonical isoforms
    # Map bare accessions to their canonical isoform_id; leave isoform IDs as-is.
    ht = ht.annotate(
        **{
            UNIPROT_ISOFORM_FIELD: hl.if_else(
                ht.uniprot.contains("-"),
                ht.uniprot,
                hl.coalesce(
                    canonical_ht[ht.uniprot].uniprot_isoform_id,
                    ht.uniprot,
                ),
            ),
        },
        original_uniprot_isoform_id=ht.uniprot,
    )

    return ht


def validate_esm1b_uniprot_mapping(esm1b_ht: hl.Table) -> hl.Table:
    """
    Validate the ESM1B UniProt isoform mapping by comparing sequence lengths.

    For each unique ESM1B protein, the max amino acid position is used as a proxy
    for sequence length and compared against the sequence length from the UniProt
    2021_04 sprot HT (the release used for ESM1B scoring). A match confirms the
    correct isoform was identified.

    The UniProt HT is keyed by its ``id`` field, which directly corresponds to
    ESM1B's raw ``uniprot`` field: bare accession for canonical isoforms, full
    isoform ID (e.g. "O75030-2") for non-canonical isoforms.

    Output schema:

        ----------------------------------------
        Row fields:
            'original_uniprot_isoform_id': str
            'uniprot_isoform': str
            'max_aa_pos': int32
            'resolved': bool
            'uniprot_seq_len': int32
            'uniprot_found': bool
            'seq_len_match': bool
        ----------------------------------------
        Key: ['original_uniprot_isoform_id']
        ----------------------------------------

    :param esm1b_ht: ESM1B Hail Table after ``parse_esm1b``, containing
        ``original_uniprot_isoform_id``, ``uniprot_isoform``, and ``aa_pos``.
    :return: Comparison Hail Table keyed by ``original_uniprot_isoform_id``.
    """
    # Summarize per-protein: max aa_pos and the resolved isoform ID.
    protein_ht = esm1b_ht.group_by(
        "original_uniprot_isoform_id",
        UNIPROT_ISOFORM_FIELD,
    ).aggregate(max_aa_pos=hl.agg.max(esm1b_ht[AA_POS_FIELD]))

    # Key UniProt HT by 'id', which matches ESM1B's raw 'uniprot' field.
    uniprot_ht = UNIPROT_MAPPING_RESOURCES["2021_04"]["sprot"].ht().key_by("id")

    protein_ht = protein_ht.annotate(
        # Whether parse_esm1b resolved a bare accession to a canonical isoform ID.
        resolved=(
            protein_ht.original_uniprot_isoform_id != protein_ht[UNIPROT_ISOFORM_FIELD]
        ),
        # Sequence length of the matched UniProt entry.
        uniprot_seq_len=hl.len(
            uniprot_ht[protein_ht.original_uniprot_isoform_id].sequence
        ),
    )
    protein_ht = protein_ht.annotate(
        uniprot_found=hl.is_defined(protein_ht.uniprot_seq_len),
        seq_len_match=protein_ht.max_aa_pos == protein_ht.uniprot_seq_len,
    )

    return protein_ht.key_by("original_uniprot_isoform_id")


def log_esm1b_validation_summary(validation_ht: hl.Table) -> None:
    """
    Log summary statistics from ``validate_esm1b_uniprot_mapping``.

    :param validation_ht: Output of ``validate_esm1b_uniprot_mapping``.
    """
    validation_ht = validation_ht.cache()
    n_total = validation_ht.count()
    n_resolved = validation_ht.filter(validation_ht.resolved).count()
    n_found = validation_ht.filter(validation_ht.uniprot_found).count()
    n_match = validation_ht.filter(
        validation_ht.uniprot_found & validation_ht.seq_len_match
    ).count()
    n_mismatch = validation_ht.filter(
        validation_ht.uniprot_found & ~validation_ht.seq_len_match
    ).count()
    n_not_found = validation_ht.filter(~validation_ht.uniprot_found).count()

    logger.info(f"ESM1B UniProt mapping validation summary:")
    logger.info(f"  Total proteins:             {n_total}")
    logger.info(f"  Resolved bare → isoform ID: {n_resolved}")
    logger.info(f"  Found in UniProt HT:        {n_found}")
    logger.info(f"  Sequence length match:      {n_match}")
    logger.info(f"  Sequence length mismatch:   {n_mismatch}")
    logger.info(f"  Not found in UniProt HT:    {n_not_found}")

    if n_mismatch > 0:
        logger.warning("Sequence length mismatches — possible wrong isoform mapping:")
        validation_ht.filter(
            validation_ht.uniprot_found & ~validation_ht.seq_len_match
        ).show()

    if n_not_found > 0:
        logger.warning("Proteins not found in UniProt 2021_04 sprot HT:")
        validation_ht.filter(~validation_ht.uniprot_found).show()


def parse_misfit(ht: hl.Table, mf_mapping_path: str) -> hl.Table:
    """
    Parse the Misfit score.

    Original file format (example filename: P06731.txt.gz):

        Uniprot_position    AA_alt    MisFit_D    MisFit_S
        1                   A         0.688342    0.00124805
        1                   C         0.999359    0.00388946
        1                   D         0.918895    0.00289978

    Expected `ht` input format:

        Uniprot_position    AA_alt    MisFit_D    MisFit_S      filename
        1                   A         0.688342    0.00124805    gs://missense-scoring/misfit/raw/MisFit_by_Uniprot/P06732.txt.gz
        1                   C         0.999359    0.00388946    gs://missense-scoring/misfit/raw/MisFit_by_Uniprot/P06732.txt.gz
        1                   D         0.918895    0.00289978    gs://missense-scoring/misfit/raw/MisFit_by_Uniprot/P06732.txt.gz

    `mf_mapping_path` input format:

        UniprotID    GeneID             TranscriptID       Symbol    ProteinID          UniprotEntryName    Strand   Chrom    Length    MisFit_sgene_mis       MisFit_sgene_ptv      logit_s_mean_mis    logit_s_sd_mis    logit_s_mean_ptv     logit_s_sd_ptv
        Q99972       ENSG00000034971    ENST00000037502    MYOC	     ENSP00000037502	MYOC_HUMAN          -        1        504       0.00581318221561312    0.0028308776672929    -5.141797           1.2674515         -5.86433362960815    2.04042434692383
        Q13395       ENSG00000059588    ENST00000040877    TARBP1	 ENSP00000040877	TARB1_HUMAN         -        1        1621      0.00281245358145288    0.0042722406797111    -5.8708816          1.5425556         -5.45133543014526    0.815543234348297
        Q15836       ENSG00000049245    ENST00000054666    VAMP3	 ENSP00000054666	VAMP3_HUMAN         +        1        100       0.014188575286456      0.0020731259137392    -4.241028           1.0843155         -6.17662239074707    1.54537832736969

    Output schema when run through `import_score` with `get_scores_config()["misfit"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_alt': str
            'uniprot_id': str
            'enst': str
            'MisFit_D': float64
            'MisFit_S': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_alt', 'uniprot_id', 'enst']
        ----------------------------------------

    .. note::

        - This score includes both Swiss-Prot and TrEMBL entries.
        - The UniProt release used for this score was 2021_04.
        - Only canonical UniProt isoforms are included.
        - The filename contains the UniProt ID, which is used to map to the Misfit
          mapping table.
        - The TranscriptID column in the Misfit mapping table is the Ensembl transcript
          ID from Ensembl version XXXX (GENCODE version XXXXX).
        - The amino acid position is 1-based.

    :param ht: The Hail Table to parse.
    :param mf_mapping_path: The path to the Misfit mapping table.
    :return: A Hail Table with the Misfit score.
    """
    mf_mapping_ht = hl.import_table(mf_mapping_path)
    mf_mapping_ht = mf_mapping_ht.select(
        **{
            UNIPROT_ID_FIELD: mf_mapping_ht.UniprotID,
            ENSEMBL_TRANSCRIPT_ID_FIELD: mf_mapping_ht.TranscriptID,
            ENSEMBL_GENE_ID_FIELD: mf_mapping_ht.GeneID,
            ENSEMBL_PROTEIN_ID_FIELD: mf_mapping_ht.ProteinID,
            GENE_SYMBOL_FIELD: mf_mapping_ht.Symbol,
        }
    )
    mf_mapping_ht = mf_mapping_ht.key_by(UNIPROT_ID_FIELD)

    ht = ht.transmute(**{UNIPROT_ID_FIELD: ht.filename.split("/")[-1].split("\.")[0]})
    ht = ht.annotate(**mf_mapping_ht[ht[UNIPROT_ID_FIELD]])

    return ht


# TODO: Confirm that numbering is all on the same base.
def parse_popeve(ht: hl.Table) -> hl.Table:
    """
    Parse the popEVE score.

    Original file format (example filename: NP_001310535.1.csv):

        mutant,gap frequency,popEVE,popped EVE,popped ESM-1v,EVE,ESM-1v
        M1A,0.751,-3.308,-2.907,-3.709,6.216,-3.254
        M1C,0.751,-3.473,-2.886,-4.06,6.078,-4.285
        M1D,0.751,-3.412,-2.896,-3.928,6.141,-3.826

    Expected `ht` input format:

        mutant    'gap frequency'    popEVE    'popped EVE'    'popped ESM-1v'    EVE      ESM-1v    filename
        M1A       0.751              -3.308    -2.907          -3.709             6.216    -3.254    gs://missense-scoring/popEVE_ukbb_20250312/NP_001310535.1.csv
        M1C       0.751              -3.473    -2.886          -4.06              6.078    -4.285    gs://missense-scoring/popEVE_ukbb_20250312/NP_001310535.1.csv
        M1D       0.751              -3.412    -2.896          -3.928             6.141    -3.826    gs://missense-scoring/popEVE_ukbb_20250312/NP_001310535.1.csv

    Output schema when run through `import_score` with `get_scores_config()["popeve"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'popEVE': float64
            'EVE': float64
            'ESM_1v': float64
            'NP': str
            'popped_EVE': float64
            'popped_ESM_1v': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt']
        ----------------------------------------

    .. note::

        - Unlike other scores, the popEVE score is not keyed by the Uniprot ID, but
          rather by the RefSeq protein ID.
        - The amino acid position is 1-based.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the popEVE score.
    """
    ht = ht.transmute(
        **{
            AA_POS_FIELD: hl.int(ht.mutant[1:-1]),
            AA_REF_FIELD: ht.mutant[0],
            AA_ALT_FIELD: ht.mutant[-1],
        },
        NP=ht.filename.split("/")[-1][:-4],
    )

    return ht


def parse_rasp(ht: hl.Table) -> hl.Table:
    """
    Parse the RaSP score.

    `ht` input schema:

        ----------------------------------------
        Row fields:
            'uniprot': str
            'pdbid': str
            'variant': str
            'wt_nlf': float64
            'mt_nlf': float64
            'score_ml_fermi': float64
            'score_ml': float64
            'b_factors': float64
        ----------------------------------------
        Key: ['uniprot', 'variant']
        ----------------------------------------

    Output schema when run through `import_score` with `get_scores_config()["rasp"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_id': str
            'rasp_score': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_id']
        ----------------------------------------

    .. note::

        - The amino acid position is 1-based.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_rasp.py) uses field names
        'uniprot_aa_pos', 'uniprot_aa_ref', 'uniprot_aa_alt' instead of the
        standardized 'aa_pos', 'aa_ref', 'aa_alt'. It also calls
        naive_coalesce(50) before annotating. This version uses the standardized
        field names and relies on the import_score pipeline for coalescing.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the RaSP score.
    """
    ht = ht.annotate(
        **{
            AA_POS_FIELD: hl.int(ht.variant[1:-1]),
            AA_REF_FIELD: ht.variant[0],
            AA_ALT_FIELD: ht.variant[-1],
            UNIPROT_ID_FIELD: ht.uniprot,
        },
        rasp_score=ht.score_ml,
    )

    return ht


def parse_cpt(ht: hl.Table) -> hl.Table:
    """
    Parse the CPT score.

    Original file format (example filename: TYRO_HUMAN.csv.gz):

        mutant,CPT1_score
        M1A,0.266730204583536
        M1R,0.2823860405594356
        M1N,0.4940127001804201

    Expected `ht` input schema:

        mutant    CPT1_score            filename
        M1A       0.266730204583536     gs://missense-scoring/cpt_all/TYRO_HUMAN.csv.gz
        M1R       0.2823860405594356    gs://missense-scoring/cpt_all/TYRO_HUMAN.csv.gz
        M1N       0.4940127001804201    gs://missense-scoring/cpt_all/TYRO_HUMAN.csv.gz

    Output schema when run through `import_score` with `get_scores_config()["cpt"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_entry': str
            'cpt1_score': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_entry']
        ----------------------------------------

    .. note::

        - The amino acid position is 1-based.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_cpt.py) was an empty file. This
        implementation comes from genetics_gym_cleaned.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the CPT score.
    """
    ht = ht.annotate(
        **{
            AA_POS_FIELD: hl.int(ht.mutant[1:-1]),
            AA_REF_FIELD: ht.mutant[0],
            AA_ALT_FIELD: ht.mutant[-1],
        },
        cpt1_score=hl.float(ht.CPT1_score),
        uniprot_entry=ht.filename.split("/")[-1].split("\.")[0],
    )

    return ht


def parse_proteinmpnn(ht: hl.Table, af2_path: str) -> hl.Table:
    """
    Parse the ProteinMPNN score.

    `ht` input schema:

        ----------------------------------------
        Row fields:
            'AF_structure_name': str
            'uniprot': str
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'ref_log_p': float64
            'alt_log_p': float64
            'proteinmpnn_llr': float64
        ----------------------------------------
        Key: ['uniprot', 'aa_pos', 'aa_ref', 'aa_alt']
        ----------------------------------------

    `af2_path` input schema:

        ----------------------------------------
        Row fields:
            'uniprot_isoform': str
            'uniprot_id': str
        ----------------------------------------
        Key: ['uniprot_id']
        ----------------------------------------

    Output schema when run through `import_score` with `get_scores_config()["proteinmpnn"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'uniprot_id': str
            'uniprot_isoform': str
            'proteinmpnn_llr': float64
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'uniprot_id']
        ----------------------------------------

    .. note::

        - The amino acid position is 1-based.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_proteinmpnn.py) uses a join() with
        the af2 table (keyed by 'uniprot'), then re-keys by ('uniprot_isoform',
        'aa_pos', 'aa_ref', 'aa_alt') and selects nothing (keeping only keys).
        This version uses annotate() with an index lookup to add the
        uniprot_isoform field, then renames 'uniprot' to 'uniprot_id'.

    :param ht: The Hail Table to parse.
    :param af2_path: The path to the AlphaFold2 mapping of Uniprot IDs to isoforms.
    :return: A Hail Table with the ProteinMPNN score.
    """
    af2_ht = hl.read_table(af2_path)
    ht = ht.annotate(**{UNIPROT_ISOFORM_FIELD: af2_ht[ht.uniprot].uniprot_isoform})

    return ht


def parse_revel(ht: hl.Table) -> hl.Table:
    """
    Parse the REVEL score.

    Original file format:

        chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid
        1,35142,35142,G,A,T,M,0.027,ENST00000417324
        1,35142,35142,G,C,T,R,0.035,ENST00000417324
        1,35142,35142,G,T,T,K,0.043,ENST00000417324

    Expected `ht` input schema:

        chr    hg19_pos    grch38_pos    ref    alt    aaref    aaalt    REVEL    Ensembl_transcriptid
        1      35142       35142         G      A      T        M        0.027    ENST00000417324
        1      35142       35142         G      C      T        R        0.035    ENST00000417324
        1      35142       35142         G      T      T        K        0.043    ENST00000417324

    Output schema when run through `import_score` with `get_scores_config()["revel"]`:

        ----------------------------------------
        Row fields:
            'locus': locus<grch38>
            'alleles': array<str>
            'enst': str
            'revel': float64
        ----------------------------------------
        Key: ['locus', 'alleles', 'enst']
        ----------------------------------------

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the REVEL score.
    """
    ht = ht.filter(ht.grch38_pos != ".")
    ht = ht.annotate(
        locus=hl.locus(
            "chr" + ht.chr, hl.int(ht.grch38_pos), reference_genome="GRCh38"
        ),
        alleles=[ht.ref, ht.alt],
        **{
            AA_REF_FIELD: ht.aaref,
            AA_ALT_FIELD: ht.aaalt,
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht.Ensembl_transcriptid.split(";"),
        },
        revel=hl.float(ht.REVEL),
    )
    ht = ht.explode(ENSEMBL_TRANSCRIPT_ID_FIELD)

    return ht


def parse_pai3d(ht: hl.Table) -> hl.Table:
    """
    Parse the PAI3D score.

    Original file format:

        chr,pos,non_flipped_ref,non_flipped_alt,gene_name,ref_aa,alt_aa,score_PAI3D
        chr1,69134,A,G,ENST00000335137.4,E,G,0.48945943988859647
        chr1,69101,A,G,ENST00000335137.4,E,G,0.6441008591651916
        chr1,69916,A,G,ENST00000335137.4,N,D,0.8164566327631475

    Expected `ht` input schema:

        chr    pos      non_flipped_ref    non_flipped_alt    gene_name            ref_aa    alt_aa    score_PAI3D
        chr1   69134    A                  G                  ENST00000335137.4    E         G         0.48945943988859647
        chr1   69101    A                  G                  ENST00000335137.4    E         G         0.6441008591651916
        chr1   69916    A                  G                  ENST00000335137.4    N         D         0.8164566327631475

    Output schema when run through `import_score` with `get_scores_config()["pai3d"]`:

        ----------------------------------------
        Row fields:
            'locus': locus<grch38>
            'alleles': array<str>
            'enst': str
            'aa_ref': str
            'aa_alt': str
            'score_PAI3D': float64
        ----------------------------------------
        Key: ['locus', 'alleles', 'enst']
        ----------------------------------------

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_pai3d.py) uses min_partitions=100;
        this version uses min_partitions=1000. The final version also does not
        select aa_ref/aa_alt fields in the output.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the PAI3D score.
    """
    ht = ht.annotate(
        locus=hl.locus(ht.chr, hl.int(ht.pos), "GRCh38"),
        alleles=[ht.non_flipped_ref, ht.non_flipped_alt],
        **{ENSEMBL_TRANSCRIPT_ID_FIELD: ht.gene_name.split("\.")[0]},
        score_PAI3D=hl.float(ht.score_PAI3D),
    )

    return ht


def parse_polyphen(ht: hl.Table) -> hl.Table:
    """
    Parse the Polyphen score.

    .. note::

        The PolyPhen score is pulled from the VEP annotated context table. The VEP
        version used was v105 which uses GENCODE 39.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_polyphen.py) had bugs: it referenced
        an undefined variable 'POLYPHE2_PATH' instead of CONTEXT_VEP_ANNOTATED_PATH,
        and had a typo 'ranscript_consequences' (missing leading 't'). It also used
        explode() on transcript_consequences then filtered, whereas this version uses
        map() + explode for a cleaner approach.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the Polyphen score.
    """
    csqs = ht.vep.transcript_consequences
    ht = ht.select(
        _=csqs.map(
            lambda x: x.select(
                **{
                    ENSEMBL_TRANSCRIPT_ID_FIELD: x.transcript_id,
                    ENSEMBL_GENE_ID_FIELD: x.gene_id,
                    GENE_SYMBOL_FIELD: x.gene_symbol,
                    POLYPHEN_SCORE_FIELD: x.polyphen_score,
                }
            ),
        )
    ).explode("_")
    ht = ht.annotate(**ht._)
    ht = ht.filter(
        ht[ENSEMBL_TRANSCRIPT_ID_FIELD].startswith("ENST")
        & hl.is_defined(ht.polyphen_score)
    )

    return ht


def parse_sift(ht: hl.Table) -> hl.Table:
    """
    Parse the SIFT score.

    .. note::

        The SIFT score is pulled from the VEP annotated context table (v105, GENCODE 39),
        the same source as PolyPhen. SIFT scores range from 0 to 1, where scores < 0.05
        are predicted to be damaging.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the SIFT score.
    """
    csqs = ht.vep.transcript_consequences
    ht = ht.select(
        _=csqs.map(
            lambda x: x.select(
                **{
                    ENSEMBL_TRANSCRIPT_ID_FIELD: x.transcript_id,
                    ENSEMBL_GENE_ID_FIELD: x.gene_id,
                    GENE_SYMBOL_FIELD: x.gene_symbol,
                    SIFT_SCORE_FIELD: x.sift_score,
                }
            ),
        )
    ).explode("_")
    ht = ht.annotate(**ht._)
    ht = ht.filter(
        ht[ENSEMBL_TRANSCRIPT_ID_FIELD].startswith("ENST")
        & hl.is_defined(ht.sift_score)
    )

    return ht


def parse_cadd(ht: hl.Table) -> hl.Table:
    """
    Parse the CADD score.

    Original file format:

        ##CADD GRCh38-v1.7 (c) University of Washington, Hudson-Alpha Institute for Biotechnology and Berlin Institute of Health at Charite - Universitatsmedizin Berlin 2013-2023. All rights reserved.
        #Chrom    Pos      Ref    Alt    RawScore    PHRED
        1         10001    T      A      0.767991	 7.993
        1         10001    T      C      0.799933	 8.285
        1         10001    T      G      0.777613	 8.080

    Expected `ht` input schema:

        #Chrom    Pos      Ref    Alt    RawScore    PHRED
        1         10001    T      A      0.767991	 7.993
        1         10001    T      C      0.799933	 8.285
        1         10001    T      G      0.777613	 8.080

    Output schema when run through `import_score` with `get_scores_config()["cadd"]`:

    .. note::

        - Used the GRCh38-v1.7 version of CADD.

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_cadd.py) does a two-step select
        (first to intermediate field names, then to locus/alleles/cadd_score).
        This version does a single annotate step.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the CADD score.
    """
    ht = ht.annotate(
        locus=hl.locus(
            "chr" + ht["#Chrom"], hl.int(ht["Pos"]), reference_genome="GRCh38"
        ),
        alleles=[ht["Ref"], ht["Alt"]],
        cadd_score=hl.float(ht["RawScore"]),
    )
    ht = ht.filter(hl.is_defined(ht.cadd_score))

    return ht


def parse_gpn_msa(ht: hl.Table) -> hl.Table:
    """
    Parse the GPN-MSA score.

    Original file format:

        1    10065    C    A    -0.39
        1    10065    C    G    -2.76
        1    10065    C    T    -0.47

    Expected `ht` input schema:

        f0    f1       f2    f3    f4
        1     10065    C     A     -0.39
        1     10065    C     G     -2.76
        1     10065    C     T     -0.47

    Output schema when run through `import_score` with `get_scores_config()["gpn_msa"]`:

        ----------------------------------------
        Row fields:
            'locus': locus<grch38>
            'alleles': array<str>
            'gpn_msa_score': float64
        ----------------------------------------
        Key: ['locus', 'alleles']
        ----------------------------------------

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the GPN-MSA score.
    """
    ht = ht.annotate(
        locus=hl.locus("chr" + ht.f0, hl.int(ht.f1), reference_genome="GRCh38"),
        alleles=[ht.f2, ht.f3],
        gpn_msa_score=hl.float(ht.f4),
    )

    return ht


def parse_am_isoforms(ht: hl.Table) -> hl.Table:
    """
    Parse the AlphaMissense isoforms score.

    Original file format:

        # Copyright 2023 DeepMind Technologies Limited
        #
        # Licensed under CC BY-NC-SA 4.0 license
        transcript_id         protein_variant    am_pathogenicity    am_class
        ENST00000000442.11    M1A                0.2808              likely_benign
        ENST00000000442.11    M1R                0.3341              likely_benign
        ENST00000000442.11    M1N                0.5455              ambiguous

    Expected `ht` input schema:

        transcript_id         protein_variant    am_pathogenicity    am_class
        ENST00000000442.11    M1A                0.2808              likely_benign
        ENST00000000442.11    M1R                0.3341              likely_benign
        ENST00000000442.11    M1N                0.5455              ambiguous

    Output schema when run through `import_score` with `get_scores_config()["am_isos"]`:

        ----------------------------------------
        Row fields:
            'aa_pos': int32
            'aa_ref': str
            'aa_alt': str
            'enst': str
            'AM_score': float64
            'enst_orig': str
        ----------------------------------------
        Key: ['aa_pos', 'aa_ref', 'aa_alt', 'enst']
        ----------------------------------------

    .. note::

        - The Ensembl transcript ID is the Ensembl transcript ID from GENCODE
          version 32 (GRCh38).

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_AM.py) uses field name 'AM' for the
        score; this version uses 'AM_score' to match the AM_SCORE_FIELD constant.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the AlphaMissense isoforms score.
    """
    ht = ht.annotate(
        **{
            AA_POS_FIELD: hl.int(ht.protein_variant[1:-1]),
            AA_REF_FIELD: ht.protein_variant[0],
            AA_ALT_FIELD: ht.protein_variant[-1],
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht.transcript_id.split("\.")[0],
        },
        AM_score=hl.float(ht.am_pathogenicity),
        enst_orig=ht.transcript_id,
    )

    return ht


def parse_am_canonical(ht: hl.Table) -> hl.Table:
    """
    Parse the AlphaMissense canonical score.

    Original file format:

        # Copyright 2023 DeepMind Technologies Limited
        #
        # Licensed under CC BY-NC-SA 4.0 license
        #CHROM    POS      REF    ALT    genome    uniprot_id    transcript_id        protein_variant    am_pathogenicity    am_class
        chr1      69094    G      T      hg38      Q8NH21        ENST00000335137.4    V2L                0.2937              likely_benign
        chr1      69094    G      C      hg38      Q8NH21        ENST00000335137.4    V2L                0.2937              likely_benign
        chr1      69094    G      A      hg38      Q8NH21        ENST00000335137.4    V2M                0.3296              likely_benign

    Expected `ht` input schema:

        #CHROM    POS      REF    ALT    genome    uniprot_id    transcript_id        protein_variant    am_pathogenicity    am_class
        chr1      69094    G      T      hg38      Q8NH21        ENST00000335137.4    V2L                0.2937              likely_benign
        chr1      69094    G      C      hg38      Q8NH21        ENST00000335137.4    V2L                0.2937              likely_benign
        chr1      69094    G      A      hg38      Q8NH21        ENST00000335137.4    V2M                0.3296              likely_benign

    Output schema when run through `import_score` with `get_scores_config()["am_canonical"]`:

        ----------------------------------------
        Row fields:
            'locus': locus<grch38>
            'alleles': array<str>
            'uniprot_id': str
            'enst': str
            'AM_score': float64
            'enst_orig': str
            'consequence': str
            'genome': str
        ----------------------------------------
        Key: ['locus', 'alleles', 'uniprot_id', 'enst']
        ----------------------------------------

    .. note::

        - The Ensembl transcript ID is the Ensembl transcript ID from GENCODE
          version 32 (GRCh38).

    .. note:: genetics-gym-final difference

        The genetics-gym-final version (import_AM.py) had a bug in the canonical
        table processing: the 'enst' annotation was added to 'am_table' but then
        subsequent operations were done on 'am_table_fixed' (without enst).
        Additionally, it was missing the uniprot_id field. This version correctly
        includes both uniprot_id and enst in the output.

    :param ht: The Hail Table to parse.
    :return: A Hail Table with the AlphaMissense canonical score.
    """
    ht = ht.annotate(
        locus=hl.locus(ht.f0, hl.int(ht.f1), reference_genome="GRCh38"),
        alleles=[ht.f2, ht.f3],
        **{
            UNIPROT_ID_FIELD: ht.f5,
            ENSEMBL_TRANSCRIPT_ID_FIELD: ht.f6.split("\.")[0],
        },
        AM_score=hl.float(ht.f8),
        enst_orig=ht.f6,
        consequence=ht.f9,
        genome=ht.f4,
    )

    return ht


def get_scores_config() -> Dict[str, Dict[str, Any]]:
    """
    Get the scores configuration.

    :return: A dictionary of scores configuration.
    """
    return {
        "esm1b": {
            "path": ESM1B_PATH,
            "import_args": {
                "types": {
                    "aa_pos": hl.tint,
                    "aa_ref": hl.tstr,
                    "aa_alt": hl.tstr,
                    "esm_score": hl.tfloat,
                    "uniprot": hl.tstr,
                },
                "force": True,
                "missing": "",
            },
            "parse_func": parse_esm1b,
            "select_fields": [
                "original_uniprot_isoform_id",
                UNIPROT_ISOFORM_FIELD,
                *SCORE_FIELDS["esm1b"],
            ],
            "rename_fields": {"esm_score": ESM1B_SCORE_FIELD},
        },
        "rasp": {
            "path": RASP.path,
            "import_func": hl.read_table,
            "parse_func": parse_rasp,
        },
        "proteinmpnn": {
            "path": PROTEINMPNN.path,
            "import_func": hl.read_table,
            "parse_func": parse_proteinmpnn,
            "parse_args": {"af2_path": AF2_UNIPROT_ISOFORM_MAPPING.path},
            "rename_fields": {"uniprot": UNIPROT_ID_FIELD},
            "select_fields": [UNIPROT_ISOFORM_FIELD, *SCORE_FIELDS["proteinmpnn"]],
            "repartition_partitions": 1000,
        },
        "misfit": {
            "path": MISFIT_PATH,
            "import_args": {
                "source_file_field": "filename",
                "types": {
                    "Uniprot_position": hl.tint,
                    "AA_alt": hl.tstr,
                    "MisFit_D": hl.tfloat,
                    "MisFit_S": hl.tfloat,
                },
                "force": True,
                "missing": "",
            },
            "parse_func": parse_misfit,
            "parse_args": {"mf_mapping_path": MISFIT_MAPPING_PATH},
            "rename_fields": {"Uniprot_position": AA_POS_FIELD, "AA_alt": AA_ALT_FIELD},
        },
        "am_isos": {
            "path": AM_ISOFORMS_PATH,
            "import_args": {
                "force_bgz": True,
                "no_header": False,
                "comment": "#",
                "min_partitions": 1000,
            },
            "parse_func": parse_am_isoforms,
            "select_fields": [*SCORE_FIELDS["am_isos"], "enst_orig"],
        },
        "popeve": {
            "path": POPEVE_PATH,
            "import_args": {
                "delimiter": ",",
                "source_file_field": "filename",
                "types": {
                    "popEVE": hl.tfloat,
                    "popped EVE": hl.tfloat,
                    "popped ESM-1v": hl.tfloat,
                    "EVE": hl.tfloat,
                    "ESM-1v": hl.tfloat,
                },
                "force": True,
                "missing": "",
            },
            "parse_func": parse_popeve,
            "rename_fields": {
                "popped EVE": "popped_EVE",
                "popped ESM-1v": "popped_ESM_1v",
                "ESM-1v": ESM_1V_SCORE_FIELD,
            },
            "select_fields": [
                *SCORE_FIELDS["popeve"],
                "NP",
                "popped_EVE",
                "popped_ESM_1v",
            ],
        },
        "cpt": {
            "path": CPT_PATH,
            "import_args": {
                "delimiter": ",",
                "force": True,
                "source_file_field": "filename",
            },
            "parse_func": parse_cpt,
        },
        "am_canonical": {
            "path": AM_HG38_PATH,
            "import_args": {
                "force_bgz": True,
                "no_header": True,
                "comment": "#",
                "min_partitions": 1000,
            },
            "parse_func": parse_am_canonical,
            "select_fields": [
                *SCORE_FIELDS["am_canonical"],
                "enst_orig",
                "consequence",
                "genome",
            ],
        },
        "pai3d": {
            "path": PRIMATEAI3D_PATH,
            "import_func": hl.import_csv,
            # NOTE (genetics-gym-final difference): genetics-gym-final used
            # min_partitions=100 here.
            "import_args": {"min_partitions": 1000},
            "parse_func": parse_pai3d,
            "rename_fields": {"ref_aa": AA_REF_FIELD, "alt_aa": AA_ALT_FIELD},
            "select_fields": [AA_REF_FIELD, AA_ALT_FIELD, *SCORE_FIELDS["pai3d"]],
        },
        "revel": {
            "path": REVEL_PATH,
            "import_args": {"delimiter": ",", "min_partitions": 1000},
            "parse_func": parse_revel,
        },
        "polyphen": {
            "path": VEP_ANNOTATED_CONTEXT.path,
            "import_func": hl.read_table,
            "parse_func": parse_polyphen,
            "select_fields": [
                ENSEMBL_GENE_ID_FIELD,
                GENE_SYMBOL_FIELD,
                *SCORE_FIELDS["polyphen"],
            ],
        },
        "cadd": {
            "path": CADD_PATH,
            "import_args": {"filter": "##", "force_bgz": True, "min_partitions": 1000},
            "parse_func": parse_cadd,
        },
        "gpn_msa": {
            "path": GPN_MSA_PATH,
            "import_args": {
                "force_bgz": True,
                "no_header": True,
                "min_partitions": 1000,
            },
            "parse_func": parse_gpn_msa,
        },
        "mpc": {
            "path": MPC.path,
            "import_func": hl.read_table,
        },
        "sift": {
            "path": VEP_ANNOTATED_CONTEXT.path,
            "import_func": hl.read_table,
            "parse_func": parse_sift,
            "select_fields": [
                ENSEMBL_GENE_ID_FIELD,
                GENE_SYMBOL_FIELD,
                *SCORE_FIELDS["sift"],
            ],
        },
        "phylop": {
            "path": PHYLOP.path,
            "import_func": hl.read_table,
        },
    }


def main(args):
    """Import missense scores for Genetics Gym."""
    hl.init(
        log="/genetics_gym_missense_scores_import.log",
        tmp_dir="gs://gnomad-tmp-4day",
    )
    overwrite = args.overwrite
    resources = args.resources

    scores_config = get_scores_config()

    if args.import_all:
        resources = scores_config.keys()

    for r in resources:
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

        if r == "esm1b":
            logger.info("Validating ESM1B UniProt isoform mapping...")
            validation_ht = validate_esm1b_uniprot_mapping(ht)
            log_esm1b_validation_summary(validation_ht)

        ht.write(
            f"gs://gnomad-julia/genetics_gym/imported_vsm/{r}.ht",
            overwrite=overwrite,
        )
        logger.info(f"Finished importing {r}.\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(formatter_class=argparse.RawTextHelpFormatter)

    parser.add_argument(
        "--overwrite", help="Whether to overwrite output files.", action="store_true"
    )
    parser.add_argument(
        "--import-all",
        help="Import all data.",
        action="store_true",
    )
    parser.add_argument(
        "--resources",
        choices=list(get_scores_config().keys()),
        nargs="+",
        help="Resource to import. Choices are:\n\n"
        + "\n".join([f"- {key}" for key in get_scores_config().keys()]),
        default=None,
    )

    args = parser.parse_args()
    main(args)
