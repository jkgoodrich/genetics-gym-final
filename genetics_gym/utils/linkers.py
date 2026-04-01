"""GENCODE and UniProt linker table building functions.

1. convert_fasta_to_table: Generic FASTA -> Hail Table converter.
2. convert_gencode_transcripts_fasta_to_table: Parse GENCODE transcripts FASTA
   (with UTR5/CDS/UTR3 regions).
3. make_gencode_cds_table: Join transcripts and translations with GTF CDS
   intervals to produce a per-transcript CDS table (before exploding positions).
4. explode_gencode_positions: Explode the CDS table to one row per genomic
   position, annotated with locus, ref nucleotide, and amino acid position.
5. make_gencode_uniprot_map: Annotate GENCODE CDS table with UniProt matches.
6. extract_gencode_transcript_tags: Extract canonical/MANE tags from GTF.
7. build_gencode_version_map: Build cross-GENCODE-version transcript map.
8. build_gencode_cds_overlap_ht: Build locus-level CDS overlap table from GTF.
9. build_missense_transcript_linker: Build missense variant x transcript linker
   from VEP-annotated context.
"""

import logging
from typing import Dict, List

import hail as hl
from gnomad.utils.vep import explode_by_vep_annotation, filter_vep_transcript_csqs
from pyspark.sql.functions import explode, split

from genetics_gym.resources.constants import (
    AA_ALT_FIELD,
    AA_POS_FIELD,
    AA_REF_FIELD,
    ENSEMBL_GENE_ID_FIELD,
    ENSEMBL_PROTEIN_ID_FIELD,
    ENSEMBL_TRANSCRIPT_ID_FIELD,
    GENE_SYMBOL_FIELD,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_linkers")
logger.setLevel(logging.INFO)


# Column names for the GENCODE transcripts FASTA Hail Table.
# Header format: >ENST|ENSG|HAVANA_G|HAVANA_T|TRANSCRIPT|GENE|NTLENGTH|UTR5:x-y|CDS:x-y|UTR3:x-y
GENCODE_TRANSCRIPTS_COLNAMES = [
    "enst",
    "ensg",
    "havana_g",
    "havana_t",
    "transcript",
    "gene",
    "ntlength",
    "index1",
    "index2",
    "index3",
]

# Column names for the GENCODE translations FASTA Hail Table.
# Header format: >ENSP|ENST|ENSG|HAVANA_G|HAVANA_T|TRANSCRIPT|GENE|AALENGTH
GENCODE_TRANSLATIONS_COLNAMES = [
    "ensp",
    "enst",
    "ensg",
    "havana_g",
    "havana_t",
    "transcript",
    "gene",
    "aalength",
]


def convert_uniprot_fasta_to_table(
    fasta_path: str, min_partitions: int = 100, human_only: bool = True
) -> hl.Table:
    """Convert a UniProt FASTA file to a Hail Table.

    Parses FASTA files with headers in the format::

        >db|accession|entry_name description OS=organism OX=taxid GN=gene PE=N SV=N

    Returns a Hail Table with fields parsed from the header and the protein
    sequence. By default, only human entries (OX=9606) are kept.

    :param fasta_path: Path to the UniProt FASTA file (local or GCS).
    :param min_partitions: Minimum number of partitions for the output table.
    :param human_only: If True, filter to human entries only (OX=9606).
    :return: Hail Table with ``uniprot_id``, ``entry_name``, ``db``,
        ``description``, ``gene_name``, ``sequence``, and ``aa_len`` fields.
    """
    spark = hl.utils.java.Env.spark_session()
    df = spark.read.format("text").load(fasta_path, wholetext=True)
    df = df.select(explode(split(df["value"], ">")).alias("entry"))

    ht = hl.Table.from_spark(df)
    ht = ht.filter(ht.entry != "")
    # Filter entries whose header lacks the expected "db|accession|entry_name"
    # pipe-delimited format (e.g. empty strings from the leading ">").
    ht = ht.filter(ht.entry.split("\n")[0].split("\\|").length() >= 3)

    split_expr = ht.entry.split("\n")
    header = split_expr[0]

    # Parse "db|accession|entry_name description OS=... GN=gene PE=N SV=N"
    pipe_split = header.split("\\|")
    entry_name_and_desc = pipe_split[2]
    desc_split = entry_name_and_desc.split(" ", 2)

    # Extract GN= field from the description (may not be present).
    gene_match = header.split("GN=")
    gene_name = hl.if_else(
        gene_match.length() > 1,
        gene_match[1].split(" ")[0],
        hl.missing(hl.tstr),
    )

    ht = ht.select(
        db=pipe_split[0],
        uniprot_id=pipe_split[1],
        entry_name=desc_split[0],
        description=hl.if_else(desc_split.length() > 1, desc_split[1], ""),
        gene_name=gene_name,
        sequence=hl.str("").join(split_expr[1:]).upper(),
    )
    ht = ht.annotate(aa_len=hl.len(ht.sequence))

    if human_only:
        ht = ht.filter(ht.description.contains("OX=9606 "))

    ht = ht.repartition(min_partitions)

    return ht


def build_alphafold2_sequences(canonical_ht, isoform_ht, accession_ht):
    """Combine canonical and isoform AlphaFold2 sequence tables.

    Unions two Hail Tables produced by ``convert_uniprot_fasta_to_table``,
    adds an ``is_isoform`` flag, joins with the AlphaFold DB accession IDs,
    and keys by ``uniprot_id``.

    :param canonical_ht: Hail Table from the canonical proteome FASTA.
    :param isoform_ht: Hail Table from the additional isoforms FASTA.
    :param accession_ht: Hail Table from the AlphaFold DB accession IDs CSV
        with fields ``accession``, ``af_start``, ``af_end``,
        ``af_entry_id``, and ``af_version``.
    :return: Combined Hail Table keyed by ``uniprot_id``.
    """
    canonical_ht = canonical_ht.annotate(is_isoform=False)
    isoform_ht = isoform_ht.annotate(is_isoform=True)

    ht = canonical_ht.union(isoform_ht)
    ht = ht.key_by("uniprot_id")

    accession_ht = accession_ht.key_by("accession")
    ht = ht.annotate(**accession_ht[ht.uniprot_id])

    return ht


def build_missense_transcript_linker(ht):
    """Build a missense variant × transcript linker from VEP-annotated context.

    Filters transcript consequences to missense Ensembl transcripts using
    ``filter_vep_transcript_csqs``, explodes by VEP annotation, and selects
    gene/transcript annotations.

    :param ht: VEP-annotated context Hail Table.
    :return: Hail Table keyed by (locus, alleles, enst).
    """
    # Filter to autosomes + chrX (exclude chrY and non-standard contigs).
    contigs = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    intervals = [hl.parse_locus_interval(c, reference_genome="GRCh38") for c in contigs]
    ht = hl.filter_intervals(ht, intervals)

    # Filter TCs to missense + ENST, then explode.
    ht = filter_vep_transcript_csqs(
        ht,
        synonymous=False,
        canonical=False,
        ensembl_only=True,
        csqs=["missense_variant"],
    )
    ht = explode_by_vep_annotation(ht)

    # Select gene/transcript annotations and amino acid substitution fields.
    csqs = ht.transcript_consequences
    aa_split = csqs.amino_acids.split("/")
    ht = ht.select(
        **{
            ENSEMBL_GENE_ID_FIELD: csqs.gene_id,
            ENSEMBL_TRANSCRIPT_ID_FIELD: csqs.transcript_id,
            ENSEMBL_PROTEIN_ID_FIELD: csqs.protein_id,
            GENE_SYMBOL_FIELD: csqs.gene_symbol,
            AA_POS_FIELD: csqs.protein_start,
            AA_REF_FIELD: aa_split[0],
            AA_ALT_FIELD: aa_split[1],
        },
        mane_select=hl.is_defined(csqs.mane_select),
        canonical=hl.is_defined(csqs.canonical),
    )

    # Key by (locus, alleles, enst) and deduplicate.
    ht = ht.key_by("locus", "alleles", ENSEMBL_TRANSCRIPT_ID_FIELD)
    ht = ht.distinct()

    return ht


def import_gencode_gtf(gtf_path: str) -> hl.Table:
    """Import a GENCODE GTF file as a Hail Table.

    :param gtf_path: Path to the GENCODE GTF file (local or GCS).
    :return: Hail Table with GTF annotations on GRCh38.
    """
    return hl.experimental.import_gtf(
        gtf_path,
        reference_genome="GRCh38",
        skip_invalid_contigs=True,
        force=True,
    )


def convert_fasta_to_table(
    fasta_file: str, colnames: List[str], min_partitions: int = 100
) -> hl.Table:
    """
    Convert a FASTA file to a Hail Table.

    Parses a FASTA file where headers are pipe-delimited (e.g. GENCODE format)
    and returns a Hail Table with one row per entry. Version suffixes are
    stripped from ENST and ENSG fields.

    :param fasta_file: Path to the FASTA file (local or GCS).
    :param colnames: Column names for the header fields (pipe-delimited).
    :param min_partitions: Minimum number of partitions for the output table.
    :return: Hail Table with parsed header fields and sequence.
    """
    spark = hl.utils.java.Env.spark_session()
    df = spark.read.format("text").load(fasta_file, wholetext=True)
    df = df.select(explode(split(df["value"], ">")).alias("sequence"))

    ht = hl.Table.from_spark(df)
    ht = ht.filter(ht.sequence != "")

    split_expr = ht.sequence.split("\n")
    split_info_expr = split_expr[0].split("\\|")
    ht = ht.select(
        **{
            n: hl.or_missing(
                (split_info_expr.length() > i)
                & ~hl.array(["", "-"]).contains(split_info_expr[i]),
                split_info_expr[i],
            )
            for i, n in enumerate(colnames)
        },
        sequence=hl.str("").join(split_expr[1:]).upper(),
    )

    # Remove chrY PAR transcripts (they duplicate chrX and would collide after
    # version stripping, e.g. ENST00000381311.8_PAR_Y → ENST00000381311).
    ht = ht.filter(~ht.enst.contains("_PAR_Y"))

    # Extract version numbers from ENST and ENSG before stripping.
    ht = ht.annotate(
        enst_version=hl.int32(ht.enst.split("\\.")[1]),
        ensg_version=hl.int32(ht.ensg.split("\\.")[1]),
    )

    # Remove version numbers from ENST and ENSG.
    ht = ht.annotate(enst=ht.enst.split("\\.")[0], ensg=ht.ensg.split("\\.")[0])

    # Repartition — wholetext=True loads the entire file into 1 partition.
    ht = ht.repartition(min_partitions)

    return ht


def convert_refseq_fasta_to_table(
    fasta_path: str, min_partitions: int = 100
) -> hl.Table:
    """
    Convert RefSeq protein FASTA files to a Hail Table.

    Parses FASTA files with headers in the format::

        >NP_001355183.1 killer cell immunoglobulin-like receptor ... [Homo sapiens]

    Returns a Hail Table keyed by ``np_id`` with fields ``description`` and
    ``sequence``.

    :param fasta_path: Glob pattern matching RefSeq protein FASTA files.
    :param min_partitions: Minimum number of partitions for the output table.
    :return: Hail Table with ``np_id``, ``description``, and ``sequence`` fields.
    """
    spark = hl.utils.java.Env.spark_session()
    df = spark.read.format("text").load(fasta_path, wholetext=True)
    from pyspark.sql.functions import explode, split

    df = df.select(explode(split(df["value"], ">")).alias("entry"))

    ht = hl.Table.from_spark(df)
    ht = ht.filter(ht.entry != "")

    split_expr = ht.entry.split("\n")
    header = split_expr[0]
    ht = ht.select(
        np_id=header.split(" ")[0],
        description=header.split(" ", 2)[1],
        sequence=hl.str("").join(split_expr[1:]).upper(),
    )

    ht = ht.key_by("np_id")
    ht = ht.repartition(min_partitions)

    return ht


def convert_gencode_transcripts_fasta_to_table(fasta_file: str) -> hl.Table:
    """
    Convert GENCODE transcripts FASTA file to a Hail Table.

    Parses the UTR5/CDS/UTR3 index fields from the header, extracts start/end
    positions for each region, and trims the sequence to the CDS range.

    :param fasta_file: Path to the GENCODE transcripts FASTA file.
    :return: Hail Table with fields: enst, ensg, gene, sequence, cds_sequence,
        utr5, cds, utr3 (each as array<int> of [start, end]).
    """
    ht = convert_fasta_to_table(fasta_file, GENCODE_TRANSCRIPTS_COLNAMES)

    # Organize the UTR5/CDS/UTR3 indices.
    # The three index fields can appear in any order depending on transcript
    # structure (e.g. a transcript may lack UTR5 or UTR3).
    ht = ht.annotate(
        index1=hl.or_missing(ht.index1.startswith("UTR5"), ht.index1),
        index2=(
            hl.case()
            .when(ht.index1.startswith("CDS"), ht.index1)
            .when(ht.index2.startswith("CDS"), ht.index2)
            .or_missing()
        ),
        index3=(
            hl.case()
            .when(ht.index1.startswith("UTR3"), ht.index1)
            .when(ht.index2.startswith("UTR3"), ht.index2)
            .when(ht.index3.startswith("UTR3"), ht.index3)
            .or_missing()
        ),
    )

    # Rename the indices to 'utr5', 'cds', and 'utr3'.
    names = ["utr5", "cds", "utr3"]
    ht = ht.rename({f"index{i + 1}": n for i, n in enumerate(names)})

    # Split the 'utr5', 'cds', and 'utr3' annotations into start and end
    # positions (e.g. "CDS:100-500" -> [100, 500]).
    ht = ht.annotate(
        **{
            n: hl.bind(lambda x: x.map(hl.int), ht[n].split(":")[1].split("-"))
            for n in names
        }
    )

    # Trim the sequence to the CDS range.
    ht = ht.annotate(cds_sequence=ht.sequence[ht.cds[0] - 1 : ht.cds[1]])

    return ht


def make_gencode_cds_table(
    transcripts_ht: hl.Table,
    translations_ht: hl.Table,
    gencode_gtf_ht: hl.Table,
) -> hl.Table:
    """
    Build a per-transcript CDS table.

    Joins transcripts, translations, and GTF CDS intervals.

    This is the first half of what ``get_gencode_positions`` does in proemis3d:
    it produces a table keyed by transcript with CDS positions, sequences,
    strand, and QC flags (cds_len_mismatch, cds_len_not_div_by_3) — but does
    NOT explode into one row per genomic position.

    :param transcripts_ht: Hail Table from
        ``convert_gencode_transcripts_fasta_to_table``.
    :param translations_ht: Hail Table from ``convert_fasta_to_table`` with
        GENCODE_TRANSLATIONS_COLNAMES columns (must have ``enst`` and ``sequence``).
    :param gencode_gtf_ht: Hail Table from ``hl.experimental.import_gtf``
        (must have ``interval``, ``feature``, ``transcript_id``, ``strand``).
    :return: Hail Table with one row per transcript, including fields::
        enst, sequence (protein), cds_sequence, cds_len, gtf_cds_pos,
        gtf_cds_len, strand, chrom, cds_len_mismatch, cds_len_not_div_by_3.
    """
    build = hl.get_reference("default").name

    # Filter GTF data to keep only CDS features.
    gencode_gtf_ht = gencode_gtf_ht.filter(gencode_gtf_ht.feature == "CDS")

    # Remove chrY PAR transcripts before version stripping to avoid collisions
    # (e.g. ENST00000381311.8_PAR_Y would map to the same ID as the chrX copy).
    gencode_gtf_ht = gencode_gtf_ht.filter(
        ~gencode_gtf_ht.transcript_id.contains("_PAR_Y")
    )

    # Strip version suffix from transcript_id (e.g. "ENST00000335137.4" ->
    # "ENST00000335137") to match the FASTA tables.
    gencode_gtf_ht = gencode_gtf_ht.annotate(
        transcript_id=gencode_gtf_ht.transcript_id.split("\\.")[0]
    )

    # Get list of intervals for each transcript, and keep strand information.
    gencode_gtf_ht = gencode_gtf_ht.annotate(chrom=gencode_gtf_ht.interval.start.contig)
    gencode_gtf_ht = gencode_gtf_ht.group_by(
        "transcript_id", "strand", "chrom"
    ).aggregate(intervals=hl.agg.collect(gencode_gtf_ht.interval))

    # Get CDS positions and lengths for each transcript in the GTF data.
    positions = gencode_gtf_ht.intervals.flatmap(
        lambda x: hl.range(x.start.position, x.end.position + 1)
    )
    gencode_gtf_ht = gencode_gtf_ht.transmute(
        gtf_cds_pos=hl.sorted(positions),
        gtf_cds_len=hl.len(positions),
    ).key_by("transcript_id")

    # Get CDS sequences and lengths for each transcript in the transcript data.
    transcripts_ht = transcripts_ht.select(
        "enst", "cds_sequence", cds_len=hl.len(transcripts_ht.cds_sequence)
    ).key_by("enst")

    # Join the CDS data from the GTF and transcript data.
    cds_len_ht = transcripts_ht.join(gencode_gtf_ht, how="inner")

    # Handle stop codons: if GTF CDS length is 3 less than FASTA CDS length,
    # trim the trailing stop codon from the FASTA sequence.
    cds_sequence_expr = hl.if_else(
        cds_len_ht.gtf_cds_len == (cds_len_ht.cds_len - 3),
        cds_len_ht.cds_sequence[:-3],
        cds_len_ht.cds_sequence,
    )
    cds_len_ht = cds_len_ht.annotate(
        cds_sequence=cds_sequence_expr,
        cds_len=hl.len(cds_sequence_expr),
    )

    # Add QC flags instead of filtering.
    cds_len_ht = cds_len_ht.annotate(
        cds_len_mismatch=cds_len_ht.gtf_cds_len != cds_len_ht.cds_len,
        cds_len_not_div_by_3=cds_len_ht.cds_len % 3 != 0,
    )

    # Annotate the translations data with CDS info from the joined table.
    ht = translations_ht.key_by("enst")
    ht = ht.annotate(aalength=hl.int(ht.aalength))
    ht = ht.annotate(**cds_len_ht[ht.enst])

    return ht


def explode_gencode_positions(
    ht: hl.Table,
    reference_genome: str = "GRCh38",
) -> hl.Table:
    """
    Explode a per-transcript CDS table into one row per genomic position.

    This is the second half of what ``get_gencode_positions`` does in
    proemis3d. For each transcript, it maps CDS positions to genomic loci
    (handling strand orientation) and explodes to produce one row per
    nucleotide position with locus, ref allele, and amino acid position.

    :param ht: Hail Table from ``make_gencode_cds_table``.
    :param reference_genome: Reference genome name (default "GRCh38").
    :return: Hail Table with one row per CDS nucleotide position, including
        fields: locus, ref, aapos, plus all fields from the input table.
    """
    # Build ref sequence and amino acid position arrays, respecting strand.
    aapos_expr = hl.flatten(hl.repeat(hl.range(hl.int(ht.cds_len / 3)), 3))
    ht = ht.annotate(
        ref=hl.if_else(
            ht.strand == "+",
            ht.cds_sequence,
            hl.expr.functions.reverse_complement(ht.cds_sequence, rna=False),
        ),
        aapos=hl.if_else(
            ht.strand == "+",
            hl.sorted(aapos_expr),
            hl.sorted(aapos_expr, reverse=True),
        ),
    )

    # Zip positions with ref nucleotides and amino acid positions, then explode.
    exploded = ht.transmute(
        positions=hl.map(
            lambda gp, r, ap: hl.struct(
                locus=hl.locus(ht.chrom, gp, reference_genome=reference_genome),
                ref=r,
                aapos=ap,
            ),
            ht.gtf_cds_pos,
            hl.range(hl.len(ht.ref)).map(lambda i: ht.ref[i]),
            ht.aapos,
        )
    ).explode("positions")

    return exploded.transmute(**exploded.positions)


def make_gencode_uniprot_map(ht, uniprot_hts):
    """Annotate GENCODE CDS table with UniProt sequence matches.

    Groups the UniProt table by protein sequence and annotates each GENCODE
    transcript with the list of matching UniProt entries.

    :param ht: GENCODE CDS Hail Table, keyed by enst.
    :param uniprot_ht: Combined UniProt Hail Table with fields: ``sequence``,
        ``uniprot_id``, ``entry_name``, ``uniprot_isoform_id``,
        ``isoform_canonical``, ``ensembl_enst_id``, ``release``, ``db``.
    :return: Hail Table with added ``uniprot_matches`` field.
    """
    uniprot_hts = [uniprot_ht.key_by() for uniprot_ht in uniprot_hts]
    uniprot_ht = uniprot_hts[0].union(*uniprot_hts[1:])

    # Group by sequence → collect all matching UniProt entries per sequence.
    uniprot_ht = uniprot_ht.group_by("sequence").aggregate(
        _=hl.agg.collect(
            uniprot_ht.row.select(
                "release",
                "db",
                "id",
                "uniprot_id",
                "entry_name",
                "uniprot_isoform_id",
                "isoform_canonical",
                "ensembl_enst_id",
            )
        )
    )

    # Annotate GENCODE CDS (keyed by enst) with UniProt matches via sequence lookup.
    ht = ht.annotate(uniprot_match_by_seq=uniprot_ht[ht.sequence]._)

    # Sort matches so entries whose ensembl_enst_id matches this transcript
    # come first. This disambiguates when multiple genes share the same
    # protein sequence (e.g. calmodulins CALM1/CALM2/CALM3).
    ht = ht.annotate(
        uniprot_match_by_seq=ht.uniprot_match_by_seq.sort(
            lambda x: ~(
                hl.is_defined(x.ensembl_enst_id)
                & x.ensembl_enst_id.split(";")
                .map(lambda e: e.split("\\.")[0])
                .contains(ht.enst)
            )
        )
    )

    return ht


def annotate_uniprot_conflict_status(ht, status_ht):
    """Annotate transcripts with UniProt API status for conflicting IDs.

    For transcripts where ``uniprot_match_by_seq`` contains entries from
    multiple different ``uniprot_id`` values (e.g. same protein encoded
    by different genes, or replaced/merged entries), adds a
    ``uniprot_conflict_status`` array with the API status for each
    distinct conflicting ID. Transcripts with only one ``uniprot_id``
    get missing for this field.

    :param ht: GENCODE-UniProt map HT with ``uniprot_match_by_seq``.
    :param status_ht: UniProt status HT keyed by ``uniprot_id``, from
        ``_create_reasons_table``.
    :return: HT with added ``uniprot_conflict_status`` field.
    """
    # Explode matches to one row per (enst, uniprot_id), deduplicate,
    # join with status_ht, then collect back per enst. This avoids
    # Hail IR issues with table lookups inside array lambdas.
    exploded = ht.select(
        _uid=ht.uniprot_match_by_seq.map(lambda x: x.uniprot_id)
    ).explode("_uid")
    # Re-key by (enst, _uid) so distinct() deduplicates on the pair,
    # not just enst (which would keep only one uid per transcript).
    exploded = exploded.key_by("enst", "_uid").distinct()

    # Count distinct uids per enst; keep only conflicts.
    uid_counts = exploded.group_by("enst").aggregate(_n=hl.agg.count())
    exploded = exploded.key_by("enst")
    exploded = exploded.filter(uid_counts[exploded.enst]._n > 1)

    # Join with status and collect per transcript.
    exploded = exploded.annotate(_status=status_ht[exploded._uid])
    collected = exploded.group_by(exploded.enst).aggregate(
        _conflict_statuses=hl.agg.collect(
            exploded._status.annotate(uniprot_id=exploded._uid)
        )
    )

    # Only transcripts with conflicts appear in collected; others get missing.
    ht = ht.annotate(uniprot_conflict_status=collected[ht.enst]._conflict_statuses)

    return ht


def extract_gencode_transcript_tags(gtf_path: str) -> hl.Table:
    """Extract canonical and MANE Select tags from a GENCODE GTF.

    ``hl.experimental.import_gtf`` deduplicates the multi-valued ``tag``
    attribute (keeping only the last value), so this function parses the
    raw attribute column to reliably detect specific tags.

    :param gtf_path: Path to the GENCODE GTF file (local or GCS).
    :return: Table keyed by ``enst`` (bare Ensembl transcript ID) with
        boolean fields ``is_mane_select`` and ``is_canonical``.
    """
    ht = hl.import_table(
        gtf_path,
        no_header=True,
        comment="#",
        delimiter="\t",
        force=True,
        min_partitions=10,
    )

    # Filter to transcript-level features.
    ht = ht.filter(ht.f2 == "transcript")

    # Extract transcript_id from attribute column and check for tags.
    ht = ht.select(
        enst=ht.f8.split('transcript_id "')[1].split('"')[0].split("\\.")[0],
        is_mane_select=ht.f8.contains('tag "MANE_Select"'),
        is_canonical=ht.f8.contains('tag "Ensembl_canonical"'),
    )

    # Remove chrY PAR transcripts (duplicates of chrX).
    ht = ht.filter(~ht.enst.contains("_PAR_Y"))

    return ht.key_by("enst")


def build_gencode_version_map(version_hts: Dict[str, hl.Table]) -> hl.Table:
    """Build a cross-GENCODE-version transcript map.

    For each Ensembl transcript appearing in any GENCODE version, collects
    per-version annotations (transcript/gene version numbers, protein sequence,
    CDS nucleotide sequence) into a ``gencode_versions`` struct.

    :param version_hts: Dict mapping GENCODE version strings (e.g. ``"v39"``)
        to Hail Tables keyed by ``enst`` with fields: ``ensg``,
        ``enst_version``, ``ensg_version``, ``protein_sequence``,
        ``cds_sequence``, and optionally ``is_mane_select``,
        ``is_canonical``.
    :return: Table keyed by ``enst`` with fields ``gene_id`` and
        ``gencode_versions`` (struct with one sub-struct per version).
    """
    versions = sorted(version_hts.keys())
    logger.info(f"Building version map for GENCODE versions: {versions}")

    # Ensure all inputs are keyed by enst.
    for v in versions:
        version_hts[v] = version_hts[v].key_by("enst")

    # Build union of all transcript IDs across versions via outer joins.
    # Checkpoint periodically to avoid OOM from long lazy chains.
    union_ht = version_hts[versions[0]].select()
    for i, v in enumerate(versions[1:], 1):
        union_ht = union_ht.join(version_hts[v].select(), how="outer")
        if i % 6 == 0:
            union_ht = union_ht.checkpoint(
                hl.utils.new_temp_file(f"version_map_union_{i}", "ht")
            )
            logger.info(f"  Checkpointed union after {i + 1} versions")

    # Annotate each version's data as a temporary field.
    for i, v in enumerate(versions):
        union_ht = union_ht.annotate(**{f"_{v}": version_hts[v][union_ht.enst]})
        if (i + 1) % 6 == 0:
            union_ht = union_ht.checkpoint(
                hl.utils.new_temp_file(f"version_map_annotated_{i}", "ht")
            )
            logger.info(f"  Checkpointed annotations after {i + 1} versions")

    # Resolve gene_id from the latest version where transcript appears.
    union_ht = union_ht.annotate(
        gene_id=hl.coalesce(*[union_ht[f"_{v}"].ensg for v in reversed(versions)])
    )

    # Build gencode_versions struct and select final fields.
    union_ht = union_ht.select(
        "gene_id",
        gencode_versions=hl.struct(
            **{
                v: hl.or_missing(
                    hl.is_defined(union_ht[f"_{v}"]),
                    hl.struct(
                        transcript_version=union_ht[f"_{v}"].enst_version,
                        gene_version=union_ht[f"_{v}"].ensg_version,
                        protein_sequence=union_ht[f"_{v}"].protein_sequence,
                        cds_sequence=union_ht[f"_{v}"].cds_sequence,
                        **{
                            f: union_ht[f"_{v}"][f]
                            for f in ("is_mane_select", "is_canonical")
                            if f in version_hts[v].row
                        },
                    ),
                )
                for v in versions
            }
        ),
    )

    # Add cross-version QC annotations.
    gv = union_ht.gencode_versions
    tv_set = hl.set(
        hl.array([gv[v].transcript_version for v in versions]).filter(hl.is_defined)
    )
    gv_set = hl.set(
        hl.array([gv[v].gene_version for v in versions]).filter(hl.is_defined)
    )
    ps_set = hl.set(
        hl.array([gv[v].protein_sequence for v in versions]).filter(hl.is_defined)
    )
    cs_set = hl.set(
        hl.array([gv[v].cds_sequence for v in versions]).filter(hl.is_defined)
    )
    union_ht = union_ht.annotate(
        all_transcript_versions=tv_set,
        any_diff_transcript_version=tv_set.length() > 1,
        all_gene_versions=gv_set,
        any_diff_gene_version=gv_set.length() > 1,
        any_diff_protein_sequence=ps_set.length() > 1,
        any_diff_cds_sequence=cs_set.length() > 1,
        any_missing=hl.any([hl.is_missing(gv[v]) for v in versions]),
    )

    return union_ht


def annotate_version_map_uniprot_matches(ht, uniprot_hts):
    """Annotate GENCODE version map with UniProt release matches per version.

    For each GENCODE version's protein sequence, looks up matching UniProt
    entries (grouped by sequence) and stores the matched releases. This
    allows downstream code to check whether a transcript's protein sequence
    in a given GENCODE version matched a specific UniProt release without
    needing extra joins at combine time.

    Adds a ``uniprot_releases_matched`` set<str> to each version's struct
    in ``gencode_versions``, containing the UniProt release strings whose
    sequences matched (e.g. ``{"2021_02", "2021_04", "2025_10"}``).

    :param ht: GENCODE version map HT (from ``build_gencode_version_map``).
    :param uniprot_hts: List of UniProt HTs (one per release, with
        ``release``, ``db``, ``sequence`` fields).
    :return: HT with ``uniprot_releases_matched`` added to each version.
    """
    # Build the same sequence-grouped table used by make_gencode_uniprot_map.
    uniprot_hts_unkeyed = [u.key_by() for u in uniprot_hts]
    uniprot_ht = uniprot_hts_unkeyed[0].union(*uniprot_hts_unkeyed[1:])
    uniprot_ht = uniprot_ht.group_by("sequence").aggregate(
        _releases=hl.agg.collect_as_set(uniprot_ht.release)
    )

    # For each GENCODE version, look up the protein sequence to get
    # which UniProt releases matched.
    gv = ht.gencode_versions
    versions = list(gv.dtype)
    version_updates = {}
    for v in versions:
        matched = uniprot_ht[gv[v].protein_sequence]._releases
        version_updates[v] = gv[v].annotate(
            uniprot_releases_matched=hl.or_missing(hl.is_defined(gv[v]), matched)
        )

    ht = ht.annotate(gencode_versions=ht.gencode_versions.annotate(**version_updates))

    return ht


def build_gencode_cds_overlap_ht(ht):
    """Build a locus-level table of CDS-overlapping transcripts from a GENCODE GTF.

    For each locus that falls within a CDS exon, collects the set of overlapping
    transcripts with gene identifiers. The result is keyed by locus with an array
    of structs containing enst, ensg, and gene_symbol.

    :param ht: GENCODE GTF Hail Table (from ``hl.experimental.import_gtf``).
    :return: A Hail Table keyed by locus with a ``cds_transcripts`` field.
    """
    # Filter to CDS features only.
    ht = ht.filter(ht.feature == "CDS")

    # Strip version suffixes from transcript_id and gene_id.
    ht = ht.annotate(
        transcript_id=ht.transcript_id.split("\\.")[0],
        gene_id=ht.gene_id.split("\\.")[0],
        chrom=ht.interval.start.contig,
    )

    # Group by (transcript, gene, chrom) and collect CDS intervals.
    transcript_ht = ht.group_by("transcript_id", "gene_id", "chrom").aggregate(
        intervals=hl.agg.collect(ht.interval),
        gene_name=hl.agg.take(ht.gene_name, 1)[0],
    )
    logger.info("Grouped CDS intervals by transcript.")

    # Explode intervals to individual positions and create loci.
    positions = transcript_ht.intervals.flatmap(
        lambda x: hl.range(x.start.position, x.end.position + 1)
    )
    transcript_ht = transcript_ht.transmute(
        loci=positions.map(
            lambda p: hl.locus(transcript_ht.chrom, p, reference_genome="GRCh38")
        )
    )
    transcript_ht = transcript_ht.explode("loci")
    transcript_ht = transcript_ht.transmute(locus=transcript_ht.loci)

    # Group by locus and collect all overlapping transcripts.
    cds_ht = transcript_ht.group_by("locus").aggregate(
        cds_transcripts=hl.agg.collect(
            hl.struct(
                enst=transcript_ht.transcript_id,
                ensg=transcript_ht.gene_id,
                gene_symbol=transcript_ht.gene_name,
            )
        )
    )
    cds_ht = cds_ht.key_by("locus")
    cds_ht = cds_ht.repartition(100)

    return cds_ht
