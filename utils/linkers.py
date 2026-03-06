"""GENCODE and UniProt linker table building functions.

1. convert_fasta_to_table: Generic FASTA -> Hail Table converter.
2. convert_gencode_transcripts_fasta_to_table: Parse GENCODE transcripts FASTA
   (with UTR5/CDS/UTR3 regions).
3. make_gencode_cds_table: Join transcripts and translations with GTF CDS
   intervals to produce a per-transcript CDS table (before exploding positions).
4. explode_gencode_positions: Explode the CDS table to one row per genomic
   position, annotated with locus, ref nucleotide, and amino acid position.
5. make_gencode_uniprot_map: Annotate GENCODE CDS table with UniProt matches.
6. build_gencode_cds_overlap_ht: Build locus-level CDS overlap table from GTF.
"""

import logging
from typing import List

import hail as hl
from pyspark.sql.functions import explode, split

from resources.resources import (
    GENCODE_CDS,
    GENCODE_GTF_PATH,
    GENCODE_POSITIONS,
    GENCODE_TRANSCRIPTS,
    GENCODE_TRANSCRIPTS_FASTA_PATH,
    GENCODE_TRANSLATIONS,
    GENCODE_TRANSLATIONS_FASTA_PATH,
    GENCODE_UNIPROT_MAP,
    GENCODE_V38_CDS,
    GENCODE_V38_GTF_PATH,
    GENCODE_V38_TRANSCRIPTS,
    GENCODE_V38_TRANSCRIPTS_FASTA_PATH,
    GENCODE_V38_TRANSLATIONS,
    GENCODE_V38_TRANSLATIONS_FASTA_PATH,
    GENCODE_V39_CDS_OVERLAP,
    GENCODE_V44_CDS_OVERLAP,
    GENCODE_V44_GTF_PATH,
    UNIPROT_MAPPING_RESOURCES,
)

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("genetics_gym_linkers")
logger.setLevel(logging.INFO)


# GENCODE version configuration.
GENCODE_VERSIONS = {
    "v39": {
        "transcripts_fasta": GENCODE_TRANSCRIPTS_FASTA_PATH,
        "translations_fasta": GENCODE_TRANSLATIONS_FASTA_PATH,
        "gtf": GENCODE_GTF_PATH,
        "transcripts": GENCODE_TRANSCRIPTS,
        "translations": GENCODE_TRANSLATIONS,
        "cds": GENCODE_CDS,
        "positions": GENCODE_POSITIONS,
        "uniprot_map": GENCODE_UNIPROT_MAP,
        "cds_overlap": GENCODE_V39_CDS_OVERLAP,
    },
    "v38": {
        "transcripts_fasta": GENCODE_V38_TRANSCRIPTS_FASTA_PATH,
        "translations_fasta": GENCODE_V38_TRANSLATIONS_FASTA_PATH,
        "gtf": GENCODE_V38_GTF_PATH,
        "transcripts": GENCODE_V38_TRANSCRIPTS,
        "translations": GENCODE_V38_TRANSLATIONS,
        "cds": GENCODE_V38_CDS,
    },
    "v44": {
        "gtf": GENCODE_V44_GTF_PATH,
        "cds_overlap": GENCODE_V44_CDS_OVERLAP,
    },
}


# Column names for the GENCODE transcripts FASTA Hail Table.
# Header format: >ENST|ENSG|HAVANA_G|HAVANA_T|TRANSCRIPT|GENE|NTLENGTH|UTR5:x-y|CDS:x-y|UTR3:x-y
COLNAMES_TRANSCRIPTS = [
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
COLNAMES_TRANSLATIONS = [
    "ensp",
    "enst",
    "ensg",
    "havana_g",
    "havana_t",
    "transcript",
    "gene",
    "aalength",
]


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

    # Remove version numbers from ENST and ENSG.
    ht = ht.annotate(enst=ht.enst.split("\\.")[0], ensg=ht.ensg.split("\\.")[0])

    # Repartition — wholetext=True loads the entire file into 1 partition.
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
    ht = convert_fasta_to_table(fasta_file, COLNAMES_TRANSCRIPTS)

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
        COLNAMES_TRANSLATIONS columns (must have ``enst`` and ``sequence``).
    :param gencode_gtf_ht: Hail Table from ``hl.experimental.import_gtf``
        (must have ``interval``, ``feature``, ``transcript_id``, ``strand``).
    :return: Hail Table with one row per transcript, including fields::
        enst, sequence (protein), cds_sequence, cds_len, gtf_cds_pos,
        gtf_cds_len, strand, chrom, cds_len_mismatch, cds_len_not_div_by_3.
    """
    build = hl.get_reference("default").name

    # Filter GTF data to keep only CDS features.
    gencode_gtf_ht = gencode_gtf_ht.filter(gencode_gtf_ht.feature == "CDS")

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
    ht = ht.annotate(**cds_len_ht[ht.enst])

    return ht


def explode_gencode_positions(
    cds_ht: hl.Table,
    reference_genome: str = "GRCh38",
) -> hl.Table:
    """
    Explode a per-transcript CDS table into one row per genomic position.

    This is the second half of what ``get_gencode_positions`` does in
    proemis3d. For each transcript, it maps CDS positions to genomic loci
    (handling strand orientation) and explodes to produce one row per
    nucleotide position with locus, ref allele, and amino acid position.

    :param cds_ht: Hail Table from ``make_gencode_cds_table``.
    :param reference_genome: Reference genome name (default "GRCh38").
    :return: Hail Table with one row per CDS nucleotide position, including
        fields: locus, ref, aapos, plus all fields from the input table.
    """
    # Build ref sequence and amino acid position arrays, respecting strand.
    aapos_expr = hl.flatten(hl.repeat(hl.range(hl.int(cds_ht.cds_len / 3)), 3))
    cds_ht = cds_ht.annotate(
        ref=hl.if_else(
            cds_ht.strand == "+",
            cds_ht.cds_sequence,
            hl.expr.functions.reverse_complement(cds_ht.cds_sequence, rna=False),
        ),
        aapos=hl.if_else(
            cds_ht.strand == "+",
            hl.sorted(aapos_expr),
            hl.sorted(aapos_expr, reverse=True),
        ),
    )

    # Zip positions with ref nucleotides and amino acid positions, then explode.
    ht = cds_ht.transmute(
        positions=hl.map(
            lambda gp, r, ap: hl.struct(
                locus=hl.locus(cds_ht.chrom, gp, reference_genome=reference_genome),
                ref=r,
                aapos=ap,
            ),
            cds_ht.gtf_cds_pos,
            hl.range(hl.len(cds_ht.ref)).map(lambda i: cds_ht.ref[i]),
            cds_ht.aapos,
        )
    ).explode("positions")

    return ht.transmute(**ht.positions)


def make_gencode_uniprot_map(cds_ht: hl.Table) -> hl.Table:
    """
    Annotate GENCODE CDS table with UniProt sequence matches across all releases.

    Unions all UniProt HTs (sprot + trembl across all releases), groups by protein
    sequence, and annotates each GENCODE transcript with the list of matching
    UniProt entries.

    :param cds_ht: GENCODE CDS Hail Table (gencode_v39_cds.ht), keyed by enst.
    :return: Hail Table with added ``uniprot_matches`` field
        (array<struct{release, db, uniprot_id, entry_name, uniprot_isoform_id,
        isoform_canonical, ensembl_enst_id}>).
    """
    # Load and union all UniProt HTs, tagging each row with release and db.
    parts = []
    for release, dbs in UNIPROT_MAPPING_RESOURCES.items():
        for db, resource in dbs.items():
            logger.info(f"Loading UniProt HT: {release}/{db} from {resource.path}")
            ht = resource.ht()
            ht = ht.select(
                "sequence",
                "uniprot_id",
                "entry_name",
                "uniprot_isoform_id",
                "isoform_canonical",
                "ensembl_enst_id",
            )
            ht = ht.annotate(release=release, db=db)
            ht = ht.key_by()
            parts.append(ht)

    combined = parts[0]
    for part in parts[1:]:
        combined = combined.union(part)

    # Group by sequence → collect all matching UniProt entries per sequence.
    matches_ht = combined.group_by("sequence").aggregate(
        uniprot_matches=hl.agg.collect(
            hl.struct(
                release=combined.release,
                db=combined.db,
                uniprot_id=combined.uniprot_id,
                entry_name=combined.entry_name,
                uniprot_isoform_id=combined.uniprot_isoform_id,
                isoform_canonical=combined.isoform_canonical,
                ensembl_enst_id=combined.ensembl_enst_id,
            )
        )
    )

    # Annotate GENCODE CDS (keyed by enst) with UniProt matches via sequence lookup.
    cds_ht = cds_ht.annotate(
        uniprot_matches=matches_ht[cds_ht.sequence].uniprot_matches
    )

    return cds_ht


def build_gencode_cds_overlap_ht(
    gencode_gtf_path: str,
    output_path: str,
    overwrite: bool = False,
) -> hl.Table:
    """
    Build a locus-level table of CDS-overlapping transcripts from a GENCODE GTF.

    For each locus that falls within a CDS exon, collects the set of overlapping
    transcripts with gene identifiers. The result is keyed by locus with an array
    of structs containing enst, ensg, and gene_symbol.

    :param gencode_gtf_path: Path to the GENCODE GTF file.
    :param output_path: GCS path to write the output Hail Table.
    :param overwrite: Whether to overwrite an existing table at output_path.
    :return: A Hail Table keyed by locus with a ``cds_transcripts`` field.
    """
    logger.info(f"Importing GTF from {gencode_gtf_path}...")
    gtf_ht = hl.experimental.import_gtf(
        gencode_gtf_path,
        reference_genome="GRCh38",
        skip_invalid_contigs=True,
        force=True,
    )

    # Filter to CDS features only.
    gtf_ht = gtf_ht.filter(gtf_ht.feature == "CDS")

    # Strip version suffixes from transcript_id and gene_id.
    gtf_ht = gtf_ht.annotate(
        transcript_id=gtf_ht.transcript_id.split("\\.")[0],
        gene_id=gtf_ht.gene_id.split("\\.")[0],
        chrom=gtf_ht.interval.start.contig,
    )

    # Group by (transcript, gene, chrom) and collect CDS intervals.
    transcript_ht = gtf_ht.group_by("transcript_id", "gene_id", "chrom").aggregate(
        intervals=hl.agg.collect(gtf_ht.interval),
        gene_name=hl.agg.take(gtf_ht.gene_name, 1)[0],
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

    logger.info(f"Writing CDS overlap table to {output_path}...")
    cds_ht = cds_ht.checkpoint(output_path, overwrite=overwrite)
    logger.info(f"Done. {cds_ht.count()} loci with CDS overlap.")

    return cds_ht
