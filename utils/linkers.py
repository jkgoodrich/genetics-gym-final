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
from gnomad.utils.constraint import (
    annotate_mutation_type,
    collapse_strand,
    trimer_from_heptamer,
)
from gnomad.utils.vep import CSQ_CODING, process_consequences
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


def make_gencode_uniprot_map(cds_ht, uniprot_ht):
    """Annotate GENCODE CDS table with UniProt sequence matches.

    Groups the UniProt table by protein sequence and annotates each GENCODE
    transcript with the list of matching UniProt entries.

    :param cds_ht: GENCODE CDS Hail Table, keyed by enst.
    :param uniprot_ht: Combined UniProt Hail Table with fields: ``sequence``,
        ``uniprot_id``, ``entry_name``, ``uniprot_isoform_id``,
        ``isoform_canonical``, ``ensembl_enst_id``, ``release``, ``db``.
    :return: Hail Table with added ``uniprot_matches`` field.
    """
    # Group by sequence → collect all matching UniProt entries per sequence.
    matches_ht = uniprot_ht.group_by("sequence").aggregate(
        uniprot_matches=hl.agg.collect(
            hl.struct(
                release=uniprot_ht.release,
                db=uniprot_ht.db,
                uniprot_id=uniprot_ht.uniprot_id,
                entry_name=uniprot_ht.entry_name,
                uniprot_isoform_id=uniprot_ht.uniprot_isoform_id,
                isoform_canonical=uniprot_ht.isoform_canonical,
                ensembl_enst_id=uniprot_ht.ensembl_enst_id,
            )
        )
    )

    # Annotate GENCODE CDS (keyed by enst) with UniProt matches via sequence lookup.
    cds_ht = cds_ht.annotate(
        uniprot_matches=matches_ht[cds_ht.sequence].uniprot_matches
    )

    return cds_ht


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


########################################################################################
# Base context table and missense transcript linker
########################################################################################


def create_broadcast_dict(key, value=None):
    """Create a broadcast join (local dictionary) from a Hail Table.

    :param key: Key expression (or a keyed Table).
    :param value: Value expression. If None, uses the row value of the Table.
    :return: Hail DictExpression.
    """
    if isinstance(key, hl.Table):
        key = key.key
    ht = key._indices.source
    if value is None:
        value = ht.row_value
    return hl.dict(ht.aggregate(hl.agg.collect((key, value)), _localize=False))


def annotate_with_mu(ht, mutation_ht, mu_annotation="mu_snp"):
    """Annotate SNP mutation rate for the input Table.

    Uses a broadcast join to look up mutation rates. Expects that ``ht``
    includes ``mutation_ht``'s key fields.

    :param ht: Input Table to annotate.
    :param mutation_ht: Mutation rate Table.
    :param mu_annotation: Name of the mutation rate field in ``mutation_ht``.
    :return: Table with mutation rate annotation added.
    """
    mu = create_broadcast_dict(mutation_ht, mutation_ht[mu_annotation]).get(
        hl.struct(**{k: ht[k] for k in mutation_ht.key})
    )
    return ht.annotate(
        **{mu_annotation: hl.case().when(hl.is_defined(mu), mu).or_error("Missing mu")}
    )


def convert_aa_three_to_one(ht):
    """Convert 3-letter amino acid codes to 1-letter codes.

    Maps ``aa_ref`` and ``aa_alt`` fields from 3-letter codes (e.g. "Ala")
    to 1-letter codes (e.g. "A"). Unknown codes are left unchanged.

    :param ht: Hail Table with ``aa_ref`` and ``aa_alt`` string fields.
    :return: Table with converted amino acid codes.
    """
    aa_dict = {
        "Ala": "A",
        "Arg": "R",
        "Asn": "N",
        "Asp": "D",
        "Cys": "C",
        "Gln": "Q",
        "Glu": "E",
        "Gly": "G",
        "His": "H",
        "Ile": "I",
        "Leu": "L",
        "Lys": "K",
        "Met": "M",
        "Phe": "F",
        "Pro": "P",
        "Ser": "S",
        "Thr": "T",
        "Trp": "W",
        "Tyr": "Y",
        "Val": "V",
        "Sec": "U",
        "Pyl": "O",
        "Asx": "B",
        "Glx": "Z",
        "Xaa": "X",
        "Ter": "*",
    }
    aa_mapping = hl.dict(aa_dict)
    return ht.annotate(
        aa_ref=aa_mapping.get(ht.aa_ref, ht.aa_ref),
        aa_alt=aa_mapping.get(ht.aa_alt, ht.aa_alt),
    )


def build_everything_raw_ht(context_ht, cov_ht, meth_ht, mut_ht):
    """Build the base context table from VEP-annotated context.

    Filters to coding SNVs on autosomes + chrX, annotates coverage,
    methylation level, mutation type, strand, and mutation rate, then
    processes VEP consequences and filters to coding variants.

    :param context_ht: VEP v105 annotated context Hail Table.
    :param cov_ht: Coverage Hail Table (keyed by locus).
    :param meth_ht: Methylation Hail Table (keyed by locus).
    :param mut_ht: Mutation rate Hail Table.
    :return: Hail Table (``everything_raw``) keyed by (locus, alleles).
    """
    # Filter to autosomes + chrX.
    context_ht = context_ht.filter(
        context_ht.locus.in_autosome() | (context_ht.locus.contig == "chrX")
    )

    # Annotate with coverage and methylation.
    context_ht = context_ht.annotate(
        coverage=cov_ht[context_ht.locus].median_approx,
        meth_levels=meth_ht[context_ht.locus].methylation_level,
    )

    # Extract trimer context and ref/alt alleles.
    context_ht = trimer_from_heptamer(context_ht)
    context_ht = context_ht.annotate(
        ref=context_ht.alleles[0], alt=context_ht.alleles[1]
    )

    # Filter to SNVs with valid 3-base context.
    context_ht = context_ht.filter(
        (hl.len(context_ht.ref) == 1)
        & (hl.len(context_ht.alt) == 1)
        & context_ht.context.matches("[ATCG]{3}")
        & (hl.len(context_ht.context) == 3)
    )

    # Annotate mutation type and coalesce methylation.
    context_ht = annotate_mutation_type(context_ht)
    context_ht = context_ht.annotate(
        methylation_level=hl.coalesce(context_ht.meth_levels, 0)
    )

    # Collapse strand.
    context_ht = collapse_strand(context_ht)

    # Transform methylation level (cpg-conditioned, different cutoffs for chrX).
    methylation_expr = context_ht.methylation_level
    methylation_cutoffs = hl.if_else(context_ht.locus.contig != "chrX", (5, 0), (3, 0))
    context_ht = context_ht.annotate(
        methylation_level=(
            hl.case()
            .when(context_ht.cpg & (methylation_expr > methylation_cutoffs[0]), 2)
            .when(context_ht.cpg & (methylation_expr > methylation_cutoffs[1]), 1)
            .default(0)
        ),
    )

    # Annotate mutation rate.
    context_ht = annotate_with_mu(context_ht, mut_ht)

    # Process VEP consequences and filter to coding.
    context_ht = process_consequences(context_ht)
    context_ht = context_ht.filter(
        hl.literal(CSQ_CODING).contains(context_ht.vep.worst_consequence_term)
    )

    return context_ht


def build_everything_ht(ht):
    """Build the everything table from everything_raw.

    Filters to MANE select + ENST coding transcripts, explodes to one row
    per transcript, extracts UniProt isoform and amino acid info from HGVSp,
    and converts amino acid codes from 3-letter to 1-letter.

    :param ht: Hail Table from ``build_everything_raw_ht``.
    :return: Hail Table with one row per variant × transcript.
    """
    # Filter transcript consequences to MANE select + ENST + coding.
    ht = ht.annotate(
        tc_filtered=ht.vep.transcript_consequences.filter(
            lambda x: hl.is_defined(x.mane_select)
            & x.transcript_id.startswith("ENST")
            & hl.literal(set(CSQ_CODING)).contains(x.most_severe_consequence)
        )
    )
    ht = ht.explode(ht.tc_filtered)

    # Extract UniProt isoform (first element of array, if present).
    ht = ht.annotate(
        uniprot=hl.or_missing(
            hl.len(ht.tc_filtered.uniprot_isoform) > 0,
            ht.tc_filtered.uniprot_isoform[0],
        )
    )

    # Drop the full VEP annotation.
    ht = ht.drop("vep")

    # Parse HGVSp to extract amino acid ref, position, and alt.
    pattern = r".*:p\.(\D+)(\d+)(\D+)"
    array_match = ht.tc_filtered.hgvsp.first_match_in(pattern)
    ht = ht.annotate(
        aa_ref=array_match[0],
        aa_pos=hl.int(array_match[1]),
        aa_alt=array_match[2],
    )

    # Convert 3-letter amino acid codes to 1-letter.
    ht = convert_aa_three_to_one(ht)

    return ht


def build_missense_transcript_linker(ht):
    """Build a missense variant × transcript linker table.

    Explodes VEP transcript consequences, filters to missense variants
    with ENST transcripts, and selects gene/transcript annotations.

    :param ht: Hail Table from ``build_everything_raw_ht``
        (or read from ``EVERYTHING_RAW``).
    :return: Hail Table keyed by (locus, alleles, enst).
    """
    # Explode transcript consequences.
    ht = ht.explode(ht.vep.transcript_consequences)

    # Filter to missense variants with ENST transcripts.
    ht = ht.filter(
        ht.vep.transcript_consequences.most_severe_consequence == "missense_variant"
    )
    ht = ht.filter(ht.vep.transcript_consequences.transcript_id.startswith("ENST"))

    # Select gene/transcript annotations.
    ht = ht.select(
        gene_symbol=ht.vep.transcript_consequences.gene_symbol,
        enst=ht.vep.transcript_consequences.transcript_id,
        ensp=ht.vep.transcript_consequences.protein_id,
        ensg=ht.vep.transcript_consequences.gene_id,
        mane_select=hl.is_defined(ht.vep.transcript_consequences.mane_select),
        canonical=hl.is_defined(ht.vep.transcript_consequences.canonical),
    )

    # Key by (locus, alleles, enst) and deduplicate.
    ht = ht.key_by("locus", "alleles", "enst")
    ht = ht.distinct()

    return ht
