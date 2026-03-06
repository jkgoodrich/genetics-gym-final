"""
Validate PAI3D import against GENCODE v35 protein sequences.

Steps:
1. Import GENCODE v35 translations FASTA → (enst, sequence) per transcript
2. Match sequences against UniProt 2021_02 (sprot+trembl) → ENST→UniProt map
3. Read PAI3D checkpoint HT
4. For each PAI3D (enst, aa_pos), check aa_ref matches GENCODE v35 sequence[aa_pos-1]
5. Report summary stats
"""
import hail as hl

hl.init(log="/validate_pai3d_gencode_v35.log", tmp_dir="gs://gnomad-tmp-4day")

from linkers.make_gencode_map import convert_fasta_to_table, COLNAMES_TRANSLATIONS
from resources.resources import UNIPROT_MAPPING_RESOURCES

# ---------- 1. Import GENCODE v35 translations FASTA ----------
GENCODE_V35_TRANSLATIONS_PATH = (
    "gs://gnomad-julia/genetics_gym/resources/gencode.v35.pc_translations.fa.gz"
)

fasta_ht = convert_fasta_to_table(GENCODE_V35_TRANSLATIONS_PATH, COLNAMES_TRANSLATIONS)
# Schema: ensp, enst, ensg, havana_g, havana_t, transcript, gene, aalength, sequence
# enst and ensg already have versions stripped

fasta_ht = fasta_ht.key_by("enst")
fasta_ht = fasta_ht.select("sequence")

n_transcripts = fasta_ht.count()
print(f"\n=== GENCODE v35 translations: {n_transcripts} transcripts ===")
fasta_ht.select(seq_len=hl.len(fasta_ht.sequence)).show(10)

# ---------- 2. Match against UniProt 2021_02 ----------
_select = ["uniprot_id", "uniprot_isoform_id", "isoform_canonical", "sequence"]
uniprot_ht = (
    UNIPROT_MAPPING_RESOURCES["2021_02"]["sprot"]
    .ht()
    .select(*_select)
    .union(
        UNIPROT_MAPPING_RESOURCES["2021_02"]["trembl"].ht().select(*_select)
    )
).key_by("sequence")

matched = uniprot_ht[fasta_ht.sequence]
fasta_ht = fasta_ht.annotate(
    matched_uniprot_id=matched.uniprot_id,
    matched_isoform_id=matched.uniprot_isoform_id,
    matched_is_canonical=matched.isoform_canonical,
)
fasta_ht = fasta_ht.annotate(
    uniprot_matched=hl.is_defined(fasta_ht.matched_uniprot_id)
)
fasta_ht = fasta_ht.cache()

n_total = fasta_ht.count()
stats = fasta_ht.aggregate(
    hl.struct(
        n_matched=hl.agg.count_where(fasta_ht.uniprot_matched),
        n_canonical=hl.agg.count_where(
            fasta_ht.uniprot_matched & fasta_ht.matched_is_canonical
        ),
        n_non_canonical=hl.agg.count_where(
            fasta_ht.uniprot_matched & ~fasta_ht.matched_is_canonical
        ),
        n_unmatched=hl.agg.count_where(~fasta_ht.uniprot_matched),
    )
)

print(f"\n=== GENCODE v35 → UniProt 2021_02 sequence matching ===")
print(f"  Total GENCODE v35 transcripts: {n_total}")
print(f"  Matched in UniProt 2021_02:    {stats.n_matched}")
print(f"    of which canonical:          {stats.n_canonical}")
print(f"    of which non-canonical:      {stats.n_non_canonical}")
print(f"  Not matched:                   {stats.n_unmatched}")

# ---------- 3. Read PAI3D checkpoint ----------
pai3d_ht = hl.read_table("gs://gnomad-julia/genetics_gym/imported_vsm/pai3d.ht")
n_pai3d = pai3d_ht.count()
print(f"\n=== PAI3D checkpoint: {n_pai3d} rows ===")

# How many PAI3D ENSTs are in GENCODE v35?
pai3d_ensts = pai3d_ht.group_by("enst").aggregate(n=hl.agg.count())
pai3d_ensts = pai3d_ensts.key_by("enst")
n_pai3d_ensts = pai3d_ensts.count()

gencode_match = fasta_ht[pai3d_ensts.enst]
pai3d_ensts = pai3d_ensts.annotate(
    in_gencode_v35=hl.is_defined(gencode_match),
    has_uniprot=hl.coalesce(
        hl.is_defined(gencode_match.matched_uniprot_id), False
    ),
    matched_uniprot_id=gencode_match.matched_uniprot_id,
)
pai3d_ensts = pai3d_ensts.cache()

enst_stats = pai3d_ensts.aggregate(
    hl.struct(
        n_in_gencode=hl.agg.count_where(pai3d_ensts.in_gencode_v35),
        n_with_uniprot=hl.agg.count_where(pai3d_ensts.has_uniprot),
        n_not_in_gencode=hl.agg.count_where(~pai3d_ensts.in_gencode_v35),
    )
)

print(f"\n=== PAI3D ENSTs vs GENCODE v35 ===")
print(f"  Total PAI3D ENSTs:             {n_pai3d_ensts}")
print(f"  Found in GENCODE v35:          {enst_stats.n_in_gencode}")
print(f"  With UniProt 2021_02 match:    {enst_stats.n_with_uniprot}")
print(f"  Not in GENCODE v35:            {enst_stats.n_not_in_gencode}")

if enst_stats.n_not_in_gencode > 0:
    print("\n=== PAI3D ENSTs NOT in GENCODE v35 (first 20) ===")
    pai3d_ensts.filter(~pai3d_ensts.in_gencode_v35).show(20)

# ---------- 4. Validate aa_ref against GENCODE v35 sequence ----------
# Deduplicate to unique (enst, aa_pos) → aa_ref
pos_ht = pai3d_ht.group_by("enst", "aa_pos").aggregate(
    aa_ref=hl.agg.take(pai3d_ht.aa_ref, 1)[0]
)

# Check sequence[aa_pos - 1] == aa_ref (1-based to 0-based)
gencode_seq = fasta_ht[pos_ht.enst].sequence
pos_ht = pos_ht.annotate(
    gencode_aa=hl.if_else(
        hl.is_defined(gencode_seq)
        & (pos_ht.aa_pos >= 1)
        & (pos_ht.aa_pos <= hl.len(gencode_seq)),
        gencode_seq[pos_ht.aa_pos - 1],
        hl.missing(hl.tstr),
    )
)
pos_ht = pos_ht.annotate(
    aa_matches=hl.case()
    .when(hl.is_missing(pos_ht.gencode_aa), hl.missing(hl.tbool))
    .default(pos_ht.aa_ref == pos_ht.gencode_aa)
)
pos_ht = pos_ht.cache()

n_positions = pos_ht.count()
aa_stats = pos_ht.aggregate(
    hl.struct(
        n_match=hl.agg.count_where(pos_ht.aa_matches == True),
        n_mismatch=hl.agg.count_where(pos_ht.aa_matches == False),
        n_no_gencode=hl.agg.count_where(hl.is_missing(pos_ht.aa_matches)),
    )
)

print(f"\n=== PAI3D aa_ref vs GENCODE v35 sequence validation ===")
print(f"  Total unique (enst, aa_pos):   {n_positions}")
print(f"  aa_ref matches GENCODE v35:    {aa_stats.n_match}")
print(f"  aa_ref MISMATCHES:             {aa_stats.n_mismatch}")
print(f"  No GENCODE v35 sequence:       {aa_stats.n_no_gencode}")

if aa_stats.n_mismatch > 0:
    print("\n=== Sample mismatches (first 20) ===")
    pos_ht.filter(pos_ht.aa_matches == False).show(20)

# ---------- 5. Position coverage per transcript ----------
# How many of each transcript's AA positions does PAI3D cover?
coverage = pos_ht.group_by("enst").aggregate(
    n_scored_positions=hl.agg.count(),
)
coverage = coverage.key_by("enst")
coverage = coverage.annotate(
    protein_length=hl.len(fasta_ht[coverage.enst].sequence),
)
coverage = coverage.annotate(
    coverage_pct=hl.if_else(
        hl.is_defined(coverage.protein_length) & (coverage.protein_length > 0),
        100.0 * coverage.n_scored_positions / coverage.protein_length,
        hl.missing(hl.tfloat64),
    )
)
coverage = coverage.cache()

cov_stats = coverage.aggregate(
    hl.struct(
        mean_coverage=hl.agg.mean(coverage.coverage_pct),
        median_scored=hl.agg.approx_quantiles(coverage.n_scored_positions, [0.5])[0],
        median_length=hl.agg.approx_quantiles(coverage.protein_length, [0.5])[0],
        n_full_coverage=hl.agg.count_where(coverage.coverage_pct >= 99.0),
        n_over_50=hl.agg.count_where(coverage.coverage_pct >= 50.0),
    )
)

print(f"\n=== PAI3D position coverage vs GENCODE v35 protein length ===")
print(f"  Mean coverage %:               {cov_stats.mean_coverage:.1f}%")
print(f"  Median scored positions:        {cov_stats.median_scored}")
print(f"  Median protein length:          {cov_stats.median_length}")
print(f"  Transcripts >= 99% coverage:   {cov_stats.n_full_coverage}")
print(f"  Transcripts >= 50% coverage:   {cov_stats.n_over_50}")

# Show a few examples
print("\n=== Coverage distribution (first 20 sorted by coverage_pct) ===")
coverage.order_by("coverage_pct").show(20)

print("\nDone.")
