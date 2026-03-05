"""Quick exploration of the PAI3D checkpoint HT to understand identifiers."""
import hail as hl

hl.init(log="/pai3d_explore.log", tmp_dir="gs://gnomad-tmp-4day")

ht = hl.read_table("gs://gnomad-julia/genetics_gym/imported_vsm/pai3d.ht")

print("=== Schema ===")
ht.describe()

print("\n=== First 20 rows ===")
ht.show(20)

print(f"\n=== Total rows: {ht.count()} ===")

# What does 'enst' look like?
print("\n=== Sample enst values (20 distinct) ===")
enst_sample = ht.aggregate(hl.agg.take(ht.enst, 20))
for v in enst_sample:
    print(f"  {v}")

# Check if they look like ENST IDs, gene symbols, or something else
print("\n=== enst values starting with 'ENST' ===")
n_enst = ht.aggregate(hl.agg.count_where(ht.enst.startswith("ENST")))
print(f"  Count: {n_enst}")

print("\n=== enst values starting with 'ENSG' ===")
n_ensg = ht.aggregate(hl.agg.count_where(ht.enst.startswith("ENSG")))
print(f"  Count: {n_ensg}")

print("\n=== enst values starting with 'NM_' ===")
n_nm = ht.aggregate(hl.agg.count_where(ht.enst.startswith("NM_")))
print(f"  Count: {n_nm}")

# Count unique enst values
n_unique = ht.aggregate(hl.agg.counter(ht.enst))
print(f"\n=== Unique enst values: {len(n_unique)} ===")

# Show top 20 most common
sorted_enst = sorted(n_unique.items(), key=lambda x: -x[1])[:20]
print("\n=== Top 20 most common enst values ===")
for name, count in sorted_enst:
    print(f"  {name}: {count}")

# Also check what the raw gene_name looked like (before split on '.')
# We can infer from enst — if they contain '.', the split worked; if not, no '.' was present
print("\n=== enst values containing '.' (would indicate split didn't fully strip) ===")
n_dot = ht.aggregate(hl.agg.count_where(ht.enst.contains(".")))
print(f"  Count: {n_dot}")

print("\nDone.")
