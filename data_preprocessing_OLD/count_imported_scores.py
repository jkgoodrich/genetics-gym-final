"""Count proteins/genes/transcripts and total variants for each imported score HT."""
import hail as hl

hl.init(log="/count_imported_scores.log", tmp_dir="gs://gnomad-tmp-4day")

BASE = "gs://gnomad-julia/genetics_gym/imported_vsm"

# (resource_name, entity_field_or_None, entity_label)
SCORES = [
    ("esm1b", "uniprot_isoform", "isoforms"),
    ("misfit", "uniprot_isoform", "proteins"),
    ("rasp", "uniprot_id", "proteins"),
    ("proteinmpnn", "uniprot_id", "proteins"),
    ("cpt", "uniprot_entry", "proteins"),
    ("popeve", "NP", "NP accessions"),
    ("am_canonical", "uniprot_id", "proteins"),
    ("am_isos", "enst", "transcripts"),
    ("pai3d", "enst", "transcripts"),
    ("polyphen", "enst", "transcripts"),
    ("sift", "enst", "transcripts"),
    ("revel", "enst", "transcripts"),
    ("mpc", "enst", "transcripts"),
    ("cadd", None, None),
    ("gpn_msa", None, None),
    ("phylop", None, None),
]

print(f"{'Score':<18} {'Entities':<28} {'Variants':>15}")
print("-" * 65)

for name, entity_field, entity_label in SCORES:
    path = f"{BASE}/{name}.ht"
    try:
        ht = hl.read_table(path)
    except Exception as e:
        print(f"{name:<18} {'[not found]':<28} {'--':>15}")
        continue

    n_rows = ht.count()

    if entity_field is not None:
        try:
            n_unique = ht.group_by(ht[entity_field]).aggregate(
                n=hl.agg.count()
            ).count()
            entity_str = f"{n_unique:,} {entity_label}"
        except Exception:
            entity_str = f"[field '{entity_field}' missing]"
    else:
        entity_str = "--"

    print(f"{name:<18} {entity_str:<28} {n_rows:>15,}")

    # For misfit, also count enst
    if name == "misfit":
        try:
            n_enst = ht.group_by(ht.enst).aggregate(n=hl.agg.count()).count()
            print(f"  {'(enst)':<16} {n_enst:,} transcripts")
        except Exception:
            pass

print("\nDone.")
