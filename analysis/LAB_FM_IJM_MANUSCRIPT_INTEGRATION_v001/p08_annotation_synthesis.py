from pathlib import Path
import pandas as pd

out = Path("tables")

df = pd.read_csv(
    out / "IJM_ALL28_MASTER_TABLE.tsv",
    sep="\t"
)

assert len(df) == 28

cols = {
    "marker_id": "marker_id",
    "gene_symbol": "marker",

    "original_positive": "original_positive",
    "original_candidate_loci": "original_loci",

    "annotation_all_gene_rule_positive":
        "gene_rule_positive",

    "annotation_all_EC_rule_positive":
        "EC_rule_positive",

    "annotation_all_both_same_locus":
        "both_same_locus",

    "annotation_all_discordant_disjoint_nonempty":
        "disjoint_positive_assemblies",

    "annotation_all_different_locus_sets":
        "different_locus_sets",

    "original_gene_only_loci": "gene_only_loci",
    "original_EC_only_loci": "EC_only_loci",
    "original_gene_plus_EC_loci": "gene_plus_EC_loci",

    "proteome_original_supported_loci":
        "original_E3_loci",

    "proteome_original_conflict_loci":
        "original_conflict_loci",

    "proteome_original_unresolved_loci":
        "original_unresolved_loci",

    "proteome_original_without_support_loci":
        "original_without_support_loci",

    "proteome_additional_homolog_loci":
        "additional_E3_loci",

    "proteome_original_negative_now_supported":
        "original_negative_now_supported",

    "proteome_original_positive_without_family_support":
        "original_positive_without_family_support",

    "final_all_final_supported": "final_supported",
    "final_all_final_uncertain": "final_uncertain",
    "final_all_final_nondetection": "final_nondetection"
}

missing = set(cols) - set(df.columns)
assert not missing, missing

a = df[list(cols)].rename(columns=cols)

# Original annotation partition

assert (
    a.gene_only_loci
    + a.EC_only_loci
    + a.gene_plus_EC_loci
).eq(a.original_loci).all()

# Proteome-wide reassessment partition

assert (
    a.original_E3_loci
    + a.original_conflict_loci
    + a.original_unresolved_loci
    + a.original_without_support_loci
).eq(a.original_loci).all()

a["original_E3_pct"] = (
    100 * a.original_E3_loci / a.original_loci
)

a["net_supported_change"] = (
    a.final_supported - a.original_positive
)

# Retain all markers in original order.

a.to_csv(
    out / "IJM_ALL28_ANNOTATION_SYNTHESIS.tsv",
    sep="\t", index=False,
    float_format="%.4f"
)

metrics = [
    "original_loci",
    "gene_only_loci",
    "EC_only_loci",
    "gene_plus_EC_loci",
    "disjoint_positive_assemblies",
    "different_locus_sets",
    "original_E3_loci",
    "original_conflict_loci",
    "original_unresolved_loci",
    "original_without_support_loci",
    "additional_E3_loci",
    "original_negative_now_supported",
    "original_positive_without_family_support"
]

totals = pd.DataFrame([
    (c, int(a[c].sum()))
    for c in metrics
], columns=["metric", "value"])

assert a.original_loci.sum() == 26251
assert a.original_E3_loci.sum() == 20393
assert a.original_conflict_loci.sum() == 563
assert a.original_unresolved_loci.sum() == 4226
assert a.original_without_support_loci.sum() == 1069
assert a.additional_E3_loci.sum() == 2733
assert a.original_negative_now_supported.sum() == 18

totals.to_csv(
    out / "IJM_ANNOTATION_GLOBAL_TOTALS.tsv",
    sep="\t", index=False
)

print("=== ALL28 ANNOTATION SYNTHESIS ===")

print(a[[
    "marker",
    "original_loci",
    "disjoint_positive_assemblies",
    "original_E3_loci",
    "original_conflict_loci",
    "original_unresolved_loci",
    "original_without_support_loci",
    "additional_E3_loci"
]].to_string(index=False))

print("\n=== GLOBAL TOTALS ===")
print(totals.to_string(index=False))

print("\n=== ADHE CASE ===")

print(
    a[a.marker.eq("adhE")]
    .T.to_string(header=False)
)

print("\n=== ORIGINAL E3 SUPPORT RANKING ===")

print(a[[
    "marker",
    "original_E3_pct",
    "net_supported_change"
]].sort_values(
    "original_E3_pct"
).round(2).to_string(index=False))

print("\nPASS: annotation evidence synthesis")
