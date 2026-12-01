import os
from pathlib import Path
import pandas as pd

p01 = Path(
    os.path.join(os.environ["ANALYSIS_ROOT"], "LAB_FM_PIPELINE_PRODUCTION_v001", "results", "UM028", "P01")
)

out = Path("structures/Npr_cysteine_audit")

npr = pd.read_csv(
    out / "NPR_CYSTEINE_LOCUS_MAP.tsv",
    sep="\t", keep_default_na=False
)

ann = pd.read_csv(
    p01 / "loci.tsv",
    sep="\t", keep_default_na=False
)

cols = [
    "Locus_ID", "Protein_SHA256",
    "gene", "EC_number", "product", "detection"
]

assert not ann.duplicated("Locus_ID").any()
assert not npr.duplicated("Protein_ID").any()

merged = npr.merge(
    ann[cols],
    left_on="Protein_ID",
    right_on="Locus_ID",
    how="left",
    suffixes=("", "_P01"),
    indicator=True,
    validate="one_to_one"
)

matched = merged["_merge"] == "both"

assert (
    merged.loc[matched, "Protein_SHA256"]
    == merged.loc[matched, "Protein_SHA256_P01"]
).all(), "Protein hash mismatch"

merged["original_marker_call"] = matched

assert len(merged) == 951

zero = merged[
    merged["cysteine_count"] == 0
].copy()

assert len(zero) == 421

print("=== ORIGINAL MARKER COVERAGE ===")
print(pd.crosstab(
    merged.cysteine_free,
    merged.original_marker_call
).to_string())

print("\n=== CYSTEINE-FREE LOCI ===")
print("Total:", len(zero))
print("Original marker loci:",
      int(zero.original_marker_call.sum()))
print("Outside original marker:",
      int((~zero.original_marker_call).sum()))

z = zero[zero.original_marker_call]

print("\n=== GENE SYMBOLS ===")
print(z.gene.value_counts(dropna=False).to_string())

print("\n=== EC NUMBERS ===")
print(z.EC_number.value_counts(dropna=False).to_string())

print("\n=== PRODUCT ANNOTATIONS ===")
print(z["product"].value_counts(dropna=False).to_string())

print("\n=== DETECTION RULES ===")
print(z.detection.value_counts(dropna=False).to_string())

print("\n=== ANNOTATIONS BY CYSTEINE STATUS ===")

matched_data = merged[matched]

summary = matched_data.groupby(
    ["cysteine_free", "gene", "EC_number",
     "product", "detection"],
    dropna=False
).size().reset_index(name="loci")

print(summary.to_string(index=False))

merged.to_csv(
    out / "NPR_ANNOTATION_AUDIT.tsv",
    sep="\t", index=False
)

zero.to_csv(
    out / "NPR_CYSTEINE_FREE_ANNOTATIONS.tsv",
    sep="\t", index=False
)

summary.to_csv(
    out / "NPR_ANNOTATION_SUMMARY.tsv",
    sep="\t", index=False
)

print("\nPASS: annotation audit completed")
