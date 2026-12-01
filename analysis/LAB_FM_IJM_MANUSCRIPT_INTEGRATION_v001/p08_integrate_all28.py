from pathlib import Path
import hashlib
import pandas as pd

out = Path("tables")
out.mkdir(exist_ok=True)

reg = pd.read_csv(
    "P08_SOURCE_REGISTRY.tsv", sep="\t"
)

def read(stage, name):

    hit = reg[
        reg.stage.eq(stage)
        & reg.filename.eq(name)
    ]

    assert len(hit) == 1, (stage, name)

    row = hit.iloc[0]
    path = Path(row.absolute_path)

    digest = hashlib.sha256(
        path.read_bytes()
    ).hexdigest()

    assert digest == row.sha256, path

    return pd.read_csv(path, sep="\t")

# -----------------------------------------
# Original marker inventory
# -----------------------------------------

original = read(
    "P01_P04",
    "ALL28_MARKER_SUMMARY.tsv"
)

assert len(original) == 28
assert original.marker_id.is_unique
assert original.QC.eq("PASS").all()
assert original.genomes.eq(507).all()

master = original[[
    "marker_id", "gene_symbol"
]].copy()

symbols = master.set_index(
    "marker_id"
).gene_symbol.to_dict()

def attach(df, prefix):

    global master

    df = df.copy()

    assert len(df) == 28
    assert df.marker_id.is_unique
    assert set(df.marker_id) == set(master.marker_id)

    for col in ["marker", "gene_symbol"]:

        if col in df.columns:

            assert df[col].eq(
                df.marker_id.map(symbols)
            ).all(), (prefix, col)

            df = df.drop(columns=col)

    df = df.rename(columns={
        c: prefix + c
        for c in df.columns
        if c != "marker_id"
    })

    master = master.merge(
        df,
        on="marker_id",
        validate="one_to_one"
    )

    assert len(master) == 28

# Original summary

attach(
    original.drop(columns=["QC"]),
    "original_"
)

# Annotation discordance

discordance = read(
    "P01_P04",
    "ALL28_ANNOTATION_DISCORDANCE.tsv"
)

assert len(discordance) == 84

for scope, prefix in [
    ("all", "annotation_all_"),
    ("L_plantarum", "annotation_lp_")
]:

    df = discordance[
        discordance.scope.eq(scope)
    ].drop(columns="scope")

    attach(df, prefix)

# Original L. plantarum diversity

lp_original = read(
    "P01_P04",
    "ALL28_LPLANTARUM_SUMMARY.tsv"
)

attach(
    lp_original.drop(columns=["rank","scope"]),
    "original_lp_"
)

# Reference calibration

readiness = read(
    "P05_CALIBRATION",
    "ALL28_DUAL_READINESS.tsv"
)

attach(readiness, "calibration_")

# Proteome-wide validation

proteome = read(
    "P05_PROTEOME",
    "ALL28_PREVALENCE_COMPARISON.tsv"
)

attach(
    proteome.drop(columns=["level","taxon"]),
    "proteome_"
)

# Final family evidence

for filename, prefix in [
    (
        "ALL28_FINAL_PREVALENCE.tsv",
        "final_all_"
    ),
    (
        "ALL28_LPLANTARUM_FINAL_SUMMARY.tsv",
        "final_lp_"
    )
]:

    df = read("P05_FINAL", filename)

    attach(
        df.drop(columns=["level","taxon"]),
        prefix
    )

# Supported protein diversity

diversity = read(
    "P06_INTERPRETATION",
    "MARKER_DIVERSITY.tsv"
)

assert len(diversity) == 56

print("P06 scopes:",
      diversity.scope.unique().tolist())

for n, prefix in [
    (507, "diversity_all_"),
    (411, "diversity_lp_")
]:

    df = diversity[
        diversity.assemblies.eq(n)
    ].drop(columns="scope")

    attach(df, prefix)

master = master.sort_values("marker_id")

# -----------------------------------------
# Cross-stage consistency checks
# -----------------------------------------

assert len(master) == 28

assert master.original_genomes.eq(507).all()
assert master.final_all_assemblies.eq(507).all()
assert master.final_lp_assemblies.eq(411).all()

assert master.original_positive.eq(
    master.final_all_original_positive
).all()

assert master.original_L_plantarum_positive.eq(
    master.final_lp_original_positive
).all()

assert master.final_all_final_supported.eq(
    master.diversity_all_supported_assemblies
).all()

assert master.final_lp_final_supported.eq(
    master.diversity_lp_supported_assemblies
).all()

assert (
    master.final_all_final_supported
    + master.final_all_final_uncertain
    + master.final_all_final_nondetection
).eq(507).all()

assert (
    master.final_lp_final_supported
    + master.final_lp_final_uncertain
    + master.final_lp_final_nondetection
).eq(411).all()

assert master.original_candidate_loci.sum() == 26251
assert master.original_unique_sequences.sum() == 4322

assert master.diversity_all_loci.sum() == 23126

assert master.final_all_final_supported.sum() == 13419
assert master.final_all_final_uncertain.sum() == 701
assert master.final_all_final_nondetection.sum() == 76

assert master.final_lp_final_supported.sum() == 11073
assert master.final_lp_final_uncertain.sum() == 435
assert master.final_lp_final_nondetection.sum() == 0

# -----------------------------------------
# Derived descriptive metrics
# -----------------------------------------

master["net_change_supported_assemblies"] = (
    master.final_all_final_supported
    - master.original_positive
)

master["net_change_supported_assemblies_lp"] = (
    master.final_lp_final_supported
    - master.original_L_plantarum_positive
)

master["original_prevalence_pct"] = (
    100 * master.original_positive / 507
)

master["final_supported_prevalence_pct"] = (
    100 * master.final_all_final_supported / 507
)

# Complete supplementary table

master.to_csv(
    out / "IJM_ALL28_MASTER_TABLE.tsv",
    sep="\t", index=False,
    na_rep="NA", float_format="%.4f"
)

# -----------------------------------------
# Compact manuscript table
# -----------------------------------------

cols = {
    "marker_id": "marker_id",
    "gene_symbol": "marker",
    "original_positive": "original_positive",
    "final_all_final_supported": "E3_supported",
    "final_all_final_uncertain": "uncertain",
    "final_all_final_nondetection": "nondetected",
    "diversity_all_loci": "E3_loci",
    "diversity_all_unique_AA": "E3_unique_AA",
    "final_lp_final_supported": "LP_supported",
    "diversity_lp_unique_AA": "LP_unique_AA",
    "diversity_lp_multicopy_assemblies": "LP_multicopy",
    "diversity_lp_max_copies": "LP_max_copies"
}

compact = master[list(cols)].rename(columns=cols)

compact.to_csv(
    out / "IJM_ALL28_MAIN_TABLE.tsv",
    sep="\t", index=False
)

print("\n=== IJM MAIN TABLE ===")
print(compact.to_string(index=False))

print("\n=== GLOBAL TOTALS ===")

for col in [
    "original_candidate_loci",
    "original_unique_sequences",
    "diversity_all_loci",
    "final_all_final_supported",
    "final_all_final_uncertain",
    "final_all_final_nondetection",
    "final_lp_final_supported",
    "final_lp_final_uncertain",
    "final_lp_final_nondetection"
]:
    print(col, master[col].sum(), sep=": ")

print("\n=== MASTER TABLE DIMENSIONS ===")
print("Markers:", len(master))
print("Columns:", len(master.columns))

print("\nPASS: integrated all 28 markers")
