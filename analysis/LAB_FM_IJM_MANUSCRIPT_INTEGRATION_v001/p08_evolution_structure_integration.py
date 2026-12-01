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

def save(df, name):

    df.to_csv(
        out / name,
        sep="\t", index=False,
        na_rep="NA"
    )

# -------------------------------------------
# Targeted genomic validation
# -------------------------------------------

genomic = read(
    "P05_FINAL",
    "GENOMIC_TARGET_OUTCOMES.tsv"
)

missed = read(
    "P05_FINAL",
    "POTENTIALLY_MISSED_CDS.tsv"
)

split_hits = read(
    "P05_FINAL",
    "GENOMIC_SPLIT_HIT_REVIEW.tsv"
)

fba = read(
    "P05_FINAL",
    "FBA_CLASSIFICATION_COMPARISON.tsv"
)

assert len(genomic) == 80
assert len(missed) == 0
assert len(split_hits) == 4
assert len(fba) == 558

assert not genomic.duplicated([
    "marker_id", "Genome_ID"
]).any()

genomic_summary = genomic.groupby(
    ["marker", "genomic_target_reason",
     "final_family_state"],
    dropna=False
).agg(
    targets=("Genome_ID", "size"),
    genomic_HSP=("genomic_HSP", "sum"),
    genomic_E3_HSP=("genomic_E3_HSP", "sum"),
    genomic_E4_HSP=("genomic_E4_HSP", "sum"),
    genomic_E5_HSP=("genomic_E5_HSP", "sum")
).reset_index()

assert genomic_summary.targets.sum() == 80

save(
    genomic_summary,
    "IJM_GENOMIC_VALIDATION_SUMMARY.tsv"
)

save(
    genomic,
    "IJM_S_GENOMIC_TARGET_OUTCOMES.tsv"
)

save(
    split_hits,
    "IJM_S_GENOMIC_SPLIT_HITS.tsv"
)

save(
    fba,
    "IJM_S_FBA_CLASSIFICATION.tsv"
)

fba_summary = fba.groupby([
    "original_candidate",
    "P05_3_call",
    "FBA_v002_FBP_call",
    "FBA_v002_broad_class_II"
], dropna=False).size().reset_index(
    name="loci"
)

assert fba_summary.loci.sum() == 558

save(
    fba_summary,
    "IJM_FBA_EVIDENCE_SUMMARY.tsv"
)

# -------------------------------------------
# Phylogenetic evidence
# -------------------------------------------

trees = read(
    "P06_INTERPRETATION",
    "TREE_AUDIT.tsv"
)

splits = read(
    "P06_INTERPRETATION",
    "FOCUS_SPLITS.tsv"
)

coexistence = read(
    "P06_INTERPRETATION",
    "COEXISTENCE_STRONG_SPLITS.tsv"
)

assert len(trees) == 11
assert trees.status.eq("PASS").sum() == 9
assert trees.status.eq("HOLD_LOW_INFORMATION").sum() == 2

held = trees[trees.status.eq("HOLD_LOW_INFORMATION")]

assert set(held["group"]) == {
    "FBA_I_PF00274",
    "FBA_I_PF01791"
}

assert held.state.eq("HOLD").all()
assert held.pre_collapse_informative.eq(0).all()
assert held.ML_tips.isna().all()
assert held.ML_informative.isna().all()
assert trees[trees.status.eq("PASS")].state.eq("ML").all()


assert len(splits) == 24

assert splits.groupby(
    ["group", "edge"]
).size().eq(2).all()

strong = splits[splits.strong.eq(1)]

assert strong.SH_aLRT.ge(80).all()
assert strong.UFBoot.ge(95).all()

save(
    trees,
    "IJM_PHYLOGENETIC_TREE_SUMMARY.tsv"
)

save(
    splits,
    "IJM_SELECTED_PHYLOGENETIC_SPLITS.tsv"
)

save(
    coexistence,
    "IJM_S_PHYLOGENETIC_COEXISTENCE.tsv"
)

# -------------------------------------------
# References and residue-level evidence
# -------------------------------------------

refs = read(
    "P06_INTERPRETATION",
    "REFERENCE_PLACEMENT.tsv"
)

residues = read(
    "P06_INTERPRETATION",
    "RESIDUE_COUNTS.tsv"
)

domains = read(
    "P06_INTERPRETATION",
    "DOMAIN_ARCHITECTURES.tsv"
)

assert len(refs) == 34
assert len(residues) == 9
assert len(domains) == 154

save(
    refs,
    "IJM_S_PHYLOGENETIC_REFERENCES.tsv"
)

save(
    residues,
    "IJM_S_SEQUENCE_RESIDUE_EVIDENCE.tsv"
)

save(
    domains,
    "IJM_S_SUPPORTED_DOMAIN_ARCHITECTURES.tsv"
)

# -------------------------------------------
# Structural evidence
# -------------------------------------------

models = read(
    "P07_FINAL",
    "P07_T01_MODEL_CONFIDENCE.tsv"
)

global_geometry = read(
    "P07_FINAL",
    "P07_T02_GLOBAL_GEOMETRY.tsv"
)

local_geometry = read(
    "P07_FINAL",
    "P07_T03_LOCAL_GEOMETRY_UNIFIED.tsv"
)

limits = read(
    "P07_FINAL",
    "P07_T09_EVIDENCE_LIMITATIONS.tsv"
)

assert len(models) == 10
assert len(global_geometry) == 18
assert len(local_geometry) == 22
assert len(limits) == 5

assert models.mean_pLDDT.gt(95).all()

assert local_geometry.status.eq(
    "mapped"
).sum() == 21

assert local_geometry.status.eq(
    "gap"
).sum() == 1

save(
    models,
    "IJM_STRUCTURAL_MODEL_CONFIDENCE.tsv"
)

save(
    global_geometry,
    "IJM_GLOBAL_STRUCTURAL_COMPARISON.tsv"
)

save(
    local_geometry,
    "IJM_LOCAL_STRUCTURAL_COMPARISON.tsv"
)

save(
    limits,
    "IJM_STRUCTURAL_EVIDENCE_LIMITATIONS.tsv"
)

for name in [
    "P07_T04_NPR_WINDOW_SENSITIVITY.tsv",
    "P07_T05_NPR_DISCORDANCE.tsv",
    "P07_T06_ADHE_DOMAINS.tsv",
    "P07_T07_ADHE_PAE_SUMMARY.tsv",
    "P07_T08_RESIDUE_NUMBERING_QC.tsv",
    "P07_S_NPR_TAXONOMIC_DISTRIBUTION.tsv"
]:

    df = read("P07_FINAL", name)

    save(
        df,
        name.replace("P07_", "IJM_S_", 1)
    )

# -------------------------------------------
# LDH overlap and publication transparency
# -------------------------------------------

ldh = read(
    "P06",
    "LDH_REUSE_AUDIT.tsv"
)

assert len(ldh) == 2

assert (
    ldh.exact_matching_JSCS_SA1
    + ldh.outside_exact_JSCS_SA1
).eq(ldh.current_E3_loci).all()

assert ldh.exact_matching_ALT332.le(
    ldh.exact_matching_JSCS_SA1
).all()

save(
    ldh,
    "IJM_LDH_DATA_OVERLAP_AUDIT.tsv"
)

# -------------------------------------------
# Report
# -------------------------------------------

print("=== GENOMIC VALIDATION ===")
print(genomic_summary.to_string(index=False))

print("\n=== GENOMIC TOTALS ===")
print("Targets:", len(genomic))
print("HSP:", genomic.genomic_HSP.sum())
print("Potential missed CDS:", len(missed))
print("Split hit records:", len(split_hits))

print("\n=== FBA SUMMARY ===")
print(fba_summary.to_string(index=False))

print("\n=== PHYLOGENETIC SUMMARY ===")
print(trees[[
    "group", "state", "ML_tips",
    "model", "strong_edges", "status"
]].to_string(index=False))

print("\n=== SELECTED SPLITS ===")
print(splits[[
    "group", "edge", "side",
    "SH_aLRT", "UFBoot",
    "unique_AA", "loci",
    "LP_loci", "LP_assemblies"
]].to_string(index=False))

print("\n=== STRUCTURAL EVIDENCE ===")
print(limits.to_string(index=False))

print("\n=== LDH OVERLAP ===")
print(ldh[[
    "marker_id",
    "current_E3_loci",
    "exact_matching_JSCS_SA1",
    "exact_matching_ALT332",
    "outside_exact_JSCS_SA1"
]].to_string(index=False))

print("\n=== INTEGRATION INVENTORY ===")

for path in sorted(out.glob("*.tsv")):

    df = pd.read_csv(path, sep="\t")
    print(path.name, "rows:", len(df))

print("\nPASS: genomic, evolutionary and structural integration")
