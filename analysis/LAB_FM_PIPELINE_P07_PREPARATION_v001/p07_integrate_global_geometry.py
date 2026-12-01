from pathlib import Path
import hashlib
import pandas as pd
import numpy as np

out = Path("P07_FINAL_SYNTHESIS")
out.mkdir(exist_ok=True)

def read(path):
    return pd.read_csv(path, sep="\t")

def save(df, name):
    df.to_csv(
        out / name, sep="\t",
        index=False, na_rep="NA"
    )

def sha256(path):
    return hashlib.sha256(
        Path(path).read_bytes()
    ).hexdigest()

# --------------------------------------------
# T01: model confidence and provenance
# --------------------------------------------

candidates = read("P07_CANDIDATE_SELECTION.tsv")

afdb = read(
    "structures/AFDB/AFDB_STRUCTURE_QC.tsv"
)

cf = read(
    "structures/ColabFold/COLABFOLD_RANK1_QC.tsv"
)

all_cf = read(
    "structures/ColabFold/COLABFOLD_ALL_MODELS_QC.tsv"
)

assert len(candidates) == 10
assert candidates.candidate_id.is_unique
assert len(afdb) == 8
assert len(cf) == 6
assert len(all_cf) == 30

assert afdb.sequence_QC.eq("PASS").all()
assert all_cf.QC.eq("PASS").all()
assert afdb.exact_sequence.eq(True).all()
assert all_cf.exact_sequence.eq(True).all()

for candidate, group in all_cf.groupby("candidate"):
    assert sorted(group["rank"]) == [1,2,3,4,5]

assert all_cf.candidate.nunique() == 6
assert all_cf.PAE_dimensions_OK.eq(True).all()
assert all_cf.pLDDT_agreement.eq(True).all()

af = afdb[afdb["format"].eq("pdb")].copy()

assert len(af) == 4
assert af.candidate.is_unique
assert cf.candidate.is_unique
assert cf["rank"].eq(1).all()

af["structure_source"] = "AFDB"
af["model_version"] = "v6"

af["PDB_path"] = af.accession.map(
    lambda a: f"structures/AFDB/AF-{a}-F1-model_v6.pdb"
)

af["PDB_SHA256"] = af.PDB_path.map(sha256)

cf["structure_source"] = "ColabFold"
cf["model_version"] = "1.6.3_AF2_ptm"
cf["accession"] = pd.NA

for _, row in cf.iterrows():
    assert sha256(row.PDB_path) == row.PDB_SHA256

models = pd.concat(
    [af, cf], ignore_index=True, sort=False
)

assert len(models) == 10
assert models.candidate.is_unique

assert set(models.candidate) == set(
    candidates.candidate_id
)

models = candidates.merge(
    models,
    left_on="candidate_id",
    right_on="candidate",
    validate="one_to_one"
)

assert models.length.eq(models.expected_aa).all()
assert models.length.eq(models.observed_aa).all()

cols = [
    "candidate_id", "group", "species",
    "assembly", "assembly_accession", "locus",
    "length", "sha256", "structure_source",
    "accession", "model_version", "rank",
    "exact_sequence",
    "mean_pLDDT", "median_pLDDT",
    "pLDDT_ge90_pct", "pLDDT_70_90_pct",
    "pLDDT_50_70_pct", "pLDDT_lt50_pct",
    "pTM", "median_PAE", "mean_PAE",
    "PDB_SHA256", "PDB_path"
]

save(models[cols], "P07_T01_MODEL_CONFIDENCE.tsv")

# --------------------------------------------
# T02: global geometry and algorithm agreement
# --------------------------------------------

global_df = read(
    "structures/global_comparison/"
    "GLOBAL_STRUCTURE_COMPARISON.tsv"
)

concordance = read(
    "structures/global_comparison/"
    "ALGORITHM_CONCORDANCE.tsv"
)

design = read("P07_STRUCTURAL_COMPARISON_MATRIX.tsv")

assert len(global_df) == 36
assert len(concordance) == 18
assert len(design) == 18
assert global_df.pair_id.nunique() == 18

tm = global_df[
    global_df.algorithm.eq("TMalign")
].copy()

us = global_df[
    global_df.algorithm.eq("USalign")
].copy()

assert len(tm) == len(us) == 18
assert tm.pair_id.is_unique
assert us.pair_id.is_unique

tm = tm.sort_values("pair_id").reset_index(drop=True)
us = us.sort_values("pair_id").reset_index(drop=True)

identity_cols = [
    "pair_id", "family",
    "candidate_a", "comparator_b",
    "length_a", "length_b",
    "input_a_sha256", "input_b_sha256"
]

for col in identity_cols:
    assert tm[col].eq(us[col]).all(), col

metrics = [
    "aligned_CA", "RMSD_A",
    "sequence_identity",
    "TM_normalized_a", "TM_normalized_b",
    "coverage_a_pct", "coverage_b_pct"
]

for col in metrics:
    assert np.allclose(
        tm[col], us[col], atol=1e-8, rtol=0
    ), col

delta_cols = [
    c for c in concordance.columns
    if c.startswith("delta_")
]

assert concordance[delta_cols].eq(0).all().all()

assert set(zip(
    tm.family, tm.candidate_a, tm.comparator_b
)) == set(zip(
    design.family, design.candidate_a,
    design.comparator_b
))

assert tm.aligned_CA.le(tm.length_a).all()
assert tm.aligned_CA.le(tm.length_b).all()

tm["USalign_log"] = us["log"]
tm["algorithm_concordance"] = "PASS"
tm["sequence_identity_pct"] = (
    100 * tm.sequence_identity
)

tm = tm.rename(columns={
    "log": "TMalign_log",
    "algorithm": "reported_algorithm"
})

save(tm, "P07_T02_GLOBAL_GEOMETRY.tsv")

# Preserve complete, uncollapsed algorithm results.
save(
    global_df,
    "P07_S_GLOBAL_BOTH_ALGORITHMS.tsv"
)

save(
    all_cf,
    "P07_S_COLABFOLD_ALL_MODELS.tsv"
)

# --------------------------------------------
# Experimental reference provenance
# --------------------------------------------

refs = read("P07_REFERENCE_STRUCTURES.tsv")

pdb_qc = read(
    "structures/PDB/PDB_REFERENCE_QC.tsv"
)

assert len(refs) == 10
assert len(pdb_qc) == 9

save(refs, "P07_S_REFERENCE_PROVENANCE.tsv")
save(pdb_qc, "P07_S_REFERENCE_COORDINATE_QC.tsv")

print("=== T01 MODEL CONFIDENCE ===")

print(models[[
    "candidate_id", "length", "structure_source",
    "mean_pLDDT", "pTM", "median_PAE"
]].to_string(index=False))

print("\n=== T02 GLOBAL GEOMETRY ===")

print(tm[[
    "pair_id", "family",
    "aligned_CA", "RMSD_A",
    "sequence_identity_pct",
    "TM_normalized_a", "TM_normalized_b"
]].to_string(index=False))

print("\n=== SUMMARY ===")
print("Predicted structures:", len(models))
print("AFDB structures:", len(af))
print("Selected ColabFold structures:", len(cf))
print("All ColabFold models:", len(all_cf))
print("Global comparisons:", len(tm))
print("Algorithm concordance:", len(concordance))
print("Reference coordinate chains:", len(pdb_qc))

print("\nPASS: model and global geometry integration")
