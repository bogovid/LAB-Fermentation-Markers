from pathlib import Path
import pandas as pd

src = Path("structures/local_comparison")
out = Path("P07_FINAL_SYNTHESIS")
out.mkdir(exist_ok=True)

rows = []

inputs = [
    ("dPGM", "1E58",
     "DPGM_LOCAL_GEOMETRY_STANDARDIZED.tsv", 2),

    ("Pox", "1POW",
     "POX_LOCAL_GEOMETRY.tsv", 8),

    ("AdhE", "6TQH",
     "ADHE_LOCAL_GEOMETRY.tsv", 6),

    ("TPI", "1TRE",
     "TPI_LOCAL_GEOMETRY.tsv", 3)
]

for family, pdb, filename, expected in inputs:

    df = pd.read_csv(src / filename, sep="\t")

    assert len(df) == expected
    assert df["status"].eq("mapped").all()
    assert df["local_CA_count"].eq(11).all()
    assert df["identical_AA"].eq(True).all()

    df = df.rename(columns={
        "reference_position": "pdb_author_residue",
        "local_CA_count": "mapped_CA"
    })

    df["family"] = family
    df["reference_PDB"] = pdb
    df["reference_chain"] = "A"
    df["window_radius"] = 5
    df["requested_CA"] = 11
    df["unmapped_CA"] = 0
    df["source_file"] = filename

    rows.append(df)

# Npr: retain all window sizes separately.
npr = pd.read_csv(
    src / "NPR_LOCAL_GEOMETRY.tsv",
    sep="\t"
)

assert len(npr) == 9

npr = npr.rename(columns={
    "reference_site": "pdb_author_residue",
    "candidate_site": "candidate_position",
    "central_site_status": "status"
})

npr["family"] = "Npr"
npr["reference_PDB"] = "2NPX"
npr["reference_chain"] = "A"
npr["reference_AA"] = "C"
npr["identical_AA"] = npr["candidate_AA"].eq("C")
npr["source_file"] = "NPR_LOCAL_GEOMETRY.tsv"

npr.to_csv(
    out / "P07_T04_NPR_WINDOW_SENSITIVITY.tsv",
    sep="\t", index=False, na_rep="NA"
)

rows.append(
    npr[npr.window_radius.eq(5)].copy()
)

df = pd.concat(
    rows, ignore_index=True, sort=False
)

assert len(df) == 22
assert df["candidate"].nunique() == 10
assert df["family"].nunique() == 5
assert df["status"].eq("mapped").sum() == 21
assert df["status"].eq("gap").sum() == 1

assert (
    df["requested_CA"]
    == df["mapped_CA"] + df["unmapped_CA"]
).all()

assert not df.duplicated([
    "family", "candidate", "reference_PDB",
    "reference_chain", "pdb_author_residue",
    "window_radius"
]).any()

gap = df[df.status.eq("gap")]

assert gap["candidate_position"].isna().all()
assert gap["candidate_AA"].isna().all()
assert gap["site_pLDDT"].isna().all()

assert (
    df["local_fit_RMSD_A"]
    <= df["global_fit_local_RMSD_A"] + 0.0002
).all()

df["local_alignment_coverage"] = (
    df["mapped_CA"] / df["requested_CA"]
)

cols = [
    "family",
    "candidate",
    "reference_PDB",
    "reference_chain",
    "pdb_author_residue",
    "reference_AA",
    "candidate_position",
    "candidate_AA",
    "status",
    "identical_AA",
    "site_pLDDT",
    "local_mean_pLDDT",
    "window_radius",
    "requested_CA",
    "mapped_CA",
    "unmapped_CA",
    "local_alignment_coverage",
    "global_fit_local_RMSD_A",
    "local_fit_RMSD_A",
    "site_CA_distance_A",
    "source_file"
]

df = df[cols]

df.to_csv(
    out / "P07_T03_LOCAL_GEOMETRY_UNIFIED.tsv",
    sep="\t", index=False,
    na_rep="NA", float_format="%.4f"
)

print("=== UNIFIED LOCAL GEOMETRY ===")

print(df[[
    "family",
    "candidate",
    "pdb_author_residue",
    "candidate_position",
    "candidate_AA",
    "mapped_CA",
    "global_fit_local_RMSD_A",
    "local_fit_RMSD_A"
]].to_string(index=False))

print("\n=== FAMILY SUMMARY ===")

print(df.groupby("family").agg(
    candidates=("candidate","nunique"),
    comparisons=("candidate","size"),
    mapped_sites=("status",lambda x: (x=="mapped").sum()),
    gap_sites=("status",lambda x: (x=="gap").sum()),
    min_local_RMSD=("local_fit_RMSD_A","min"),
    max_local_RMSD=("local_fit_RMSD_A","max")
).to_string())

print("\nPASS: 5 families, 10 candidates, 22 local comparisons")
print("PASS: 21 mapped sites, 1 explicit gap")
print("PASS: 9 Npr window sensitivity comparisons")
