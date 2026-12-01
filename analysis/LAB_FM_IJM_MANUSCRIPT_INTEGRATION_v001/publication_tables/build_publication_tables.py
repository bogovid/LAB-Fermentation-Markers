from pathlib import Path
import pandas as pd
import hashlib
import shutil

ROOT = Path.cwd()
SRC = ROOT / "tables"
OUT = ROOT / "publication_tables/P09_TABLES_v002"

FIG = (
    ROOT / "figures"
    / "P09_AUTOMATED_FIGURE_PIPELINE_v003"
)

for name in ["main", "supplement", "qc", "captions"]:
    (OUT / name).mkdir(parents=True, exist_ok=True)

registry = []

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(name):
    p = SRC / name
    return pd.read_csv(p, sep="\t")

def export(df, name, folder, sources, caption):

    assert not df.columns.duplicated().any()
    assert not df.duplicated().any()

    tsv = OUT / folder / (name + ".tsv")
    csv = OUT / folder / (name + ".csv")

    df.to_csv(tsv, sep="\t", index=False)
    df.to_csv(csv, index=False)

    (OUT / "captions" / (name + ".txt")).write_text(
        caption + "\n"
    )

    registry.append({
        "table": name,
        "category": folder,
        "rows": len(df),
        "columns": len(df.columns),
        "sources": ";".join(map(str, sources)),
        "sha256": sha(tsv)
    })

    print(
        "PASS:", name,
        f"{len(df)} x {len(df.columns)}"
    )

# =====================================
# TABLE 1: MARKER EVIDENCE
# =====================================

main = read("IJM_ALL28_MAIN_TABLE.tsv")
ann = read("IJM_ALL28_ANNOTATION_SYNTHESIS.tsv")
master = read("IJM_ALL28_MASTER_TABLE.tsv")

assert len(main) == len(ann) == len(master) == 28
assert main.marker_id.is_unique
assert ann.marker_id.is_unique
assert master.marker_id.is_unique

assert set(main.marker_id) == set(ann.marker_id)
assert set(main.marker_id) == set(master.marker_id)

assert (
    main.E3_supported
    + main.uncertain
    + main.nondetected
).eq(507).all()

assert main.E3_supported.sum() == 13419
assert main.uncertain.sum() == 701
assert main.nondetected.sum() == 76

t1 = main[
    [
        "marker_id",
        "marker",
        "original_positive",
        "E3_supported",
        "uncertain",
        "nondetected"
    ]
].merge(
    ann[
        [
            "marker_id",
            "disjoint_positive_assemblies",
            "additional_E3_loci"
        ]
    ],
    on="marker_id",
    validate="one_to_one"
)

assert t1.disjoint_positive_assemblies.sum() == 504
assert t1.additional_E3_loci.sum() == 2733

t1.columns = [
    "Marker ID",
    "Marker",
    "Original positive",
    "Family supported",
    "Uncertain",
    "Nondetected",
    "Disjoint positive assemblies",
    "Additional E3 associations"
]

export(
    t1, "Table_01_Marker_evidence", "main",
    [
        "IJM_ALL28_MAIN_TABLE.tsv",
        "IJM_ALL28_ANNOTATION_SYNTHESIS.tsv"
    ],
    "Table 1. Original annotation-based detection "
    "and final family-level evidence across 507 "
    "genome assemblies. E3 denotes family-level "
    "support, not confirmed biochemical function. "
    "Nondetection does not establish gene absence."
)

# =====================================
# TABLE 2: PROTEIN DIVERSITY
# =====================================

cols = [
    "marker_id",
    "gene_symbol",
    "diversity_all_loci",
    "diversity_all_unique_AA",
    "diversity_all_CDS_variants",
    "diversity_lp_loci",
    "diversity_lp_unique_AA",
    "diversity_lp_multicopy_assemblies",
    "diversity_lp_max_copies"
]

t2 = master[cols].copy()

t2.columns = [
    "Marker ID",
    "Marker",
    "All loci",
    "All unique AA",
    "All CDS variants",
    "LP loci",
    "LP unique AA",
    "LP multicopy assemblies",
    "LP maximum copies"
]

assert t2.loc[
    t2.Marker.eq("pox"),
    "LP maximum copies"
].iloc[0] == 9

export(
    t2, "Table_02_Protein_diversity", "main",
    ["IJM_ALL28_MASTER_TABLE.tsv"],
    "Table 2. Sequence diversity and supported "
    "protein copy numbers. LP denotes the subset "
    "of 411 Lactiplantibacillus plantarum assemblies. "
    "Counts describe family-supported candidates, "
    "not experimentally confirmed enzyme activities."
)

# =====================================
# TABLE 3: PHYLOGENETIC SPLITS
# =====================================

co = read("IJM_FOCUS_COEXISTENCE.tsv")

spl = read("IJM_SELECTED_PHYLOGENETIC_SPLITS.tsv")

rows = []

for _, r in co.iterrows():

    q = spl[spl.edge.eq(r.edge)]

    assert len(q) == 2
    assert q.strong.eq(1).all()

    a = q[q.side.str.endswith("A")].iloc[0]
    b = q[q.side.str.endswith("B")].iloc[0]

    assert a.SH_aLRT == b.SH_aLRT
    assert a.UFBoot == b.UFBoot

    rows.append({
        "Protein group": r.group,
        "Split": r.edge,
        "SH-aLRT": a.SH_aLRT,
        "UFBoot": a.UFBoot,
        "Side A loci": a.loci,
        "Side B loci": b.loci,
        "All coexisting assemblies":
            r.all_coexisting_assemblies,
        "LP coexisting assemblies":
            r.LP_coexisting_assemblies,
        "LP coexistence (%)":
            r.LP_coexistence_pct
    })

t3 = pd.DataFrame(rows)

assert len(t3) == 5

export(
    t3, "Table_03_Phylogenetic_splits", "main",
    [
        "IJM_FOCUS_COEXISTENCE.tsv",
        "IJM_SELECTED_PHYLOGENETIC_SPLITS.tsv"
    ],
    "Table 3. Selected strongly supported "
    "maximum-likelihood tree splits and genomic "
    "coexistence of homologues assigned to opposite "
    "split sides. Split membership alone does not "
    "establish orthology or paralogy."
)

# =====================================
# TABLE 4: GLOBAL STRUCTURAL GEOMETRY
# =====================================

g = read("IJM_GLOBAL_STRUCTURAL_COMPARISON.tsv")

assert len(g) == 18
assert g.pair_id.is_unique

t4 = g[
    [
        "pair_id",
        "candidate_a",
        "comparator_b",
        "aligned_CA",
        "RMSD_A",
        "sequence_identity_pct",
        "TM_normalized_a",
        "TM_normalized_b"
    ]
].copy()

t4.columns = [
    "Comparison",
    "Protein A",
    "Protein B",
    "Aligned CA",
    "RMSD (angstrom)",
    "Sequence identity (%)",
    "TM-score A",
    "TM-score B"
]

export(
    t4, "Table_04_Global_structure", "main",
    ["IJM_GLOBAL_STRUCTURAL_COMPARISON.tsv"],
    "Table 4. Global structural comparisons. "
    "TM-scores are normalized separately by "
    "the lengths of proteins A and B. "
    "Structural similarity does not establish "
    "identical catalytic function."
)

# =====================================
# SUPPLEMENTARY TABLES
# Preserve all 34 original source tables.
# =====================================

supp = OUT / "supplement" / "source_tables"
supp.mkdir(exist_ok=True)

source_rows = []

for p in sorted(SRC.glob("*.tsv")):

    dest = supp / p.name

    shutil.copy2(p, dest)

    assert sha(p) == sha(dest)

    d = pd.read_csv(
        p, sep="\t",
        dtype=str, keep_default_na=False
    )

    source_rows.append({
        "file": p.name,
        "rows": len(d),
        "columns": len(d.columns),
        "sha256": sha(dest)
    })

assert len(source_rows) == 34

pd.DataFrame(source_rows).to_csv(
    OUT / "qc/SUPPLEMENT_SOURCE_INDEX.tsv",
    sep="\t", index=False
)

# =====================================
# NEW NPR PHYLOGENETIC EVIDENCE
# =====================================

names = [
    "NPR_FULL_AA_CYSTEINE_MAPPING.tsv",
    "NPR_ML_TIP_CYSTEINE_STATES.tsv",
    "NPR_CYSTEINE_MAPPING_SOURCES.tsv"
]

for name in names:

    p = FIG / "data" / name
    dest = supp / name

    shutil.copy2(p, dest)
    assert sha(p) == sha(dest)

npr = pd.read_csv(supp / names[1], sep="\t")

assert len(npr) == 140

cf = npr[npr.state.eq("cysteine_free")]

assert len(cf) == 61
assert cf.split_side.eq("B").all()
assert not npr.state.eq("mixed").any()

npr_summary = (
    npr.groupby(["split_side", "state"])
    .size()
    .rename("ML_tips")
    .reset_index()
)

export(
    npr_summary,
    "Supplement_NPR_tip_distribution",
    "supplement",
    names[:2],
    "Distribution of cysteine-free and "
    "cysteine-containing genomic Npr-like "
    "candidates across the selected ML split."
)

# =====================================
# FINAL REGISTRY AND MANIFEST
# =====================================

pd.DataFrame(registry).to_csv(
    OUT / "qc/PUBLICATION_TABLE_REGISTRY.tsv",
    sep="\t", index=False
)

manifest = OUT / "SHA256SUMS.txt"

files = sorted(
    p for p in OUT.rglob("*")
    if p.is_file() and p != manifest
)

manifest.write_text("".join(
    f"{sha(p)}  {p.relative_to(OUT)}\n"
    for p in files
))

print("\n=== FINAL SUMMARY ===")
print("Main tables: 4")
print("Preserved original source tables: 34")
print("Additional Npr source tables: 3")
print("Npr supplementary summary: 1")
print("PASS: numerical consistency checks")
print("PASS: publication table package")
print("Output:", OUT)
