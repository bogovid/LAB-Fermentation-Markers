from pathlib import Path
import hashlib
import pandas as pd

tables = Path("tables")
out = Path("manuscript_evidence")

reg = pd.read_csv(
    "P08_SOURCE_REGISTRY.tsv", sep="\t"
)

old = pd.read_csv(
    out / "IJM_SCIENTIFIC_CLAIM_EVIDENCE.tsv",
    sep="\t"
)

assert len(old) == 782
assert old.claim_id.is_unique

claims = old.to_dict("records")

def sha(path):
    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()

def load(stage, filename):

    hit = reg[
        reg.stage.eq(stage)
        & reg.filename.eq(filename)
    ]

    assert len(hit) == 1

    row = hit.iloc[0]
    path = Path(row.absolute_path)

    assert sha(path) == row.sha256

    return pd.read_csv(path, sep="\t")

def save(df, filename):

    path = tables / filename

    df.to_csv(
        path, sep="\t",
        index=False, na_rep="NA"
    )

    return path

def add(section, subject, metric, value,
        unit, path, selector, limitation):

    claims.append({
        "claim_id": f"C{len(claims)+1:03d}",
        "section": section,
        "subject": subject,
        "metric": metric,
        "value": value,
        "unit": unit,
        "source_table": path.name,
        "source_selector": selector,
        "source_sha256": sha(path),
        "limitation": limitation
    })

LP = "Lactiplantibacillus plantarum"

# -----------------------------------------
# A. Dataset composition
# -----------------------------------------

tax = load(
    "P06_INTERPRETATION",
    "COHORT_TAXA.tsv"
)

assert len(tax) == 54
assert tax.assemblies.sum() == 507

assert tax.loc[
    tax.species.eq(LP), "assemblies"
].sum() == 411

path = save(
    tax, "IJM_DATASET_TAXONOMY.tsv"
)

for metric, value, selector in [
    ("total_assemblies", 507, "sum(assemblies)"),
    ("LP_assemblies", 411, f"species={LP}"),
    ("other_assemblies", 96, f"species!={LP}"),
    ("reported_species_labels", 54, "nrows")
]:

    add(
        "Dataset", "All28",
        metric, value, "count",
        path, selector,
        "Database-derived, taxonomically "
        "unbalanced assembly collection."
    )

# -----------------------------------------
# B. Reference panel calibration
# -----------------------------------------

refs = load(
    "P05_CALIBRATION",
    "ALL28_FINAL_REFERENCE_METADATA.tsv"
)

ready = load(
    "P05_CALIBRATION",
    "ALL28_DUAL_READINESS.tsv"
)

assert len(refs) == 151
assert refs.sequence_sha256.nunique() == 121
assert refs.marker_id.nunique() == 28
assert len(ready) == 28

path = save(
    refs, "IJM_S_REFERENCE_PANEL_METADATA.tsv"
)

for metric, value, selector in [
    ("reference_memberships", len(refs), "nrows"),
    ("unique_reference_AA",
     refs.sequence_sha256.nunique(),
     "nunique(sequence_sha256)"),
    ("marker_panels",
     refs.marker_id.nunique(),
     "nunique(marker_id)")
]:

    add(
        "Calibration", "Reference panels",
        metric, value, "count",
        path, selector,
        "Reference memberships and unique "
        "sequences are different units."
    )

path = save(
    ready, "IJM_REFERENCE_CALIBRATION.tsv"
)

for col in [
    "FAMILY_DETECTION_READINESS",
    "SPECIFIC_FUNCTION_READINESS"
]:

    for status, n in ready[col].value_counts().items():

        add(
            "Calibration", col,
            status, int(n), "markers",
            path, f"{col}={status}",
            "Readiness describes the reference "
            "criteria, not experimental validation."
        )

assert ready[
    "FAMILY_DETECTION_READINESS"
].eq("READY").sum() == 1

assert ready[
    "FAMILY_DETECTION_READINESS"
].eq("CONDITIONAL").sum() == 27

assert ready[
    "SPECIFIC_FUNCTION_READINESS"
].eq("CONDITIONAL").sum() == 27

assert ready[
    "SPECIFIC_FUNCTION_READINESS"
].eq("BLOCKED").sum() == 1

# -----------------------------------------
# C. Final evidence matrices
# -----------------------------------------

family = load(
    "P05_FINAL",
    "ALL28_REVISED_FAMILY_MATRIX.tsv"
)

function = load(
    "P05_FINAL",
    "ALL28_FUNCTION_EVIDENCE_MATRIX.tsv"
)

markers = [
    f"UM{i:03d}" for i in range(1,29)
]

assert len(family) == len(function) == 507
assert family.Genome_ID.is_unique
assert function.Genome_ID.is_unique

family = family.sort_values(
    "Genome_ID"
).reset_index(drop=True)

function = function.sort_values(
    "Genome_ID"
).reset_index(drop=True)

for col in [
    "Genome_ID", "Accession",
    "Species_current", "Genus"
]:

    assert family[col].eq(function[col]).all()

state_rows = []

for scope, mask in [
    ("all", family.Genome_ID.notna()),
    ("L_plantarum",
     family.Species_current.eq(LP))
]:

    for kind, matrix in [
        ("family", family),
        ("function", function)
    ]:

        counts = matrix.loc[
            mask, markers
        ].stack().value_counts()

        assert counts.sum() == mask.sum()*28

        for state, n in counts.items():

            state_rows.append({
                "scope": scope,
                "evidence_type": kind,
                "state": state,
                "pairs": int(n)
            })

states = pd.DataFrame(state_rows)

path = save(
    states, "IJM_FINAL_EVIDENCE_STATES.tsv"
)

def state_count(scope, kind, state):

    return int(states.loc[
        states.scope.eq(scope)
        & states.evidence_type.eq(kind)
        & states.state.eq(state),
        "pairs"
    ].sum())

assert state_count(
    "all", "family", "supported"
) == 13419

assert state_count(
    "all", "family", "uncertain"
) == 701

assert state_count(
    "all", "family", "nondetection"
) == 76

assert state_count(
    "L_plantarum", "family", "supported"
) == 11073

assert state_count(
    "L_plantarum", "family", "uncertain"
) == 435

assert state_count(
    "L_plantarum", "family", "nondetection"
) == 0

assert set(
    function[markers].stack().unique()
) <= {"unresolved", "not_evaluable"}

for _, r in states.iterrows():

    add(
        "Final evidence", r.scope,
        f"{r.evidence_type}_{r.state}",
        r.pairs, "marker-assembly pairs",
        path,
        f"scope={r.scope};"
        f"evidence_type={r.evidence_type};"
        f"state={r.state}",
        "Family support does not establish "
        "reaction specificity."
    )

save(
    family, "IJM_S_FINAL_FAMILY_MATRIX.tsv"
)

save(
    function, "IJM_S_FINAL_FUNCTION_MATRIX.tsv"
)

# -----------------------------------------
# D. Coexistence of divergent homologues
# -----------------------------------------

co = load(
    "P06_INTERPRETATION",
    "COEXISTENCE_STRONG_SPLITS.tsv"
)

assert len(co) == 21895

assert not co.duplicated([
    "group", "edge", "Genome_ID"
]).any()

focus = [
    ("dPGM", "dPGM.034", 411),
    ("Nox_like", "Nox_like.145", 409),
    ("Pox_PF02776", "Pox_PF02776.299", 404),
    ("Npr_like", "Npr_like.115", 399),
    ("ADH_zinc_MDR", "ADH_zinc_MDR.009", 8)
]

rows = []

for group, edge, expected in focus:

    d = co[
        co.group.eq(group)
        & co.edge.eq(edge)
    ]

    lp = d[d.species.eq(LP)]

    assert lp.Genome_ID.nunique() == expected

    for _, r in d.iterrows():

        a = set(r.A_loci.split(";"))
        b = set(r.B_loci.split(";"))

        assert a and b
        assert a.isdisjoint(b)

    rows.append({
        "group": group,
        "edge": edge,
        "all_coexisting_assemblies":
            d.Genome_ID.nunique(),
        "LP_coexisting_assemblies":
            lp.Genome_ID.nunique(),
        "LP_denominator": 411,
        "LP_coexistence_pct":
            100*lp.Genome_ID.nunique()/411
    })

co_summary = pd.DataFrame(rows)

path = save(
    co_summary, "IJM_FOCUS_COEXISTENCE.tsv"
)

for _, r in co_summary.iterrows():

    for metric in [
        "all_coexisting_assemblies",
        "LP_coexisting_assemblies",
        "LP_coexistence_pct"
    ]:

        add(
            "Phylogenetic coexistence",
            r.group,
            metric, r[metric],
            "%" if metric.endswith("pct")
            else "assemblies",
            path,
            f"edge={r.edge};column={metric}",
            "Opposite sides of an unrooted split "
            "do not establish duplication history."
        )

# -----------------------------------------
# E. Sequence-level functional residues
# -----------------------------------------

res = load(
    "P06_INTERPRETATION",
    "RESIDUE_COUNTS.tsv"
)

local = load(
    "P06_INTERPRETATION",
    "RESIDUE_LOCAL_QC.tsv"
)

assert len(res) == 9
assert len(local) == 376

path = save(
    res, "IJM_SEQUENCE_RESIDUE_COUNTS.tsv"
)

for _, r in res.iterrows():

    for metric in [
        "unique_AA", "loci",
        "assemblies", "LP_loci",
        "min_comparable_columns",
        "max_comparable_columns"
    ]:

        add(
            "Sequence residue conservation",
            r.group,
            metric, r[metric], "count",
            path,
            f"reference={r.reference};"
            f"position={r.position};"
            f"observed_AA={r.observed_AA};"
            f"column={metric}",
            "Residue conservation is not proof "
            "of catalytic activity; sequence and "
            "PDB author numbering may differ."
        )

# -----------------------------------------
# F. LDH publication overlap
# -----------------------------------------

path = tables / "IJM_LDH_DATA_OVERLAP_AUDIT.tsv"

ldh = pd.read_csv(path, sep="\t")

for _, r in ldh.iterrows():

    for metric in [
        "current_E3_loci",
        "exact_matching_JSCS_SA1",
        "exact_matching_ALT332",
        "outside_exact_JSCS_SA1"
    ]:

        add(
            "Publication overlap",
            r.marker_id,
            metric, int(r[metric]), "loci",
            path,
            f"marker_id={r.marker_id};"
            f"column={metric}",
            "Shared data must be disclosed; "
            "archived analyses are not new results."
        )

# -----------------------------------------
# G. Final register verification
# -----------------------------------------

df = pd.DataFrame(claims)

assert df.claim_id.is_unique
assert df.value.notna().all()

assert df.iloc[:782].claim_id.tolist() == (
    old.claim_id.tolist()
)

assert df.iloc[:782].value.tolist() == (
    old.value.tolist()
)

for filename, g in df.groupby("source_table"):

    assert g.source_sha256.nunique() == 1

    assert sha(tables / filename) == (
        g.source_sha256.iloc[0]
    )

target = out / (
    "IJM_SCIENTIFIC_CLAIM_EVIDENCE_v002.tsv"
)

df.to_csv(
    target, sep="\t", index=False
)

print("=== REFERENCE CALIBRATION ===")

for col in [
    "FAMILY_DETECTION_READINESS",
    "SPECIFIC_FUNCTION_READINESS"
]:
    print("\n", col)
    print(ready[col].value_counts())

print("\n=== FINAL EVIDENCE STATES ===")
print(states.to_string(index=False))

print("\n=== PHYLOGENETIC COEXISTENCE ===")
print(co_summary.round(4).to_string(index=False))

print("\n=== EXTENDED EVIDENCE REGISTER ===")
print(df.groupby("section").size().to_string())

print("\nOriginal records:", len(old))
print("Additional records:", len(df)-len(old))
print("Total records:", len(df))
print("Source tables:", df.source_table.nunique())

print("\nPASS: extended evidence register")
