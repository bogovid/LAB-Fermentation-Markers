from pathlib import Path
import hashlib
import pandas as pd
import math

tables = Path("tables")
out = Path("manuscript_evidence")

master = pd.read_csv(
    tables / "IJM_ALL28_MASTER_TABLE.tsv",
    sep="\t"
)

ann = pd.read_csv(
    tables / "IJM_ALL28_ANNOTATION_SYNTHESIS.tsv",
    sep="\t"
)

states = pd.read_csv(
    tables / "IJM_FINAL_EVIDENCE_STATES.tsv",
    sep="\t"
)

domains = pd.read_csv(
    tables / "IJM_S_T06_ADHE_DOMAINS.tsv",
    sep="\t"
)

records = []

def check(metric, expected, observed, path, selector):

    assert math.isclose(
        float(expected),
        float(observed),
        rel_tol=0,
        abs_tol=0.00001
    ), (metric, expected, observed)

    records.append({
        "metric": metric,
        "expected": expected,
        "observed": observed,
        "source": str(path),
        "selector": selector,
        "source_sha256": hashlib.sha256(
            path.read_bytes()
        ).hexdigest(),
        "status": "PASS"
    })

check(
    "Original marker-AA memberships",
    4322,
    master.original_unique_sequences.sum(),
    tables / "IJM_ALL28_MASTER_TABLE.tsv",
    "sum(original_unique_sequences)"
)

check(
    "AdhE original loci without target support",
    998,
    ann.loc[
        ann.marker.eq("adhE"),
        "original_without_support_loci"
    ].sum(),
    tables / "IJM_ALL28_ANNOTATION_SYNTHESIS.tsv",
    "marker=adhE"
)

for marker, expected in [
    ("ldh", 1450),
    ("glk", 562),
    ("adh", 478)
]:

    check(
        f"Additional E3 associations: {marker}",
        expected,
        ann.loc[
            ann.marker.eq(marker),
            "additional_E3_loci"
        ].sum(),
        tables / "IJM_ALL28_ANNOTATION_SYNTHESIS.tsv",
        f"marker={marker}"
    )

check(
    "Total marker-assembly combinations",
    14196,
    states.loc[
        states.scope.eq("all")
        & states.evidence_type.eq("family"),
        "pairs"
    ].sum(),
    tables / "IJM_FINAL_EVIDENCE_STATES.tsv",
    "scope=all;evidence_type=family;sum(pairs)"
)

check(
    "L. plantarum supported Pox loci",
    2027,
    master.loc[
        master.gene_symbol.eq("pox"),
        "diversity_lp_loci"
    ].sum(),
    tables / "IJM_ALL28_MASTER_TABLE.tsv",
    "gene_symbol=pox;diversity_lp_loci"
)

cf = (
    Path.home()
    / "LAB_FM_PIPELINE_P07_PREPARATION_v001"
    / "P07_FINAL_SYNTHESIS"
    / "P07_S_COLABFOLD_ALL_MODELS.tsv"
)

cf_df = pd.read_csv(cf, sep="\t")

check(
    "New ColabFold models",
    30,
    len(cf_df),
    cf,
    "nrows"
)

for candidate, expected in [
    ("P07_ADHE_WCFS1", 57.05),
    ("P07_ADHE_LABG0064", 19.31)
]:

    hit = domains[
        domains.candidate.eq(candidate)
        & domains.accession.str.startswith("PF00171")
    ]

    assert len(hit) == 1

    check(
        f"PF00171 coverage percent: {candidate}",
        expected,
        100 * hit.model_coverage.iloc[0],
        tables / "IJM_S_T06_ADHE_DOMAINS.tsv",
        f"candidate={candidate};PF00171;coverage*100"
    )

df = pd.DataFrame(records)

df.to_csv(
    out / "IJM_RESULTS_DIRECT_NUMERIC_QC.tsv",
    sep="\t", index=False
)

print("=== DIRECT NUMERIC VERIFICATION ===")

print(df[[
    "metric", "expected",
    "observed", "status"
]].to_string(index=False))

print("\nVerified records:", len(df))

print("\nPASS: direct numerical verification")
