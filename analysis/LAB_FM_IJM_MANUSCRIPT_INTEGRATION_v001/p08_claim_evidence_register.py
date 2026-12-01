from pathlib import Path
import hashlib
import pandas as pd

tables = Path("tables")
out = Path("manuscript_evidence")
out.mkdir(exist_ok=True)

claims = []

def load(name):
    return pd.read_csv(tables / name, sep="\t")

def digest(name):
    return hashlib.sha256(
        (tables / name).read_bytes()
    ).hexdigest()

def add(section, subject, metric, value,
        unit, source, selector, limitation):

    claims.append({
        "claim_id": f"C{len(claims)+1:03d}",
        "section": section,
        "subject": subject,
        "metric": metric,
        "value": value,
        "unit": unit,
        "source_table": source,
        "source_selector": selector,
        "source_sha256": digest(source),
        "limitation": limitation
    })

# ---------------------------------------
# Annotation evidence
# ---------------------------------------

source = "IJM_ANNOTATION_GLOBAL_TOTALS.tsv"

a = load(source).set_index("metric").value

for metric, value in a.items():

    add(
        "Annotation",
        "All28",
        metric,
        int(value),
        "marker-specific associations or pairs",
        source,
        f"metric={metric}",
        "Counts are marker-specific, not necessarily "
        "globally unique loci or assemblies."
    )

# ---------------------------------------
# All-marker inventory
# ---------------------------------------

source = "IJM_ALL28_MAIN_TABLE.tsv"
m = load(source)

assert len(m) == 28

for column in [
    "original_positive",
    "E3_supported",
    "uncertain",
    "nondetected",
    "E3_loci",
    "LP_supported"
]:

    add(
        "Family assessment",
        "All28",
        column,
        int(m[column].sum()),
        "marker-specific associations or pairs",
        source,
        f"sum({column})",
        "E3 supports family membership, not specific "
        "enzyme activity."
    )

# Per-marker numerical evidence

for _, r in m.iterrows():

    for column in [
        "original_positive",
        "E3_supported",
        "uncertain",
        "nondetected",
        "E3_loci",
        "E3_unique_AA",
        "LP_supported",
        "LP_unique_AA",
        "LP_multicopy",
        "LP_max_copies"
    ]:

        add(
            "Marker inventory",
            r.marker,
            column,
            int(r[column]),
            "count",
            source,
            f"marker_id={r.marker_id};column={column}",
            "Conditional on implemented family criteria "
            "and sampled genome assemblies."
        )

# ---------------------------------------
# AdhE annotation discordance
# ---------------------------------------

source = "IJM_ALL28_ANNOTATION_SYNTHESIS.tsv"

adhe = load(source)
adhe = adhe[adhe.marker.eq("adhE")]

assert len(adhe) == 1

for metric in [
    "original_positive",
    "original_loci",
    "gene_only_loci",
    "EC_only_loci",
    "gene_plus_EC_loci",
    "disjoint_positive_assemblies",
    "original_E3_loci"
]:

    add(
        "Annotation",
        "AdhE",
        metric,
        int(adhe.iloc[0][metric]),
        "count",
        source,
        f"marker=adhE;column={metric}",
        "Binary detection agreement does not establish "
        "locus-level agreement."
    )

# ---------------------------------------
# Genomic validation
# ---------------------------------------

source = "IJM_GENOMIC_VALIDATION_SUMMARY.tsv"
g = load(source)

for metric in [
    "targets",
    "genomic_HSP",
    "genomic_E3_HSP",
    "genomic_E4_HSP",
    "genomic_E5_HSP"
]:

    add(
        "Genomic validation",
        "Targeted search",
        metric,
        int(g[metric].sum()),
        "count",
        source,
        f"sum({metric})",
        "Targeted genomic search, not exhaustive "
        "translation of every genome for all markers."
    )

# ---------------------------------------
# Phylogenetic evidence
# ---------------------------------------

source = "IJM_PHYLOGENETIC_TREE_SUMMARY.tsv"
t = load(source)

for status, group in t.groupby("status"):

    add(
        "Phylogeny",
        "Protein groups",
        status,
        len(group),
        "groups",
        source,
        f"status={status}",
        "Tree reconstruction depends on available "
        "alignment information."
    )

source = "IJM_SELECTED_PHYLOGENETIC_SPLITS.tsv"
s = load(source)

for _, r in s.iterrows():

    for metric in [
        "SH_aLRT",
        "UFBoot",
        "unique_AA",
        "loci",
        "LP_loci",
        "LP_assemblies"
    ]:

        add(
            "Phylogeny",
            r.group,
            metric,
            r[metric],
            "%" if metric in [
                "SH_aLRT", "UFBoot"
            ] else "count",
            source,
            f"side={r.side};column={metric}",
            "Unrooted split; no inference of duplication "
            "direction or confirmed orthology."
        )

# ---------------------------------------
# Structural model confidence
# ---------------------------------------

source = "IJM_STRUCTURAL_MODEL_CONFIDENCE.tsv"
models = load(source)

for _, r in models.iterrows():

    for metric in [
        "length", "mean_pLDDT",
        "pTM", "median_PAE"
    ]:

        if pd.isna(r[metric]):
            continue

        add(
            "Structural models",
            r.candidate_id,
            metric,
            r[metric],
            "angstrom" if metric == "median_PAE"
            else "residues" if metric == "length"
            else "score",
            source,
            f"candidate_id={r.candidate_id};"
            f"column={metric}",
            "Predicted structure confidence is not "
            "experimental functional validation."
        )

# ---------------------------------------
# Global structural comparisons
# ---------------------------------------

source = "IJM_GLOBAL_STRUCTURAL_COMPARISON.tsv"
global_df = load(source)

for _, r in global_df.iterrows():

    for metric in [
        "aligned_CA",
        "RMSD_A",
        "sequence_identity_pct",
        "TM_normalized_a",
        "TM_normalized_b"
    ]:

        add(
            "Global structure",
            r.family,
            metric,
            r[metric],
            "angstrom" if metric == "RMSD_A"
            else "%" if metric == "sequence_identity_pct"
            else "residue pairs" if metric == "aligned_CA"
            else "score",
            source,
            f"pair_id={r.pair_id};column={metric}",
            "Global fold similarity does not establish "
            "reaction specificity."
        )

# ---------------------------------------
# Local structural comparisons
# ---------------------------------------

source = "IJM_LOCAL_STRUCTURAL_COMPARISON.tsv"
local = load(source)

for _, r in local.iterrows():

    for metric in [
        "mapped_CA",
        "requested_CA",
        "local_fit_RMSD_A",
        "global_fit_local_RMSD_A"
    ]:

        add(
            "Local structure",
            r.family,
            metric,
            r[metric],
            "angstrom" if "RMSD" in metric
            else "residue pairs",
            source,
            f"candidate={r.candidate};"
            f"pdb_author_residue={r.pdb_author_residue};"
            f"column={metric}",
            "RMSD must be interpreted together "
            "with alignment coverage."
        )

# ---------------------------------------
# Npr mechanistic discordance
# ---------------------------------------

source = "IJM_S_T05_NPR_DISCORDANCE.tsv"
npr = load(source)

for _, r in npr.iterrows():

    add(
        "Mechanistic assessment",
        "Npr",
        r.metric,
        int(r.value),
        "count",
        source,
        f"metric={r.metric}",
        "Cysteine-free sequence is incompatible "
        "with the reference cysteine-dependent mechanism; "
        "actual biochemical reaction remains unresolved."
    )

# ---------------------------------------
# AdhE domain evidence and PAE
# ---------------------------------------

source = "IJM_S_T06_ADHE_DOMAINS.tsv"
domains = load(source)

for _, r in domains.iterrows():

    for metric in [
        "ali_start",
        "ali_end",
        "domain_bitscore",
        "model_coverage"
    ]:

        add(
            "Domain evidence",
            r.candidate,
            metric,
            r[metric],
            "fraction" if metric == "model_coverage"
            else "score" if metric == "domain_bitscore"
            else "residue coordinate",
            source,
            f"candidate={r.candidate};"
            f"accession={r.accession};"
            f"column={metric}",
            "Pfam alignment boundaries are not necessarily "
            "complete structural domain boundaries."
        )

source = "IJM_S_T07_ADHE_PAE_SUMMARY.tsv"
pae = load(source)

for _, r in pae.iterrows():

    for metric in [
        "median_of_model_medians",
        "min_model_median",
        "max_model_median",
        "median_model_P90"
    ]:

        add(
            "Predicted structural uncertainty",
            r.candidate,
            metric,
            r[metric],
            "angstrom",
            source,
            f"candidate={r.candidate};"
            f"region_a={r.region_a};"
            f"region_b={r.region_b};"
            f"column={metric}",
            "Five predictions are not independent "
            "biological replicates; PAE is not dynamics."
        )

# ---------------------------------------
# Final register QC
# ---------------------------------------

df = pd.DataFrame(claims)

assert df.claim_id.is_unique
assert df.value.notna().all()
assert df.source_table.notna().all()
assert df.source_selector.notna().all()
assert df.limitation.str.len().gt(0).all()

for name, group in df.groupby("source_table"):

    assert group.source_sha256.nunique() == 1
    assert group.source_sha256.iloc[0] == digest(name)

df.to_csv(
    out / "IJM_SCIENTIFIC_CLAIM_EVIDENCE.tsv",
    sep="\t", index=False
)

print("=== CLAIM-EVIDENCE REGISTER ===")

print(df.groupby("section").size().to_string())

print("\nTotal evidence records:", len(df))
print("Source tables:", df.source_table.nunique())
print("Missing numerical values:", df.value.isna().sum())
print("Unique record IDs:", df.claim_id.nunique())

print("\n=== EXAMPLE RECORDS ===")

print(df[[
    "claim_id", "subject", "metric",
    "value", "unit"
]].head(20).to_string(index=False))

print("\nPASS: numerical evidence register")
