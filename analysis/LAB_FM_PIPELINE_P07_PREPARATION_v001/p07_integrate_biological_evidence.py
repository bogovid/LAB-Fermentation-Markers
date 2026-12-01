from pathlib import Path
import pandas as pd

out = Path("P07_FINAL_SYNTHESIS")
local = Path("structures/local_comparison")
npr = Path("structures/Npr_cysteine_audit")

def read(path):
    return pd.read_csv(path, sep="\t")

def save(df, name):
    df.to_csv(
        out / name,
        sep="\t", index=False, na_rep="NA"
    )

# T05: Npr mechanistic annotation discordance

ann = read(npr / "NPR_ANNOTATION_AUDIT.tsv")
zero = ann[ann.cysteine_count.eq(0)].copy()
nonzero = ann[ann.cysteine_count.gt(0)].copy()

assert len(ann) == 951
assert len(zero) == 421
assert zero.sequence_id.nunique() == 61
assert ann.sequence_id.nunique() == 139
assert zero.length.eq(438).all()
assert zero.original_marker_call.eq(True).all()
assert zero.EC_number.eq("1.11.1.1").all()
assert zero["product"].eq("NADH peroxidase").all()
assert zero.detection.eq("gene_plus_EC").all()

both = set(zero.Genome_ID) & set(nonzero.Genome_ID)

assert zero.Genome_ID.nunique() == 420
assert len(both) == 420

lp = zero[
    zero.Species_current.eq(
        "Lactiplantibacillus plantarum"
    )
]

assert len(lp) == 397
assert lp.Genome_ID.nunique() == 396

summary = pd.DataFrame([
    ("Npr_unique_candidate_AA",
     ann.sequence_id.nunique()),

    ("Cysteine_free_unique_AA",
     zero.sequence_id.nunique()),

    ("Npr_family_supported_loci",
     len(ann)),

    ("Cysteine_free_loci",
     len(zero)),

    ("Assemblies_with_Cys_free",
     zero.Genome_ID.nunique()),

    ("Assemblies_with_both_types",
     len(both)),

    ("LP_Cys_free_loci",
     len(lp)),

    ("LP_assemblies_with_Cys_free",
     lp.Genome_ID.nunique()),

    ("LP_total_dataset_assemblies", 411),

    ("Cys_free_loci_annotated_NADH_peroxidase",
     int(zero["product"].eq(
         "NADH peroxidase").sum())),

    ("Cys_free_loci_EC_1.11.1.1",
     int(zero.EC_number.eq(
         "1.11.1.1").sum()))
], columns=["metric", "value"])

save(summary, "P07_T05_NPR_DISCORDANCE.tsv")

tax = zero.groupby("Species_current").agg(
    loci=("Protein_ID", "size"),
    assemblies=("Genome_ID", "nunique"),
    unique_AA=("sequence_id", "nunique")
).reset_index()

assert len(tax) == 4
assert tax.loci.sum() == 421

save(tax, "P07_S_NPR_TAXONOMIC_DISTRIBUTION.tsv")
save(zero, "P07_S_NPR_CYSTEINE_FREE_LOCI.tsv")

save(
    read(npr / "NPR_ANNOTATION_SUMMARY.tsv"),
    "P07_S_NPR_ANNOTATION_SUMMARY.tsv"
)

# T06: AdhE architecture

domains = read(
    local / "ADHE_PFAM_DOMAIN_BOUNDARIES.tsv"
)

assert len(domains) == 6
assert domains.candidate.nunique() == 2

cols = [
    "candidate", "model", "accession",
    "protein_length",
    "hmm_start", "hmm_end",
    "ali_start", "ali_end",
    "domain_bitscore", "model_coverage"
]

save(domains[cols], "P07_T06_ADHE_DOMAINS.tsv")

# T07: AdhE PAE

pae = read(local / "ADHE_PAE_SUMMARY.tsv")
pae_all = read(local / "ADHE_PAE_ALL_MODELS.tsv")
confidence = read(local / "ADHE_MODEL_CONFIDENCE.tsv")

assert len(pae) == 20
assert len(pae_all) == 100
assert len(confidence) == 10
assert pae.models.eq(5).all()

save(pae, "P07_T07_ADHE_PAE_SUMMARY.tsv")
save(pae_all, "P07_S_ADHE_PAE_ALL_MODELS.tsv")
save(confidence, "P07_S_ADHE_MODEL_CONFIDENCE.tsv")

# T08: Functional residue QC

qc = read(local / "P07_RESIDUE_NUMBERING_QC.tsv")

assert len(qc) == 23
assert qc.status.eq("PASS").sum() == 15
assert qc.status.eq(
    "NOT_IN_STRUCTURAL_PANEL"
).sum() == 8

save(qc, "P07_T08_RESIDUE_NUMBERING_QC.tsv")

save(
    read("P07_FUNCTIONAL_RESIDUES_QUALIFIED_v002.tsv"),
    "P07_S_FUNCTIONAL_RESIDUE_REGISTER.tsv"
)

save(
    read(local / "NPR_LOCAL_RESIDUE_MAPPING.tsv"),
    "P07_S_NPR_LOCAL_RESIDUE_MAPPING.tsv"
)

save(
    read(local / "DPGM_LOCAL_GEOMETRY.tsv"),
    "P07_S_DPGM_SIDECHAIN_GEOMETRY.tsv"
)

# T09: Interpretation and evidence boundaries

evidence = pd.DataFrame([
    (
        "Npr",
        "Cysteine-free homologous protein group",
        "421 loci; 61 distinct AA; all 438 aa",
        "Canonical cysteine-dependent mechanism "
        "incompatible with cysteine-free sequence",
        "Actual reaction and alternative mechanism "
        "remain unknown"
    ),
    (
        "dPGM",
        "Conserved histidine and local backbone",
        "Two representative homologues; "
        "local RMSD 0.2450-0.3825 A",
        "Supports conserved local structural "
        "requirements",
        "Does not establish equivalent activity "
        "or kinetic properties"
    ),
    (
        "Pox",
        "Four mapped functional residues retained",
        "Eight local comparisons",
        "Conserved residue identities and "
        "local backbone geometry",
        "Cofactor geometry and electron transfer "
        "not experimentally established"
    ),
    (
        "AdhE",
        "N-terminally shortened CDS product",
        "188 aa shorter; exact shared suffix",
        "Reduced ALDH Pfam coverage and increased "
        "relative orientation uncertainty",
        "Biological truncation, expression and "
        "functional loss not established"
    ),
    (
        "TPI",
        "Comparative conservation control",
        "Three catalytic residues retained",
        "Conserved catalytic-region backbone",
        "Not an experimental activity control"
    )
], columns=[
    "family",
    "observation",
    "evidence",
    "supported_interpretation",
    "limitations"
])

save(evidence, "P07_T09_EVIDENCE_LIMITATIONS.tsv")

print("=== NPR DISCORDANCE ===")
print(summary.to_string(index=False))

print("\n=== NPR TAXONOMIC DISTRIBUTION ===")
print(tax.to_string(index=False))

print("\n=== FINAL SYNTHESIS INVENTORY ===")

for path in sorted(out.glob("*.tsv")):
    df = read(path)
    print(path.name, "rows:", len(df))

print("\nPASS: biological evidence integration")
