import os
from pathlib import Path
import pandas as pd

src = Path(os.environ["ANALYSIS_ROOT"]) / "LAB_FM_PIPELINE_P06_v001/results/families/Npr_like"
out = Path("structures/Npr_cysteine_audit")

inv = pd.read_csv(out / "NPR_CYSTEINE_INVENTORY.tsv", sep="\t")
loci = pd.read_csv(src / "locus_map.tsv", sep="\t")
res = pd.read_csv(src / "residue_mapping.tsv", sep="\t")
refs = pd.read_csv(src / "reference_map.tsv", sep="\t")

# Candidate sequences linked to genomic loci
candidates = inv[
    inv.sequence_id.isin(loci.tip)
].copy()

assert len(candidates) == 139, len(candidates)

zero = candidates[candidates.cysteine_free]
zero_ids = set(zero.sequence_id)

mapped = loci.merge(
    candidates,
    left_on="tip",
    right_on="sequence_id",
    how="inner",
    validate="many_to_one"
)

z = mapped[mapped.cysteine_free].copy()
nz = mapped[~mapped.cysteine_free].copy()

both = set(z.Genome_ID) & set(nz.Genome_ID)

lp = mapped[
    mapped.Species_current == "Lactiplantibacillus plantarum"
]

lp_z = lp[lp.cysteine_free]
lp_nz = lp[~lp.cysteine_free]
lp_both = set(lp_z.Genome_ID) & set(lp_nz.Genome_ID)

print("CANDIDATE-ONLY RESULTS")
print("Candidate sequences:", len(candidates))
print("Cysteine-free sequences:", len(zero))
print("Cysteine-free percentage:",
      round(100*len(zero)/len(candidates), 2))

print("\nLOCUS DISTRIBUTION")
print("Total mapped loci:", len(mapped))
print("Cysteine-free loci:", len(z))
print("Cysteine-containing loci:", len(nz))
print("Assemblies with cysteine-free loci:",
      z.Genome_ID.nunique())
print("Assemblies with both types:", len(both))

print("\nL. PLANTARUM")
print("Cysteine-free loci:", len(lp_z))
print("Assemblies with cysteine-free loci:",
      lp_z.Genome_ID.nunique())
print("Assemblies with both types:", len(lp_both))

print("\nC42 MAPPING")

r42 = res[
    pd.to_numeric(
        res.reference_position, errors="coerce"
    ) == 42
].copy()

r42 = r42.merge(
    candidates,
    left_on="tip",
    right_on="sequence_id",
    how="inner"
)

print(pd.crosstab(
    r42.cysteine_free,
    r42.observed_AA,
    dropna=False
).to_string())

print("\nLENGTH DISTRIBUTION")
print(zero.length.value_counts().sort_index())

tax = z.groupby("Species_current").agg(
    loci=("Protein_ID", "size"),
    assemblies=("Genome_ID", "nunique"),
    unique_AA=("sequence_id", "nunique")
).reset_index()

print("\nTAXONOMIC DISTRIBUTION")
print(tax.to_string(index=False))

mapped.to_csv(
    out / "NPR_CYSTEINE_LOCUS_MAP.tsv",
    sep="\t", index=False
)

tax.to_csv(
    out / "NPR_CYSTEINE_FREE_TAXA.tsv",
    sep="\t", index=False
)

r42.to_csv(
    out / "NPR_C42_CYSTEINE_CONCORDANCE.tsv",
    sep="\t", index=False
)

print("\nPASS: synthesis completed")
