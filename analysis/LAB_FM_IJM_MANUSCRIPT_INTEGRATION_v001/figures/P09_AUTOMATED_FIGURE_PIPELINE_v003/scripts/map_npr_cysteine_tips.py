from pathlib import Path
import hashlib
import pandas as pd

from Bio import SeqIO, Phylo

HOME = Path.home()

P06 = HOME / "LAB_FM_PIPELINE_P06_v001"

INTERP = (
    HOME / "LAB_FM_PIPELINE_P06_INTERPRETATION_v001"
)

FAMILY = P06 / "results/families/Npr_like"

OUT = Path(
    "figures/P09_AUTOMATED_FIGURE_PIPELINE_v003/data"
)

OUT.mkdir(parents=True, exist_ok=True)

sources = [
    FAMILY / "all_review.faa",
    FAMILY / "p06_ml.treefile",
    INTERP / "AA_TIP_MAP.tsv",
    INTERP / "TREE_LOCUS_MAP.tsv",
    INTERP / "TREE_SPLIT_MEMBERSHIP.tsv"
]

# Full amino acid sequences

seqs = {
    r.id: str(r.seq).upper()
    for r in SeqIO.parse(sources[0], "fasta")
}

tree = Phylo.read(sources[1], "newick")

tips = {
    t.name for t in tree.get_terminals()
}

assert len(tips) == 140

# Full sequence to ML tip mapping

aa = pd.read_csv(sources[2], sep="\t")

aa = aa[
    aa.group.eq("Npr_like")
].copy()

loci = pd.read_csv(sources[3], sep="\t")

loci = loci[
    loci.group.eq("Npr_like")
].copy()

membership = pd.read_csv(
    sources[4], sep="\t"
)

side_a = set(
    membership.loc[
        membership.side.eq("Npr_like.115A"),
        "tree_tip"
    ]
)

side_b = set(
    membership.loc[
        membership.side.eq("Npr_like.115B"),
        "tree_tip"
    ]
)

assert side_a.isdisjoint(side_b)
assert side_a | side_b == tips

# Restrict to actual genomic candidate sequences,
# excluding reference-only records.

candidate_ids = set(
    "S" + loci.Protein_SHA256.astype(str)
)

rows = []

for full_id in sorted(candidate_ids):

    assert full_id in seqs, full_id

    seq = seqs[full_id]

    digest = hashlib.sha256(
        seq.encode()
    ).hexdigest()

    assert full_id == "S" + digest

    hit = aa[
        aa.full_AA_tip.eq(full_id)
    ]

    assert len(hit) == 1, full_id

    r = hit.iloc[0]

    ml_tip = str(r.ML_tip)

    loc = loci[
        loci.Protein_SHA256.eq(digest)
    ]

    rows.append({
        "full_AA_tip": full_id,
        "ML_tip": ml_tip,
        "length": len(seq),
        "cysteine_count": seq.count("C"),
        "cysteine_free": seq.count("C") == 0,
        "loci": loc.Protein_ID.nunique(),
        "assemblies": loc.Genome_ID.nunique(),
        "in_ML_tree": ml_tip in tips,
        "split_side": (
            "A" if ml_tip in side_a
            else "B" if ml_tip in side_b
            else "not_in_tree"
        )
    })

df = pd.DataFrame(rows)

cf = df[df.cysteine_free]

assert len(df) == 139
assert len(cf) == 61
assert cf.length.eq(438).all()
assert cf.loci.sum() == 421

print("=== CYSTEINE-FREE SEQUENCE MAPPING ===")

print("Candidate AA sequences:", len(df))
print("Cysteine-free AA sequences:", len(cf))
print("Cysteine-free loci:", cf.loci.sum())

print("\nSplit membership:")
print(cf.split_side.value_counts())

assert cf.in_ML_tree.all()
assert cf.split_side.eq("B").all()

# Check whether any ML tip represents a mixture
# of cysteine-free and cysteine-containing
# full-length genomic candidate sequences.

tip_rows = []

for tip in sorted(tips):

    g = df[df.ML_tip.eq(tip)]

    n_free = int(g.cysteine_free.sum())

    n_present = len(g) - n_free

    if n_free and n_present:
        state = "mixed"

    elif n_free:
        state = "cysteine_free"

    elif n_present:
        state = "cysteine_present"

    else:
        state = "reference_only"

    tip_rows.append({
        "ML_tip": tip,
        "state": state,
        "cysteine_free_AA": n_free,
        "cysteine_present_AA": n_present,
        "candidate_loci": int(g.loci.sum()),
        "split_side": "A" if tip in side_a else "B"
    })

tip_summary = pd.DataFrame(tip_rows)

df.to_csv(
    OUT / "NPR_FULL_AA_CYSTEINE_MAPPING.tsv",
    sep="\t", index=False
)

tip_summary.to_csv(
    OUT / "NPR_ML_TIP_CYSTEINE_STATES.tsv",
    sep="\t", index=False
)

pd.DataFrame([
    {
        "path": str(p),
        "sha256": hashlib.sha256(
            p.read_bytes()
        ).hexdigest()
    }
    for p in sources
]).to_csv(
    OUT / "NPR_CYSTEINE_MAPPING_SOURCES.tsv",
    sep="\t", index=False
)

print("\n=== ML TIP CLASSIFICATION ===")

print(pd.crosstab(
    tip_summary.split_side,
    tip_summary.state
))

print("\nPASS: Npr cysteine-to-tree mapping")
