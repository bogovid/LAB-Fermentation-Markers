from pathlib import Path
import json
import re
import numpy as np
import pandas as pd

base = Path("structures/ColabFold/extracted")
out = Path("structures/local_comparison")
out.mkdir(parents=True, exist_ok=True)

regions = {
    "PF00171_shared": (190,274),
    "PF00465": (463,640),
    "PF25137": (651,858),
    "shared_sequence": (189,867)
}

pairs = [
    ("PF00171_shared", "PF00171_shared"),
    ("PF00465", "PF00465"),
    ("PF25137", "PF25137"),
    ("PF00171_shared", "PF00465"),
    ("PF00465", "PF00171_shared"),
    ("PF00171_shared", "PF25137"),
    ("PF25137", "PF00171_shared"),
    ("PF00465", "PF25137"),
    ("PF25137", "PF00465"),
    ("shared_sequence", "shared_sequence")
]

rows = []
model_rows = []

for name, length, offset in [
    ("P07_ADHE_WCFS1", 867, 0),
    ("P07_ADHE_LABG0064", 679, 188)
]:

    files = sorted(
        base.rglob(name + "_scores_rank_*.json")
    )

    assert len(files) == 5

    ranks = []

    for path in files:

        rank = int(re.search(
            r"rank_(\d+)", path.name
        ).group(1))

        ranks.append(rank)

        d = json.loads(path.read_text())

        pae = np.asarray(d["pae"], dtype=float)
        plddt = np.asarray(d["plddt"], dtype=float)

        assert pae.shape == (length, length)
        assert plddt.shape == (length,)
        assert np.isfinite(pae).all()
        assert np.isfinite(plddt).all()
        assert (pae >= 0).all()
        assert ((plddt >= 0) & (plddt <= 100)).all()

        model_rows.append({
            "candidate": name,
            "rank": rank,
            "pTM": d["ptm"],
            "mean_pLDDT": plddt.mean(),
            "median_full_PAE": np.median(pae)
        })

        for region_a, region_b in pairs:

            a1,a2 = regions[region_a]
            b1,b2 = regions[region_b]

            a = np.arange(a1-1-offset, a2-offset)
            b = np.arange(b1-1-offset, b2-offset)

            assert a.min() >= 0
            assert b.min() >= 0
            assert a.max() < length
            assert b.max() < length

            block = pae[np.ix_(a,b)]

            # Exclude diagonal self-pairs.
            mask = a[:,None] != b[None,:]
            values = block[mask]

            rows.append({
                "candidate": name,
                "rank": rank,
                "region_a": region_a,
                "region_b": region_b,
                "residue_pairs": values.size,
                "mean_PAE": values.mean(),
                "median_PAE": np.median(values),
                "Q25_PAE": np.percentile(values,25),
                "Q75_PAE": np.percentile(values,75),
                "P90_PAE": np.percentile(values,90),
                "fraction_PAE_gt10":
                    np.mean(values > 10),
                "fraction_PAE_gt15":
                    np.mean(values > 15)
            })

    assert sorted(ranks) == [1,2,3,4,5]

df = pd.DataFrame(rows)
models = pd.DataFrame(model_rows)

assert len(df) == 100
assert len(models) == 10

summary = df.groupby(
    ["candidate","region_a","region_b"]
).agg(
    models=("rank","nunique"),
    median_of_model_medians=("median_PAE","median"),
    min_model_median=("median_PAE","min"),
    max_model_median=("median_PAE","max"),
    median_model_P90=("P90_PAE","median")
).reset_index()

df.to_csv(
    out / "ADHE_PAE_ALL_MODELS.tsv",
    sep="\t", index=False, float_format="%.4f"
)

models.to_csv(
    out / "ADHE_MODEL_CONFIDENCE.tsv",
    sep="\t", index=False, float_format="%.4f"
)

summary.to_csv(
    out / "ADHE_PAE_SUMMARY.tsv",
    sep="\t", index=False, float_format="%.4f"
)

print("=== MODEL CONFIDENCE ===")
print(models.round(3).to_string(index=False))

print("\n=== RANK 1 PAE ===")
print(df[df["rank"] == 1][[
    "candidate","region_a","region_b",
    "median_PAE","P90_PAE"
]].round(3).to_string(index=False))

print("\n=== FIVE-MODEL SUMMARY ===")
print(summary.round(3).to_string(index=False))

print("\nPASS: 10 models, 100 PAE block comparisons")
