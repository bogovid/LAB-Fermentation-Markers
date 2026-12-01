from pathlib import Path
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
import numpy as np
import pandas as pd
import json
import re
import hashlib

root = Path.cwd()
source = root / "structures/ColabFold/extracted"
out = root / "structures/ColabFold"

candidates = [
    "P07_NPR_A_C42",
    "P07_NPR_B_C42",
    "P07_NPR_B_UNRESOLVED42",
    "P07_POX_A",
    "P07_ADHE_WCFS1",
    "P07_ADHE_LABG0064"
]

parser = PDBParser(QUIET=True)
rows = []

for candidate in candidates:
    fasta = root / "P07_INDIVIDUAL_FASTA" / f"{candidate}.faa"
    expected = str(SeqIO.read(fasta, "fasta").seq)

    models = sorted(source.rglob(f"{candidate}*.pdb"))
    assert len(models) == 5, (candidate, len(models))

    for pdb in models:
        rank = int(re.search(r"rank_(\d+)", pdb.name).group(1))
        structure = parser.get_structure(candidate, str(pdb))

        residues = [
            r for r in structure.get_residues()
            if r.id[0] == " " and "CA" in r
        ]

        observed = "".join(seq1(r.resname) for r in residues)
        scores = np.array([r["CA"].bfactor for r in residues])

        json_name = pdb.name.replace(
            "_unrelaxed_", "_scores_"
        ).replace(".pdb", ".json")

        json_path = pdb.with_name(json_name)
        assert json_path.exists(), json_path

        data = json.loads(json_path.read_text())
        pae = np.array(data["pae"])
        json_plddt = np.array(data["plddt"])

        exact = observed == expected
        dimensions_ok = pae.shape == (len(expected), len(expected))
        plddt_agreement = (
            scores.shape == json_plddt.shape
            and np.allclose(scores, json_plddt, atol=0.1, rtol=0)
        )

        qc = exact and dimensions_ok and plddt_agreement

        rows.append({
            "candidate": candidate,
            "rank": rank,
            "expected_aa": len(expected),
            "observed_aa": len(observed),
            "exact_sequence": exact,
            "mean_pLDDT": round(scores.mean(), 2),
            "median_pLDDT": round(np.median(scores), 2),
            "pLDDT_ge90_pct": round(100*np.mean(scores >= 90), 2),
            "pLDDT_70_90_pct": round(100*np.mean(
                (scores >= 70) & (scores < 90)), 2),
            "pLDDT_50_70_pct": round(100*np.mean(
                (scores >= 50) & (scores < 70)), 2),
            "pLDDT_lt50_pct": round(100*np.mean(scores < 50), 2),
            "pTM": data.get("ptm"),
            "median_PAE": round(np.median(pae), 2),
            "mean_PAE": round(pae.mean(), 2),
            "PAE_dimensions_OK": dimensions_ok,
            "pLDDT_agreement": plddt_agreement,
            "QC": "PASS" if qc else "HOLD",
            "PDB_SHA256": hashlib.sha256(pdb.read_bytes()).hexdigest(),
            "PDB_path": str(pdb.relative_to(root))
        })

df = pd.DataFrame(rows)

assert len(df) == 30
assert not df.duplicated(["candidate", "rank"]).any()

df.to_csv(out / "COLABFOLD_ALL_MODELS_QC.tsv",
          sep="\t", index=False)

best = df[df["rank"] == 1]

best.to_csv(out / "COLABFOLD_RANK1_QC.tsv",
            sep="\t", index=False)

columns = [
    "candidate", "observed_aa", "exact_sequence",
    "mean_pLDDT", "pTM", "median_PAE", "QC"
]

print("\nRANK 001 MODELS\n")
print(best[columns].to_string(index=False))

print("\nALL MODELS QC")
print(df["QC"].value_counts().to_string())

print("\nSaved:")
print("COLABFOLD_ALL_MODELS_QC.tsv")
print("COLABFOLD_RANK1_QC.tsv")
