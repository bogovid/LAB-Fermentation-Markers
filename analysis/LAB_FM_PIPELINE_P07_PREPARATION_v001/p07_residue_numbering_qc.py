from pathlib import Path
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
import pandas as pd

out = Path("structures/local_comparison")

df = pd.read_csv(
    "P07_FUNCTIONAL_RESIDUES_QUALIFIED.tsv",
    sep="\t", keep_default_na=False
)

assert len(df) == 20

parser = PDBParser(QUIET=True)

corrections = {11:13, 95:97, 167:169}

df["original_pdb_author_residue"] = (
    df["pdb_author_residue"]
)

mask = df["group"].eq("TPI")
assert mask.sum() == 3

df.loc[mask, "pdb_author_residue"] = (
    df.loc[mask, "reference_coordinate"]
    .astype(int).map(corrections)
)

rows = []

for _, row in df.iterrows():

    pdb = row["pdb"]

    for chain in row["chain"].split(";"):

        path = Path(
            f"structures/PDB/chains/{pdb}_{chain}.pdb"
        )

        result = {
            "group": row["group"],
            "pdb": pdb,
            "chain": chain,
            "reference_coordinate":
                row["reference_coordinate"],
            "pdb_author_residue":
                row["pdb_author_residue"],
            "expected_AA": row["AA"],
            "observed_AA": "",
            "coordinate_index": "",
            "PDB_resname": "",
            "status": ""
        }

        if not path.exists():
            result["status"] = (
                "NOT_IN_STRUCTURAL_PANEL"
            )
            rows.append(result)
            continue

        s = parser.get_structure(pdb, str(path))

        residues = [
            r for r in s.get_residues()
            if "CA" in r
        ]

        hits = [
            (i,r) for i,r in enumerate(residues,1)
            if r.id[1] ==
               int(row["pdb_author_residue"])
        ]

        assert len(hits) == 1, result

        i,r = hits[0]

        observed = seq1(
            r.resname,
            custom_map={"OCS":"C","NEP":"H"}
        )

        result.update({
            "observed_AA": observed,
            "coordinate_index": i,
            "PDB_resname": r.resname,
            "status": (
                "PASS" if observed == row["AA"]
                else "HOLD"
            )
        })

        rows.append(result)

qc = pd.DataFrame(rows)

df.to_csv(
    "P07_FUNCTIONAL_RESIDUES_QUALIFIED_v002.tsv",
    sep="\t", index=False
)

qc.to_csv(
    out / "P07_RESIDUE_NUMBERING_QC.tsv",
    sep="\t", index=False
)

print(qc.to_string(index=False))

print("\n=== QC SUMMARY ===")
print(qc.status.value_counts().to_string())

assert not qc.status.eq("HOLD").any()

print("\nPASS: residue numbering QC")
