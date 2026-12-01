from pathlib import Path
from Bio.PDB import PDBParser, Superimposer
from Bio.SeqUtils import seq1
import numpy as np
import pandas as pd

parser = PDBParser(QUIET=True)

out = Path("structures/local_comparison")
out.mkdir(exist_ok=True)

inputs = {
    "dPGM_A": (
        "structures/AFDB/AF-Q88YY8-F1-model_v6.pdb", 9
    ),
    "dPGM_B": (
        "structures/AFDB/AF-Q88T35-F1-model_v6.pdb", 9
    ),
    "1E58": (
        "structures/PDB/chains/1E58_A.pdb", 10
    )
}

data = {}

for name, (path, pos) in inputs.items():
    s = parser.get_structure(name, path)
    residues = {
        r.id[1]: r for r in s.get_residues()
        if "CA" in r
    }

    site = residues[pos]
    assert site.resname in ("HIS", "NEP")

    window = [residues[i]
              for i in range(pos-5, pos+6)]

    seq = "".join(
        seq1(r.resname, custom_map={"NEP": "H"})
        for r in window
    )

    print("\n", name)
    print("Catalytic site:", site.resname, pos)
    print("Local sequence:", seq)

    if name != "1E58":
        print("His pLDDT:", site["CA"].bfactor)
        print("Local mean pLDDT:",
              round(np.mean([
                  r["CA"].bfactor for r in window
              ]), 2))

    data[name] = {
        "site": site,
        "window": window
    }

rows = []

for a, b in [
    ("dPGM_A", "dPGM_B"),
    ("dPGM_A", "1E58"),
    ("dPGM_B", "1E58")
]:
    fixed = [r["CA"] for r in data[b]["window"]]
    moving = [r["CA"] for r in data[a]["window"]]

    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    rot, tran = sup.rotran

    ra = data[a]["site"]
    rb = data[b]["site"]

    result = {
        "candidate_a": a,
        "candidate_b": b,
        "local_CA_count": len(fixed),
        "local_CA_RMSD_A": round(sup.rms, 4)
    }

    for atom in ["CA", "CB", "CG", "ND1", "NE2"]:
        if atom in ra and atom in rb:
            x = ra[atom].coord @ rot + tran
            y = rb[atom].coord
            result[atom + "_distance_A"] = round(
                float(np.linalg.norm(x-y)), 4
            )

    rows.append(result)

df = pd.DataFrame(rows)
df.to_csv(
    out / "DPGM_LOCAL_GEOMETRY.tsv",
    sep="\t", index=False
)

print("\nLOCAL GEOMETRY")
print(df.to_string(index=False))
print("\nSaved: DPGM_LOCAL_GEOMETRY.tsv")
