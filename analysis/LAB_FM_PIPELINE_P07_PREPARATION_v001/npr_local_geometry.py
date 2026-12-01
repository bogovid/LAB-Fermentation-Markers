from pathlib import Path
from Bio.PDB import PDBParser, Superimposer
from Bio.SeqUtils import seq1
import numpy as np
import pandas as pd

parser = PDBParser(QUIET=True)

out = Path("structures/local_comparison")
out.mkdir(parents=True, exist_ok=True)

def load(path):
    s = parser.get_structure("Npr", str(path))
    return [r for r in s.get_residues() if "CA" in r]

def aa(r):
    return seq1(r.resname, custom_map={"OCS":"C"})

def dist(a, b, sup):
    rot, tran = sup.rotran
    return float(np.linalg.norm(a.coord @ rot + tran - b.coord))

ref = load("structures/PDB/chains/2NPX_A.pdb")

hits = [j for j,r in enumerate(ref) if r.id[1] == 42]
assert len(hits) == 1
center = hits[0]
assert aa(ref[center]) == "C"

rows = []
mapping_rows = []

for name, log_id in [
    ("NPR_A_C42", "04"),
    ("NPR_B_C42", "05"),
    ("NPR_B_UNRESOLVED42", "06")
]:

    log = Path(
        f"structures/global_comparison/logs/"
        f"P07_G{log_id}_TMalign.txt"
    ).read_text().splitlines()

    path = next(
        x.split(":",1)[1].strip().split(" (")[0]
        for x in log if x.startswith("Name of Chain_1:")
    )

    cand = load(path)

    k = next(i for i,x in enumerate(log)
             if "denotes residue pairs" in x)

    a1, marks, a2 = log[k+1:k+4]

    assert len(a1) == len(a2)
    assert a1.replace("-","") == "".join(map(aa,cand))
    assert a2.replace("-","") == "".join(map(aa,ref))

    mapping = {}
    i = j = 0

    for x,y in zip(a1,a2):
        if x != "-" and y != "-":
            mapping[j] = i
        if x != "-":
            i += 1
        if y != "-":
            j += 1

    gs = Superimposer()
    gs.set_atoms(
        [ref[q]["CA"] for q in mapping],
        [cand[mapping[q]]["CA"] for q in mapping]
    )

    cys_count = sum(aa(r) == "C" for r in cand)

    print("\n===", name, "===")
    print("Aligned pairs:", len(mapping))
    print("Total cysteines:", cys_count)

    for radius in [5, 10, 15]:

        requested = list(range(
            max(0,center-radius),
            min(len(ref),center+radius+1)
        ))

        window = [q for q in requested if q in mapping]

        fixed = [ref[q]["CA"] for q in window]
        moving = [cand[mapping[q]]["CA"] for q in window]

        row = {
            "candidate": name,
            "reference_site": 42,
            "window_radius": radius,
            "requested_CA": len(requested),
            "mapped_CA": len(window),
            "unmapped_CA": len(requested)-len(window),
            "cysteine_count": cys_count,
            "central_site_status":
                "mapped" if center in mapping else "gap"
        }

        if len(window) >= 3:

            ls = Superimposer()
            ls.set_atoms(fixed,moving)

            row.update({
                "global_fit_local_RMSD_A":
                    round(float(np.sqrt(np.mean([
                        dist(a,b,gs)**2
                        for a,b in zip(moving,fixed)
                    ]))),4),
                "local_fit_RMSD_A": round(ls.rms,4),
                "local_mean_pLDDT":
                    round(float(np.mean([
                        a.bfactor for a in moving
                    ])),3)
            })

            if center in mapping:
                cr = cand[mapping[center]]
                rr = ref[center]

                row.update({
                    "candidate_site": cr.id[1],
                    "candidate_AA": aa(cr),
                    "site_pLDDT": cr["CA"].bfactor,
                    "site_CA_distance_A":
                        round(dist(cr["CA"],rr["CA"],ls),4)
                })

                if aa(cr) == "C" and "SG" in cr and "SG" in rr:
                    row["SG_distance_A"] = round(
                        dist(cr["SG"],rr["SG"],ls),4
                    )

        rows.append(row)

        for q in requested:
            cr = cand[mapping[q]] if q in mapping else None

            mapping_rows.append({
                "candidate": name,
                "window_radius": radius,
                "reference_position": ref[q].id[1],
                "reference_AA": aa(ref[q]),
                "candidate_position":
                    cr.id[1] if cr is not None else "",
                "candidate_AA":
                    aa(cr) if cr is not None else "-",
                "status":
                    "mapped" if cr is not None else "gap"
            })

df = pd.DataFrame(rows)

df.to_csv(
    out / "NPR_LOCAL_GEOMETRY.tsv",
    sep="\t", index=False
)

pd.DataFrame(mapping_rows).to_csv(
    out / "NPR_LOCAL_RESIDUE_MAPPING.tsv",
    sep="\t", index=False
)

print("\n=== LOCAL GEOMETRY ===")
print(df.to_string(index=False))

print("\nSaved: NPR_LOCAL_GEOMETRY.tsv")
print("Saved: NPR_LOCAL_RESIDUE_MAPPING.tsv")
