from pathlib import Path
from Bio.PDB import PDBParser, Superimposer
from Bio.SeqUtils import seq1
import numpy as np
import pandas as pd

parser = PDBParser(QUIET=True)
out = Path("structures/local_comparison")
out.mkdir(parents=True, exist_ok=True)

sites = {10:"H"}

def load_residues(path):
    s = parser.get_structure("protein", str(path))
    return [r for r in s.get_residues() if "CA" in r]

def aa(r):
    return seq1(r.resname, custom_map={"NEP":"H"})

def distance(a, b, sup):
    rot, tran = sup.rotran
    return float(np.linalg.norm(a.coord @ rot + tran - b.coord))

rows = []

for name, log_id in [("dPGM_A", "08"), ("dPGM_B", "09")]:

    log = Path(
        f"structures/global_comparison/logs/"
        f"P07_G{log_id}_TMalign.txt"
    ).read_text().splitlines()

    p1 = next(
        x.split(":", 1)[1].strip().split(" (")[0]
        for x in log if x.startswith("Name of Chain_1:")
    )

    p2 = "structures/PDB/chains/1E58_A.pdb"

    cand = load_residues(p1)
    ref = load_residues(p2)

    k = next(i for i,x in enumerate(log)
             if "denotes residue pairs" in x)

    aln1, marks, aln2 = log[k+1:k+4]

    assert len(aln1) == len(aln2)
    assert aln1.replace("-", "") == "".join(map(aa,cand))
    assert aln2.replace("-", "") == "".join(map(aa,ref))

    mapping = {}
    i = j = 0

    for x,y in zip(aln1,aln2):
        if x != "-" and y != "-":
            mapping[j] = i
        if x != "-":
            i += 1
        if y != "-":
            j += 1

    global_sup = Superimposer()
    global_sup.set_atoms(
        [ref[j]["CA"] for j in mapping],
        [cand[mapping[j]]["CA"] for j in mapping]
    )

    print("\n===", name, "===")
    print("Aligned CA pairs:", len(mapping))

    for pos, expected in sites.items():

        hits = [j for j,r in enumerate(ref)
                if r.id[1] == pos]

        assert len(hits) == 1
        j = hits[0]

        assert aa(ref[j]) == expected, (
            pos, expected, aa(ref[j])
        )

        row = {
            "candidate": name,
            "reference_position": pos,
            "reference_AA": expected
        }

        if j not in mapping:
            row["status"] = "unaligned"
            rows.append(row)
            continue

        cr = cand[mapping[j]]
        rr = ref[j]

        window = [
            q for q in range(
                max(0,j-5), min(len(ref),j+6)
            ) if q in mapping
        ]

        fixed = [ref[q]["CA"] for q in window]
        moving = [cand[mapping[q]]["CA"] for q in window]

        local_sup = Superimposer()
        local_sup.set_atoms(fixed,moving)

        global_local_rmsd = np.sqrt(np.mean([
            distance(a,b,global_sup)**2
            for a,b in zip(moving,fixed)
        ]))

        row.update({
            "status": "mapped",
            "candidate_position": cr.id[1],
            "candidate_AA": aa(cr),
            "identical_AA": aa(cr) == expected,
            "site_pLDDT": cr["CA"].bfactor,
            "local_mean_pLDDT": round(np.mean([
                a.bfactor for a in moving
            ]),3),
            "local_CA_count": len(window),
            "global_fit_local_RMSD_A":
                round(global_local_rmsd,4),
            "local_fit_RMSD_A":
                round(local_sup.rms,4),
            "site_CA_distance_A":
                round(distance(cr["CA"],rr["CA"],local_sup),4)
        })

        rows.append(row)

df = pd.DataFrame(rows)

df.to_csv(
    out / "DPGM_LOCAL_GEOMETRY_STANDARDIZED.tsv",
    sep="\t", index=False
)

print("\n=== LOCAL GEOMETRY ===")
print(df.to_string(index=False))
print("\nSaved: DPGM_LOCAL_GEOMETRY_STANDARDIZED.tsv")
