from pathlib import Path
import hashlib
import json
import re

import numpy as np
import pandas as pd

from Bio.PDB import (
    PDBParser, MMCIFParser,
    PDBIO, Select, Superimposer
)

from Bio.SeqUtils import seq1

ROOT = Path.cwd()

P07 = (
    Path.home()
    / "LAB_FM_PIPELINE_P07_PREPARATION_v001"
)

OUT = (
    ROOT / "figures"
    / "P09_AUTOMATED_FIGURE_PIPELINE_v002b"
    / "overlays"
)

OUT.mkdir(parents=True, exist_ok=True)

models = pd.read_csv(
    ROOT / "tables/IJM_STRUCTURAL_MODEL_CONFIDENCE.tsv",
    sep="\t"
)

parser = PDBParser(QUIET=True)

records = []

def sha(path):

    return hashlib.sha256(
        Path(path).read_bytes()
    ).hexdigest()

def candidate(name):

    hit = models[
        models.candidate_id.eq(name)
    ]

    assert len(hit) == 1

    r = hit.iloc[0]

    p = P07 / r.PDB_path

    assert sha(p) == r.PDB_SHA256

    return p

def residues(structure):

    return [
        r for r in structure.get_residues()
        if "CA" in r
    ]

def sequence(rr):

    return "".join(
        seq1(
            r.resname,
            custom_map={
                "OCS": "C",
                "NEP": "H"
            }
        )
        for r in rr
    )

def alignment(pair):

    path = (
        P07
        / "structures/global_comparison/logs"
        / f"P07_{pair}_TMalign.txt"
    )

    lines = path.read_text().splitlines()

    idx = next(
        i for i,l in enumerate(lines)
        if 'denotes residue pairs' in l
    )

    a = lines[idx+1].strip()
    b = lines[idx+3].strip()

    assert len(a) == len(b)
    assert re.fullmatch(r"[A-Z-]+", a)
    assert re.fullmatch(r"[A-Z-]+", b)

    return a,b,path

def mapped_pairs(a,b):

    i = j = -1

    pairs = []

    for x,y in zip(a,b):

        if x != "-":
            i += 1

        if y != "-":
            j += 1

        if x != "-" and y != "-":
            pairs.append((i,j))

    return pairs

def write_pdb(structure, path):

    io = PDBIO()
    io.set_structure(structure)
    io.save(str(path))

class ChainA(Select):

    def accept_model(self, model):
        return model.id == 0

    def accept_chain(self, chain):
        return chain.id == "A"

    def accept_residue(self, residue):
        return "CA" in residue

# Experimental Npr reference.
# Preserve full atomic coordinates.

ref_cif = P07 / "structures/PDB/2NPX.cif"

ref_full = MMCIFParser(
    QUIET=True
).get_structure("reference", ref_cif)

ref_path = OUT / "NPR_REFERENCE.pdb"

io = PDBIO()
io.set_structure(ref_full)
io.save(str(ref_path), ChainA())

ref = parser.get_structure(
    "reference", ref_path
)

rr = residues(ref)

assert len(rr) == 447

npr_mapping = {}

for pair, cid, label, expected in [

    ("G04", "P07_NPR_A_C42",
     "NPR_CYS", 447),

    ("G06", "P07_NPR_B_UNRESOLVED42",
     "NPR_CYS_FREE", 432)

]:

    path = candidate(cid)

    mov = parser.get_structure(label, path)

    mr = residues(mov)

    a,b,log = alignment(pair)

    assert sequence(mr) == a.replace("-", "")
    assert sequence(rr) == b.replace("-", "")

    pairs = mapped_pairs(a,b)

    assert len(pairs) == expected

    sup = Superimposer()

    sup.set_atoms(
        [rr[j]["CA"] for i,j in pairs],
        [mr[i]["CA"] for i,j in pairs]
    )

    sup.apply(list(mov.get_atoms()))

    output = OUT / f"{label}_ALIGNED.pdb"

    write_pdb(mov, output)

    # Local correspondence uses original
    # reference author residue numbering.

    local = [
        (i,j) for i,j in pairs
        if 37 <= rr[j].id[1] <= 47
    ]

    mapping = [
        {
            "candidate_position": mr[i].id[1],
            "reference_position": rr[j].id[1],
            "candidate_AA": sequence([mr[i]]),
            "reference_AA": sequence([rr[j]])
        }
        for i,j in local
    ]

    npr_mapping[label] = mapping

    records.append({
        "comparison": pair,
        "candidate": cid,
        "mapped_CA": len(pairs),
        "least_squares_RMSD_A": sup.rms,
        "local_mapped_CA": len(local),
        "input_sha256": sha(path),
        "reference_sha256": sha(ref_cif),
        "alignment_log_sha256": sha(log),
        "output": str(output)
    })

assert len(npr_mapping["NPR_CYS"]) == 11
assert len(npr_mapping["NPR_CYS_FREE"]) == 6

assert not any(
    r["reference_position"] == 42
    for r in npr_mapping["NPR_CYS_FREE"]
)

(OUT / "NPR_LOCAL_MAPPING.json").write_text(
    json.dumps(npr_mapping, indent=2)
)

# AdhE common-coordinate comparison.
# Full protein is fixed; short protein is fitted
# to the identical shared C-terminal sequence.

full_path = candidate("P07_ADHE_WCFS1")

short_path = candidate("P07_ADHE_LABG0064")

full = parser.get_structure(
    "full", full_path
)

short = parser.get_structure(
    "short", short_path
)

fr = residues(full)
sr = residues(short)

assert len(fr) == 867
assert len(sr) == 679

assert sequence(fr)[188:] == sequence(sr)

a,b,log = alignment("G15")

assert a.replace("-", "") == sequence(fr)
assert b.replace("-", "") == sequence(sr)

pairs = mapped_pairs(a,b)

assert len(pairs) == 679

assert pairs == [
    (i+188,i) for i in range(679)
]

sup = Superimposer()

sup.set_atoms(
    [fr[i]["CA"] for i,j in pairs],
    [sr[j]["CA"] for i,j in pairs]
)

sup.apply(list(short.get_atoms()))

write_pdb(full, OUT / "ADHE_FULL_ALIGNED.pdb")

write_pdb(short, OUT / "ADHE_SHORT_ALIGNED.pdb")

records.append({
    "comparison": "G15",
    "candidate": "P07_ADHE_LABG0064",
    "mapped_CA": len(pairs),
    "least_squares_RMSD_A": sup.rms,
    "local_mapped_CA": None,
    "input_sha256": sha(short_path),
    "reference_sha256": sha(full_path),
    "alignment_log_sha256": sha(log),
    "output": str(
        OUT / "ADHE_SHORT_ALIGNED.pdb"
    )
})

audit = pd.DataFrame(records)

audit.to_csv(
    OUT / "STRUCTURAL_OVERLAY_QC.tsv",
    sep="\t", index=False
)

print(audit.to_string(index=False))

print("\nPASS: verified structural overlays")
print("PASS: original coordinate files unchanged")
