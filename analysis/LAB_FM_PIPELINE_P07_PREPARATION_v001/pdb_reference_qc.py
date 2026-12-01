from pathlib import Path
from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
import pandas as pd
import hashlib

root = Path.cwd()
source = root / "structures/PDB"
out = source / "chains"
out.mkdir(exist_ok=True)

references = {
    "2NPX": ["A"],
    "1E58": ["A"],
    "1POW": ["A", "B"],
    "3EY9": ["A", "B"],
    "6TQH": ["A"],
    "1TRE": ["A", "B"]
}

parser = MMCIFParser(QUIET=True)

class ProteinChain(Select):
    def __init__(self, chain_id):
        self.chain_id = chain_id

    def accept_model(self, model):
        return model.id == 0

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        return is_aa(residue, standard=False) and "CA" in residue

rows = []

for accession, chains in references.items():
    path = source / f"{accession}.cif"
    structure = parser.get_structure(accession, str(path))
    meta = MMCIF2Dict(str(path))

    method = "; ".join(
        meta.get("_exptl.method", ["NA"])
    )

    for chain_id in chains:
        chain = structure[0][chain_id]

        residues = [
            r for r in chain
            if is_aa(r, standard=False) and "CA" in r
        ]

        modified = [
            f"{r.resname}:{r.id[1]}{r.id[2].strip()}"
            for r in residues
            if not is_aa(r, standard=True)
        ]

        pdb = out / f"{accession}_{chain_id}.pdb"

        io = PDBIO()
        io.set_structure(structure)
        io.save(str(pdb), ProteinChain(chain_id))

        sequence = "".join(
            seq1(r.resname, custom_map={"HIP": "H",
                                      "MSE": "M"})
            for r in residues
        )

        (out / f"{accession}_{chain_id}.faa").write_text(
            f">{accession}_{chain_id}\n{sequence}\n"
        )

        rows.append({
            "PDB_ID": accession,
            "chain": chain_id,
            "method": method,
            "coordinate_residues": len(residues),
            "first_residue": residues[0].id[1],
            "last_residue": residues[-1].id[1],
            "modified_residues": ";".join(modified) or "none",
            "unknown_AA": sequence.count("X"),
            "PDB_SHA256": hashlib.sha256(
                pdb.read_bytes()
            ).hexdigest()
        })

df = pd.DataFrame(rows)

df.to_csv(source / "PDB_REFERENCE_QC.tsv",
          sep="\t", index=False)

print(df.drop(columns="PDB_SHA256").to_string(index=False))
print("\nPrepared chains:", len(df))
print("Saved: PDB_REFERENCE_QC.tsv")
