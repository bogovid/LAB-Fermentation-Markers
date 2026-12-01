from pathlib import Path
from Bio import SeqIO
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
import numpy as np
import pandas as pd

root = Path.cwd()
afdb = root / "structures" / "AFDB"

candidates = {
    "Q88YY8": "P07_DPGM_A",
    "Q88T35": "P07_DPGM_B",
    "P37063": "P07_POX_B",
    "Q88YH4": "P07_TPI_LP_MODAL"
}

fasta = {}

for path in (root / "P07_INDIVIDUAL_FASTA").iterdir():
    if path.suffix.lower() in (".faa", ".fasta", ".fa"):
        for rec in SeqIO.parse(path, "fasta"):
            for candidate in candidates.values():
                if candidate in rec.id or candidate == path.stem:
                    seq = str(rec.seq)
                    if candidate in fasta and fasta[candidate] != seq:
                        raise ValueError(f"Conflicting FASTA: {candidate}")
                    fasta[candidate] = seq

rows = []

for accession, candidate in candidates.items():
    expected = fasta.get(candidate)

    if expected is None:
        print(candidate, "FASTA NOT FOUND")
        continue

    for fmt, parser in [
        ("pdb", PDBParser(QUIET=True)),
        ("cif", MMCIFParser(QUIET=True))
    ]:
        path = afdb / f"AF-{accession}-F1-model_v6.{fmt}"
        structure = parser.get_structure(accession, str(path))
        residues = [
            r for r in structure.get_residues()
            if r.id[0] == " " and "CA" in r
        ]

        observed = "".join(
            seq1(r.resname) for r in residues
        )
        scores = np.array([
            r["CA"].bfactor for r in residues
        ])

        exact = observed == expected

        rows.append({
            "candidate": candidate,
            "accession": accession,
            "format": fmt,
            "expected_aa": len(expected),
            "observed_aa": len(observed),
            "exact_sequence": exact,
            "mean_pLDDT": round(scores.mean(), 2),
            "median_pLDDT": round(np.median(scores), 2),
            "pLDDT_ge90_pct": round(100*np.mean(scores >= 90), 2),
            "pLDDT_70_90_pct": round(100*np.mean((scores >= 70) & (scores < 90)), 2),
            "pLDDT_50_70_pct": round(100*np.mean((scores >= 50) & (scores < 70)), 2),
            "pLDDT_lt50_pct": round(100*np.mean(scores < 50), 2),
            "sequence_QC": "PASS" if exact else "HOLD"
        })

df = pd.DataFrame(rows)
df.to_csv(afdb / "AFDB_STRUCTURE_QC.tsv", sep="\t", index=False)
print(df.to_string(index=False))
print("\nSaved: AFDB_STRUCTURE_QC.tsv")
