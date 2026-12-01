from pathlib import Path
from Bio import SeqIO
import hashlib
import pandas as pd
import numpy as np
import platform
import Bio
import sys

root = Path.cwd()
out = root / "P07_FINAL_SYNTHESIS"

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

expected = {
    "P07_S_ADHE_MODEL_CONFIDENCE.tsv": 10,
    "P07_S_ADHE_PAE_ALL_MODELS.tsv": 100,
    "P07_S_COLABFOLD_ALL_MODELS.tsv": 30,
    "P07_S_DPGM_SIDECHAIN_GEOMETRY.tsv": 3,
    "P07_S_FUNCTIONAL_RESIDUE_REGISTER.tsv": 20,
    "P07_S_GLOBAL_BOTH_ALGORITHMS.tsv": 36,
    "P07_S_NPR_ANNOTATION_SUMMARY.tsv": 9,
    "P07_S_NPR_CYSTEINE_FREE_LOCI.tsv": 421,
    "P07_S_NPR_LOCAL_RESIDUE_MAPPING.tsv": 189,
    "P07_S_NPR_TAXONOMIC_DISTRIBUTION.tsv": 4,
    "P07_S_REFERENCE_COORDINATE_QC.tsv": 9,
    "P07_S_REFERENCE_PROVENANCE.tsv": 10,
    "P07_T01_MODEL_CONFIDENCE.tsv": 10,
    "P07_T02_GLOBAL_GEOMETRY.tsv": 18,
    "P07_T03_LOCAL_GEOMETRY_UNIFIED.tsv": 22,
    "P07_T04_NPR_WINDOW_SENSITIVITY.tsv": 9,
    "P07_T05_NPR_DISCORDANCE.tsv": 11,
    "P07_T06_ADHE_DOMAINS.tsv": 6,
    "P07_T07_ADHE_PAE_SUMMARY.tsv": 20,
    "P07_T08_RESIDUE_NUMBERING_QC.tsv": 23,
    "P07_T09_EVIDENCE_LIMITATIONS.tsv": 5
}

qc = []

def check(name, condition, detail=""):
    qc.append({
        "check": name,
        "status": "PASS" if condition else "FAIL",
        "detail": str(detail)
    })
    assert condition, name

# Verify final tables.

for name, n in expected.items():
    path = out / name
    check("Exists:" + name, path.is_file())

    df = pd.read_csv(path, sep="\t")

    check(
        "Row count:" + name,
        len(df) == n,
        f"observed={len(df)} expected={n}"
    )

# Verify representative models and exact sequences.

models = pd.read_csv(
    out / "P07_T01_MODEL_CONFIDENCE.tsv",
    sep="\t"
)

for _, row in models.iterrows():

    fasta = (
        root / "P07_INDIVIDUAL_FASTA"
        / (row.candidate_id + ".faa")
    )

    seq = str(SeqIO.read(fasta, "fasta").seq)

    digest = hashlib.sha256(
        seq.encode()
    ).hexdigest()

    check(
        "Sequence SHA256:" + row.candidate_id,
        digest == row.sha256
    )

    check(
        "Sequence length:" + row.candidate_id,
        len(seq) == row.length
    )

    pdb = root / row.PDB_path

    check(
        "Structure SHA256:" + row.candidate_id,
        sha256(pdb) == row.PDB_SHA256
    )

# Verify all 30 ColabFold models.

cf = pd.read_csv(
    out / "P07_S_COLABFOLD_ALL_MODELS.tsv",
    sep="\t"
)

for _, row in cf.iterrows():
    check(
        f"ColabFold SHA256:{row.candidate}:{row['rank']}",
        sha256(root / row.PDB_path)
        == row.PDB_SHA256
    )

# Verify local geometry.

local = pd.read_csv(
    out / "P07_T03_LOCAL_GEOMETRY_UNIFIED.tsv",
    sep="\t"
)

check("Local mapped sites",
      local.status.eq("mapped").sum() == 21)

check("Local gap sites",
      local.status.eq("gap").sum() == 1)

check("Local alignment coverage",
      (local.requested_CA ==
       local.mapped_CA + local.unmapped_CA).all())

check("Local RMSD consistency",
      (local.local_fit_RMSD_A <=
       local.global_fit_local_RMSD_A + 0.0002).all())

# Verify Npr mechanistic discordance.

npr = pd.read_csv(
    out / "P07_S_NPR_CYSTEINE_FREE_LOCI.tsv",
    sep="\t"
)

check("Npr zero cysteine",
      npr.cysteine_count.eq(0).all())

check("Npr unique AA",
      npr.sequence_id.nunique() == 61)

check("Npr length 438",
      npr.length.eq(438).all())

check("Npr EC assignment",
      npr.EC_number.eq("1.11.1.1").all())

check("Npr product annotation",
      npr["product"].eq("NADH peroxidase").all())

check("Npr assemblies",
      npr.Genome_ID.nunique() == 420)

# Verify algorithm concordance.

alg = pd.read_csv(
    root / "structures/global_comparison"
    / "ALGORITHM_CONCORDANCE.tsv",
    sep="\t"
)

delta = [c for c in alg if c.startswith("delta_")]

check("Global algorithm concordance",
      len(alg) == 18 and bool(delta)
      and alg[delta].eq(0).all().all())

# Save QC register.

report = pd.DataFrame(qc)

report.to_csv(
    out / "P07_FINAL_QC.tsv",
    sep="\t", index=False
)

environment = (
    f"Python: {sys.version}\n"
    f"Platform: {platform.platform()}\n"
    f"Biopython: {Bio.__version__}\n"
    f"NumPy: {np.__version__}\n"
    f"pandas: {pd.__version__}\n"
)

(out / "P07_SOFTWARE_ENVIRONMENT.txt").write_text(
    environment
)

text = f"""# P07 final structural synthesis

Status: PASS for implemented integrity checks

## Scope

- 10 representative predicted protein structures
- 4 AFDB models and 6 selected ColabFold models
- 30 newly generated ColabFold models
- 18 global structural comparisons
- 36 algorithm-specific comparison records
- 22 primary local structural comparisons
- 21 mapped functional sites and one explicit gap
- 100 AdhE PAE block comparisons
- 421 cysteine-free Npr-like loci
- 61 distinct cysteine-free protein sequences

## Interpretation boundaries

- Predicted structure does not demonstrate enzyme activity.
- Family-level homology does not establish reaction specificity.
- The cysteine-free Npr-like proteins cannot use the
  reference cysteine-dependent catalytic mechanism.
  Their actual biochemical function remains unresolved.
- AdhE shortening does not establish biological deletion,
  protein expression or loss of catalytic activity.
- PAE describes predicted structural uncertainty,
  not experimentally measured molecular dynamics.
- TM-align and US-align agreement is technical concordance,
  not independent biological validation.
- Local RMSD must be interpreted with alignment coverage.
- AFDB confidence fields not collected remain missing.
- Literature-based functional assignments require
  final citation verification during manuscript preparation.

## Quality control

Implemented checks passed: {len(report)}
Failed checks: 0

The original preparation files and intermediate results
are retained without modification.
"""

(out / "P07_FINAL_REPORT.md").write_text(text)

# Final synthesis manifest.

manifest = out / "SHA256SUMS_FINAL.txt"

files = sorted(
    p for p in out.iterdir()
    if p.is_file() and p != manifest
)

with open(manifest, "w") as f:
    for p in files:
        f.write(f"{sha256(p)}  {p.name}\n")

print("=== FINAL QC ===")
print(report.status.value_counts().to_string())
print("Final synthesis tables:", len(expected))
print("Final manifest entries:", len(files))
print("Output:", out)
print("\nPASS: P07 final integrity checks")
