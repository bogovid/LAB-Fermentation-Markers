import os
from pathlib import Path
import subprocess
import hashlib
import pandas as pd
import re

root = Path.cwd()
tools = Path(os.environ["STRUCTURAL_TOOLS_BIN"])

out = root / "structures/global_comparison"
out.mkdir(exist_ok=True)

logs = out / "logs"
logs.mkdir(exist_ok=True)

matrix = pd.read_csv(
    root / "P07_STRUCTURAL_COMPARISON_MATRIX.tsv",
    sep="\t"
)

afdb = {
    "P07_DPGM_A": "Q88YY8",
    "P07_DPGM_B": "Q88T35",
    "P07_POX_B": "P37063",
    "P07_TPI_LP_MODAL": "Q88YH4"
}

def resolve(identifier):
    if ":" in identifier:
        path = (
            root / "structures/PDB/alignment_chains"
            / (identifier.replace(":", "_") + ".pdb")
        )

    elif identifier in afdb:
        path = (
            root / "structures/AFDB"
            / f"AF-{afdb[identifier]}-F1-model_v6.pdb"
        )

    else:
        matches = list(
            (root / "structures/ColabFold/extracted")
            .rglob(f"{identifier}*rank_001*.pdb")
        )
        assert len(matches) == 1, (identifier, matches)
        path = matches[0]

    assert path.is_file(), path
    return path

rows = []

assert len(matrix) == 18, len(matrix)

for i, row in matrix.iterrows():
    a = row["candidate_a"]
    b = row["comparator_b"]

    pa = resolve(a)
    pb = resolve(b)

    pair_id = f"P07_G{i+1:02d}"

    for tool in ["TMalign", "USalign"]:
        cmd = [
            str(tools / tool),
            str(pa),
            str(pb)
        ]

        if tool == "USalign":
            cmd += ["-mol", "prot", "-mm", "0"]

        result = subprocess.run(
            cmd, capture_output=True,
            text=True, check=True
        )

        text = result.stdout

        log = logs / f"{pair_id}_{tool}.txt"
        log.write_text(text + "\n" + result.stderr)

        tm = re.findall(
            r"TM-score\s*=\s*([\d.]+)", text
        )

        lengths = re.findall(
            r"Length of (?:Chain|Structure)_[12]:\s*(\d+)",
            text
        )

        metrics = re.search(
            r"Aligned length\s*=\s*(\d+),\s*"
            r"RMSD\s*=\s*([\d.]+),\s*"
            r"Seq_ID[^\n]*=\s*([\d.]+)",
            text
        )

        assert len(tm) >= 2, log
        assert len(lengths) >= 2, log
        assert metrics, log

        la, lb = map(int, lengths[:2])
        aligned = int(metrics.group(1))

        rows.append({
            "pair_id": pair_id,
            "family": row["family"],
            "candidate_a": a,
            "comparator_b": b,
            "algorithm": tool,
            "length_a": la,
            "length_b": lb,
            "aligned_CA": aligned,
            "RMSD_A": float(metrics.group(2)),
            "sequence_identity": float(metrics.group(3)),
            "TM_normalized_a": float(tm[0]),
            "TM_normalized_b": float(tm[1]),
            "coverage_a_pct": round(100*aligned/la, 2),
            "coverage_b_pct": round(100*aligned/lb, 2),
            "input_a_sha256": hashlib.sha256(
                pa.read_bytes()).hexdigest(),
            "input_b_sha256": hashlib.sha256(
                pb.read_bytes()).hexdigest(),
            "log": str(log.relative_to(root))
        })

        print(
            pair_id, tool, a, "vs", b,
            "TM:", tm[:2],
            "RMSD:", metrics.group(2),
            "PASS", flush=True
        )

df = pd.DataFrame(rows)

assert len(df) == 36
assert not df.duplicated(["pair_id", "algorithm"]).any()

df.to_csv(
    out / "GLOBAL_STRUCTURE_COMPARISON.tsv",
    sep="\t", index=False
)

metrics = [
    "TM_normalized_a",
    "TM_normalized_b",
    "RMSD_A",
    "aligned_CA",
    "sequence_identity"
]

audit = []

for pair_id, group in df.groupby("pair_id"):
    t = group[group.algorithm == "TMalign"].iloc[0]
    u = group[group.algorithm == "USalign"].iloc[0]

    record = {
        "pair_id": pair_id,
        "family": t.family
    }

    for metric in metrics:
        record["delta_" + metric] = round(
            abs(float(t[metric]) - float(u[metric])), 6
        )

    audit.append(record)

pd.DataFrame(audit).to_csv(
    out / "ALGORITHM_CONCORDANCE.tsv",
    sep="\t", index=False
)

print("\nCompleted alignments:", len(df))
print("Saved: GLOBAL_STRUCTURE_COMPARISON.tsv")
print("Saved: ALGORITHM_CONCORDANCE.tsv")
