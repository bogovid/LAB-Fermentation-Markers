from pathlib import Path
import re
import math
import pandas as pd

root = Path.cwd()
out = root / "manuscript_evidence"

text = (
    root / "manuscript/IJM_RESULTS_v001.md"
).read_text()

evidence = pd.read_csv(
    out / "IJM_SCIENTIFIC_CLAIM_EVIDENCE_v002.tsv",
    sep="\t"
)

assert len(evidence) == 878
assert evidence.claim_id.is_unique

rows = []
section = ""

pattern = re.compile(
    r"(?<![\w.])"
    r"(?:\d{1,3}(?:,\d{3})+|\d+)"
    r"(?:\.\d+)?"
    r"(?![\w.])"
)

for line_no, line in enumerate(
    text.splitlines(), start=1
):

    if line.startswith("#"):
        section = line.lstrip("#").strip()
        continue

    if not line.strip():
        continue

    for match in pattern.finditer(line):

        token = match.group()
        value = float(token.replace(",", ""))

        hits = evidence[
            evidence.value.map(
                lambda v: math.isclose(
                    float(v),
                    value,
                    rel_tol=0,
                    abs_tol=1e-8
                )
            )
        ]

        rows.append({
            "section": section,
            "line": line_no,
            "numeric_token": token,
            "value": value,
            "matching_records": len(hits),
            "candidate_claim_ids":
                ";".join(hits.claim_id.tolist()),
            "status": (
                "VALUE_MATCH_REVIEW"
                if len(hits)
                else "SOURCE_REVIEW_REQUIRED"
            ),
            "sentence": line
        })

audit = pd.DataFrame(rows)

audit.to_csv(
    out / "IJM_RESULTS_NUMERIC_AUDIT_v001.tsv",
    sep="\t", index=False
)

print("=== NUMERIC AUDIT SUMMARY ===")

print(audit.status.value_counts().to_string())

print("\n=== VALUES REQUIRING SOURCE REVIEW ===")

print(
    audit[
        audit.status.eq("SOURCE_REVIEW_REQUIRED")
    ][[
        "section",
        "numeric_token",
        "sentence"
    ]].to_string(index=False)
)

print("\nTotal numeric occurrences:", len(audit))
print("Evidence register records:", len(evidence))

print("\nPASS: numerical audit inventory generated")
