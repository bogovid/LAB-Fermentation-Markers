from pathlib import Path
import hashlib
import subprocess
import pandas as pd

home = Path.home()
out = Path.cwd()

sources = {
    "P01_P04": (
        "LAB_FM_PIPELINE_PRODUCTION_v001",
        "SHA256SUMS.txt"
    ),
    "P05_DESIGN": (
        "LAB_FM_PIPELINE_P05_v001",
        "SHA256SUMS.txt"
    ),
    "P05_CALIBRATION": (
        "LAB_FM_PIPELINE_P05_CALIBRATION_v001",
        "SHA256SUMS.txt"
    ),
    "P05_PROTEOME": (
        "LAB_FM_PIPELINE_P05_PROTEOME_SEARCH_v001",
        "SHA256SUMS.txt"
    ),
    "P05_FINAL": (
        "LAB_FM_PIPELINE_P05_GENOMIC_VALIDATION_v001",
        "SHA256SUMS.txt"
    ),
    "P06": (
        "LAB_FM_PIPELINE_P06_v001",
        "SHA256SUMS.txt"
    ),
    "P06_INTERPRETATION": (
        "LAB_FM_PIPELINE_P06_INTERPRETATION_v001",
        "SHA256SUMS.txt"
    ),
    "P07_FINAL": (
        "LAB_FM_PIPELINE_P07_PREPARATION_v001/"
        "P07_FINAL_SYNTHESIS",
        "SHA256SUMS_FINAL.txt"
    )
}

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(
            lambda: f.read(1048576), b""
        ):
            h.update(block)
    return h.hexdigest()

registry = []
integrity = []

logs = out / "logs"
logs.mkdir(exist_ok=True)

for stage, (directory, manifest_name) in sources.items():

    root = home / directory
    manifest = root / manifest_name

    assert root.is_dir(), root
    assert manifest.is_file(), manifest

    print("\n===", stage, "===", flush=True)

    result = subprocess.run(
        ["sha256sum", "-c", manifest_name],
        cwd=root,
        capture_output=True,
        text=True
    )

    log = logs / (stage + "_SHA256_CHECK.txt")

    log.write_text(
        result.stdout + "\n" + result.stderr
    )

    ok_count = sum(
        line.endswith(": OK")
        for line in result.stdout.splitlines()
    )

    integrity.append({
        "stage": stage,
        "source_directory": str(root),
        "manifest": str(manifest),
        "manifest_sha256": sha256(manifest),
        "verified_entries": ok_count,
        "returncode": result.returncode,
        "status": (
            "PASS" if result.returncode == 0
            else "HOLD"
        ),
        "verification_log": str(log)
    })

    print("Verified entries:", ok_count)
    print("Manifest return code:", result.returncode)

    for path in sorted(root.iterdir()):

        if not path.is_file():
            continue

        if path.suffix not in [
            ".tsv", ".md", ".txt"
        ]:
            continue

        registry.append({
            "stage": stage,
            "filename": path.name,
            "absolute_path": str(path),
            "bytes": path.stat().st_size,
            "sha256": sha256(path)
        })

qc = pd.DataFrame(integrity)
reg = pd.DataFrame(registry)

assert not reg.absolute_path.duplicated().any()

qc.to_csv(
    out / "P08_SOURCE_INTEGRITY.tsv",
    sep="\t", index=False
)

reg.to_csv(
    out / "P08_SOURCE_REGISTRY.tsv",
    sep="\t", index=False
)

print("\n=== SOURCE INTEGRITY ===")

print(qc[[
    "stage",
    "verified_entries",
    "status"
]].to_string(index=False))

print("\n=== REGISTERED SOURCES ===")

print(reg.groupby("stage").size().to_string())

print("\nTotal registered files:", len(reg))

if qc.status.eq("PASS").all():
    print("\nPASS: all source manifests verified")
else:
    print("\nHOLD: inspect failed source manifests")
    raise SystemExit(1)
