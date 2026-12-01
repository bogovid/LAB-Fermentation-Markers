#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export PYTHONDONTWRITEBYTECODE=1
mkdir -p logs raw
exec 9>logs/.run.lock
flock -n 9
for tool in python3 sha256sum tblastn blastp makeblastdb hmmscan flock; do command -v "$tool" >/dev/null; done
for pkg in LAB_FM_PIPELINE_P05_PROTEOME_SEARCH_v001 LAB_FM_PIPELINE_P05_CALIBRATION_v001 LAB_FM_PIPELINE_PRODUCTION_v001 LAB_FM_PIPELINE_v001 LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001; do
    (cd "../$pkg" && sha256sum -c SHA256SUMS.txt) > "logs/$pkg.integrity"
done
sha256sum -c ../LAB_FM_PIPELINE_P05_CALIBRATION_v001/logs/pfam_input.sha256 > logs/pfam.integrity
{ python3 --version; tblastn -version; blastp -version; hmmscan -h | head -n 4; } > logs/tool_versions.txt
python3 scripts/audit.py > logs/audit.log
python3 scripts/fba.py > logs/fba.log
python3 scripts/search.py > logs/search.log 2>&1
python3 scripts/interpret.py > logs/interpret.log 2>&1
python3 scripts/integrate.py > logs/integrate.log 2>&1
python3 scripts/qc.py > logs/qc.log 2>&1
find . -type f ! -name SHA256SUMS.txt ! -name .run.lock ! -path '*/__pycache__/*' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS.txt
sha256sum -c --quiet SHA256SUMS.txt
cat logs/qc.log
