#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
test -s GLOBAL_QC_REPORT.md
test "$(awk -F '\t' 'NR>1&&$3=="PASS" {n++} END{print n+0}' PROGRESS.tsv)" -eq 28
(
  cd ../LAB_FM_PIPELINE_v001
  sha256sum -c SHA256SUMS.txt --quiet
  python3 scripts/pipeline.py preflight
) > logs/final_original_integrity.log
python3 scripts/verify_inputs.py > logs/final_input_integrity.log
python3 scripts/synthesis.py > logs/final_synthesis.log
bash scripts/seal.sh
