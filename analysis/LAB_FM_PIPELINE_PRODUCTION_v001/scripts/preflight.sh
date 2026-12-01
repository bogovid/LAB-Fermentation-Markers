#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
d=$PWD
base="$d/../LAB_FM_PIPELINE_v001"
export PYTHONDONTWRITEBYTECODE=1
(
  cd "$base"
  sha256sum -c SHA256SUMS.txt
  df -h "${ANALYSIS_ROOT:?}" /tmp
  free -h
  nproc
  command -v blastp makeblastdb hmmscan hmmpress mafft /usr/bin/time
  python3 scripts/pipeline.py preflight
  python3 -m unittest discover -s tests -v
  python3 scripts/pipeline.py P02 --marker UM021 --results "$d/results" --logs "$d/logs" --threads 4
)
