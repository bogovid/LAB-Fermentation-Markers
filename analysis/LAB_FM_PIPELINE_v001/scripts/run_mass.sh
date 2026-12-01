#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
if [[ ${1:-} != --approve-expanded-cohort ]]; then
  printf 'Require explicit --approve-expanded-cohort and an optional --threads N.\n' >&2
  exit 2
fi
shift
python3 scripts/pipeline.py preflight
python3 scripts/regression.py --through P04
python3 scripts/pipeline.py all --marker all --approve-expanded-cohort "$@"
args=()
while IFS= read -r marker; do args+=(--marker "$marker"); done < <(python3 -c 'import json; print(*json.load(open("MARKER_CONFIG.json"))["markers"],sep="\n")')
python3 scripts/summarize_markers.py --results results --output results/cross_marker_counts.tsv "${args[@]}"
