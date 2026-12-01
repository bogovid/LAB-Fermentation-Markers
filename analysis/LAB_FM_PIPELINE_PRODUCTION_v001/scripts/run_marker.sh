#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
base=../LAB_FM_PIPELINE_v001
marker=$1
mkdir -p "logs/timing/$marker"
for stage in P01 P02 P03 P04; do
  dest="logs/timing/$marker/$stage"
  mode=executed
  if [[ -f "results/$marker/$stage/_SUCCESS.json" ]]; then mode=reused; fi
  run=$(date -u +%Y%m%dT%H%M%S%N)
  stats="$dest.$run.tsv"
  /usr/bin/time -f "$marker\t$stage\t$mode\t%e\t%M\t%x" -o "$stats" \
    python3 "$base/scripts/pipeline.py" "$stage" --marker "$marker" --approve-expanded-cohort \
    --config config/production.json --results results --logs logs --threads 4
done
