#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
mode=${1:-all}
scripts_dir=scripts
exec 9>logs/.run.lock
flock -n 9
for input in LAB_FM_PIPELINE_PRODUCTION_v001 LAB_FM_PIPELINE_P05_v001 LAB_FM_PIPELINE_P05_CALIBRATION_v001 LAB_FM_PIPELINE_v001 LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001; do
    (cd "../$input" && sha256sum -c --quiet SHA256SUMS.txt)
done
sha256sum -c --quiet ../LAB_FM_PIPELINE_P05_CALIBRATION_v001/logs/pfam_input.sha256
if [[ ! -e db/_SUCCESS.json ]]; then
    /usr/bin/time -v -o logs/database.time python "$scripts_dir/database.py" > logs/database.log
fi
for marker in UM021 UM005 UM008; do
    if [[ -e markers/$marker/_SUCCESS.json ]]; then
        python "$scripts_dir/search.py" "$marker" >> logs/pilots.log 2>&1
    else
        /usr/bin/time -v -o "logs/$marker.time" python "$scripts_dir/search.py" "$marker" >> logs/pilots.log 2>&1
    fi
done
python "$scripts_dir/pilot_qc.py" >> logs/pilots.log 2>&1
if [[ $mode == pilots ]]; then exit 0; fi
for ((i=1;i<=28;i++)); do
    printf -v marker 'UM%03d' "$i"
    case "$marker" in UM021|UM005|UM008) continue;; esac
    if [[ -e markers/$marker/_SUCCESS.json ]]; then
        python "$scripts_dir/search.py" "$marker" >> logs/production.log 2>&1
    else
        /usr/bin/time -v -o "logs/$marker.time" python "$scripts_dir/search.py" "$marker" >> logs/production.log 2>&1
    fi
done
/usr/bin/time -v -o logs/synthesis.time python "$scripts_dir/synthesize.py" > logs/synthesis.log 2>&1
python "$scripts_dir/finalize.py" > logs/finalize.log 2>&1
find . -type f ! -name SHA256SUMS.txt ! -path '*/__pycache__/*' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS.txt
sha256sum -c --quiet SHA256SUMS.txt
