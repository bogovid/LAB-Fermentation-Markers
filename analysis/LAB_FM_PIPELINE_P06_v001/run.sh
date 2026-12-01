#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
mkdir -p logs
if [[ ${1:-status} == status ]]; then
    for step in PREPARED ALIGNMENT TREE; do
        printf '%s checkpoints ' "$step"
        if [[ -d results/families ]]; then
            find results/families -name "_$step.json" | wc -l
        else
            printf '0\n'
        fi
    done
    for log in diversity families alignment trees; do
        if [[ -s logs/$log.log ]]; then printf '\n%s\n' "$log"; tail -4 "logs/$log.log"; fi
    done
    exit 0
fi
exec 9>logs/.run.lock
flock -n 9
for pkg in LAB_FM_PIPELINE_PRODUCTION_v001 LAB_FM_PIPELINE_P05_CALIBRATION_v001 LAB_FM_PIPELINE_P05_PROTEOME_SEARCH_v001 LAB_FM_PIPELINE_P05_GENOMIC_VALIDATION_v001; do
    (cd "../$pkg" && sha256sum -c --quiet SHA256SUMS.txt)
done
run() { python3 -u "scripts/$1.py" "${@:2}" 2>&1 | tee "logs/$1.log"; }
case "$1" in
    diversity) run diversity ;;
    families) run families ;;
    align) run families; run alignment ;;
    trees) run trees ;;
    all) run diversity; run families; run alignment; run trees ;;
    *) printf '%s\n' 'Usage: ./run.sh {status|diversity|families|align|trees|all}' >&2; exit 2 ;;
esac
find . -type f ! -name SHA256SUMS.txt ! -name .run.lock ! -path '*/__pycache__/*' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS.txt
sha256sum -c --quiet SHA256SUMS.txt
