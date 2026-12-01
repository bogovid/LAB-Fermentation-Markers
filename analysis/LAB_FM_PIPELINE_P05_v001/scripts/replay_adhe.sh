#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
here=$PWD
prior="$here/../LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001"
m02="$here/../LAB_FM_M01_ADHE_SEQUENCE_CLASSIFICATION_v001"
m01="$here/../LAB_FM_M01_ADHE_SEQUENCE_INVENTORY_v001"
for pkg in "$prior" "$m02" "$m01"; do (cd "$pkg" && sha256sum -c --quiet SHA256SUMS.txt); done
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
mkdir "$temp/job" "$temp/job/logs"
ln -s "$m01" "$temp/LAB_FM_M01_ADHE_SEQUENCE_INVENTORY_v001"
ln -s "$prior/ADHE_EXPANDED_REFERENCE_PANEL.faa" "$temp/job/ADHE_REFERENCE_PANEL.faa"
ln -s "$prior/ADHE_EXPANDED_REFERENCE_METADATA.tsv" "$temp/job/ADHE_REFERENCE_METADATA.tsv"
ln -s "$prior/ADHE_EXPANDED_BLASTP.tsv" "$temp/job/ADHE_REFERENCE_BLASTP.tsv"
ln -s "$m02/ADHE_ALL_VS_ALL_BLASTP.tsv" "$temp/job/ADHE_ALL_VS_ALL_BLASTP.tsv"
ln -s "$prior/logs/expanded_reference.domtbl" "$temp/job/logs/reference.domtbl"
ln -s "$prior/logs/expanded_reference.hmmscan.txt" "$temp/job/logs/hmmscan_reference.stdout"
for f in query.domtbl hmmscan.stdout; do ln -s "$m02/logs/$f" "$temp/job/logs/$f"; done
(cd "$temp/job" && python3 "$prior/scripts/expanded_classifier.py" primary)
cmp "$temp/job/ADHE_PRELIMINARY_CLASSIFICATION.tsv" "$prior/inputs/scenarios/primary.tsv"
echo 'PASS exact M01.3 primary sequence classifications'
