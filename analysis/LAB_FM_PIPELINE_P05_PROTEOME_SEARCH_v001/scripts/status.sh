#!/usr/bin/env bash
set -eu
cd -- "$(dirname -- "$0")/.."
printf 'Finished marker checkpoints: '
find markers -mindepth 2 -maxdepth 2 -name _SUCCESS.json | wc -l
for marker in markers/UM*; do
    if [[ -f "$marker/_SUCCESS.json" ]]; then
        printf '%s\tPASS\n' "${marker##*/}"
    elif [[ -f "$marker/novel_to_Pfam.faa" && -f "$marker/new_Pfam.stdout" ]]; then
        expected=$(awk '/^>/{count++}END{print count+0}' "$marker/novel_to_Pfam.faa")
        done_count=$(awk '/^Query:/{count++}END{print count+0}' "$marker/new_Pfam.stdout")
        printf '%s\tFULL_PFAM\t%s/%s scanned\n' "${marker##*/}" "$done_count" "$expected"
    else
        printf '%s\tDISCOVERY\n' "${marker##*/}"
    fi
done
