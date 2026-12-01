#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
python3 scripts/panel_domain_table.py prepare
db=../LAB_Genome_Platform/databases/pfam/Pfam-A.hmm
expected=4b0da6399b97d2b23329de82190b2e5705bde1dea4cb2d028a52712d5966739e
printf '%s  %s\n' "$expected" "$db" | sha256sum -c --quiet
hmmscan --cpu 4 --cut_ga --domtblout logs/reference_only.domtbl "$db" config/unique_panel_sequences.faa > logs/reference_only.hmmscan.log
python3 scripts/panel_domain_table.py report
