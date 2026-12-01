#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
sha256sum -c logs/pfam_input.sha256 > logs/pfam_integrity.log
python scripts/prepare.py > logs/prepare.log
python scripts/run_reference_blast.py > logs/blast_qc.log
hmmscan --cpu 4 --cut_ga --domtblout logs/reference.domtbl ../LAB_Genome_Platform/databases/pfam/Pfam-A.hmm inputs/unique_reference_sequences.faa > logs/reference.hmmscan.txt
python scripts/evaluate.py > logs/evaluation.log
python scripts/test_evidence.py > logs/evidence_tests.log 2>&1
python scripts/freeze.py > logs/freeze.log
