#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
find . -type f ! -name SHA256SUMS.txt ! -name .run.lock ! -path '*/__pycache__/*' -print0 |
    LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS.txt
sha256sum -c SHA256SUMS.txt --quiet
