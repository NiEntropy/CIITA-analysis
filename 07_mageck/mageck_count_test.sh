#!/usr/bin/env bash
# Count guide reads and compare C1 (test) with N2 (control).
set -euo pipefail
repo="$(cd "$(dirname "$0")/.." && pwd)"
base="${CIITA_WORK:-$repo/work}/07_mageck"
base="$(cd "$base" && pwd)"
out="$base/results"
for input in TSES_SAM_Mus.csv C1_1.fq.gz N2_1.fq.gz; do
    if [[ ! -s "$base/$input" ]]; then
        echo "Missing or empty input: $base/$input" >&2
        exit 1
    fi
done
mkdir -p "$out"
cd "$out"
mageck count -l "$base/TSES_SAM_Mus.csv" \
    --fastq "$base/C1_1.fq.gz" "$base/N2_1.fq.gz" \
    --sample-label "C1,N2" -n tses_count
mageck test -k tses_count.count.txt -t C1 -c N2 -n tses_test_C1
