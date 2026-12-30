#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
report_dir=codex/report5
export TMPDIR="$PWD/$report_dir"
export LC_ALL=C
threads=${1:-8}

sha256sum -c "$report_dir/tools.before.sha256"
sha256sum -c "$report_dir/report3_inputs.sha256"
python3 -B tools/seq.py 1215 > "$report_dir/prefix.txt"
python3 -B tools/seq.py 6334 > "$report_dir/context_prefix.txt"
g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic "$report_dir/condense.cpp" \
    -lgmpxx -lgmp -o "$report_dir/condense"
g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -pthread "$report_dir/recheck.cpp" \
    -lgmpxx -lgmp -o "$report_dir/recheck"
"$report_dir/condense" "$report_dir/prefix.txt" 1024 \
    > "$report_dir/ab.csv" 2> "$report_dir/condense.log"
"$report_dir/recheck" "$report_dir/prefix.txt" "$report_dir/ab.csv" "$threads" \
    > "$report_dir/recheck.log"
python3 -B "$report_dir/analyze.py" > "$report_dir/stats.json"
"$report_dir/condense" "$report_dir/context_prefix.txt" 6143 \
    2> "$report_dir/context_full.log" | python3 -B "$report_dir/certificate.py" \
    > "$report_dir/certificate.log"
sha256sum -c "$report_dir/results.sha256"
sha256sum -c "$report_dir/tools.before.sha256"
sha256sum -c "$report_dir/report3_inputs.sha256"
