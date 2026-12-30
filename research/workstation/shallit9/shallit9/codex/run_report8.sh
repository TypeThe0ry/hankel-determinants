#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
d=codex/report8
export TMPDIR="$PWD/$d"
export LC_ALL=C
find tools -type f -print0 | sort -z | xargs -0 sha256sum > "$d/tools.before.sha256"
g++ -std=c++17 -O3 -Wall -Wextra "$d/jacobi.cpp" -lgmpxx -lgmp -o "$d/jacobi"
g++ -std=c++17 -O3 -Wall -Wextra "$d/factor_small.cpp" -lgmpxx -lgmp -o "$d/factor_small"
"$d/jacobi" 512 0 "$d" | tee "$d/k0.log"
"$d/jacobi" 512 8 "$d" | tee "$d/k0-8.log"
{
    python3 -B "$d/factorize.py" "$d" 0
    python3 -B "$d/factorize.py" "$d" 8
} | tee "$d/factor.log"
python3 -B "$d/analyze.py" "$d" "$@" | tee "$d/analysis.log"
find tools -type f -print0 | sort -z | xargs -0 sha256sum > "$d/tools.after.sha256"
cmp "$d/tools.before.sha256" "$d/tools.after.sha256"
printf 'tools hashes: identical\n'
