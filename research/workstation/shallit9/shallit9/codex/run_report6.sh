#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
threads=${1:-72}
order=${2:-131072}
root="$PWD/codex/report6"
sha256sum -c "$root/tools.before.sha256"
run=$(mktemp -d "$root/reproduce.XXXXXX")
mkdir -- "$run/stress" "$run/result" "$run/tmp"
export TMPDIR="$run/tmp"
export LC_ALL=C
printf 'Run directory %s\n' "$run"
"${CXX:-g++}" -std=c++20 -O3 -Wall -Wextra -fopenmp "$root/certify.cpp" -lgmpxx -lgmp -o "$run/certify"
"${CXX:-g++}" -std=c++20 -O3 -Wall -Wextra "$root/factors.cpp" -o "$run/factors"
"${CXX:-g++}" -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp "$root/recheck.cpp" -o "$run/recheck"
"$run/certify" 8 "$threads" 1 "$run/stress" stress | tee "$run/stress/main.log"
python3 -B "$root/check_stress.py" "$run/stress" | tee "$run/stress/check.log"
out="$run/result"
"$run/certify" "$order" "$threads" 8 "$out" | tee "$out/main.log"
"$run/factors" "$order" "$out/contexts.tsv" "$out/factors.tsv" | tee "$out/factors.log"
python3 -B "$root/complexity.py" "$out/factors.tsv" | tee "$out/complexity.log"
"$run/recheck" "$order" "$threads" "$out/wall.tsv" "$out/samples.tsv" | tee "$out/recheck.log"
files=(contexts.tsv exceptions.tsv factors.tsv samples.tsv wall.tsv)
(cd -- "$out" && sha256sum "${files[@]}") > "$out/results.sha256"
if [[ "$order" = 131072 && -s "$root/n131072/results.sha256" ]]; then
    cmp -- "$root/n131072/results.sha256" "$out/results.sha256"
fi
sha256sum -c "$root/tools.before.sha256"
