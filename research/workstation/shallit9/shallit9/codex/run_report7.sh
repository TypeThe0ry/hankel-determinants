#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
threads=${1:-32}
n=${2:-131072}
run=$(mktemp -d "$PWD/codex/report7/replay.XXXXXX")
export TMPDIR="$run"
mkdir -p "$run"/{main,audit,zero-test}
find tools -type f -print0 | sort -z | xargs -0 sha256sum > "$run/tools.before.sha256"
g++ -O3 -march=native -fopenmp -std=c++20 codex/report7/qd.cpp -o "$run/qd" -lgmpxx -lgmp
g++ -O3 -std=c++20 codex/report7/factors.cpp -o "$run/factors"
"$run/qd" 20 "$threads" "$run/audit" audit > "$run/audit/run.log"
"$run/qd" 4 "$threads" "$run/zero-test" zero-test > "$run/zero-test/run.log"
python -B codex/report7/blocks.py > "$run/blocks.json"
"$run/factors" "$n" > "$run/main/factors.tsv" 2> "$run/main/factors.log"
env OMP_PLACES=cores OMP_PROC_BIND=spread OMP_WAIT_POLICY=ACTIVE /usr/bin/time \
  -o "$run/main/timing.log" -f 'wall=%e user=%U sys=%S exit=%x' \
  "$run/qd" "$n" "$threads" "$run/main" > "$run/main/run.log"
if [[ $n == 131072 ]]; then
  python -B codex/report7/compare.py "$run/main" > "$run/main/compare.log"
  python -B codex/report7/join.py "$run/main" >> "$run/main/compare.log"
fi
find tools -type f -print0 | sort -z | xargs -0 sha256sum > "$run/tools.after.sha256"
cmp "$run/tools.before.sha256" "$run/tools.after.sha256"
printf '%s\n' "$run"
