#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
export TMPDIR="$PWD/codex"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-12}"
export PYTHONDONTWRITEBYTECODE=1
python3 -B tools/test_tools.py >codex/tools_test2.log
g++ -O3 -march=native -std=c++20 -fopenmp -Wall -Wextra -Werror \
    codex/valuation_wall.cpp -lgmpxx -lgmp -o codex/valuation_wall

build_rectangle() {
    local n=$1 hi=$2 lo=$3 tag="n${1}_k${2}"
    local flags=()
    if ((lo)); then tag="n${n}_k${lo}-${hi}"; fi
    if [[ $tag == n513_k4096 ]]; then flags+=(--main --factor); fi
    { time codex/valuation_wall "$n" "$hi" "$lo" 2>"codex/valuation_${tag}.log" \
        | gzip -1n >"codex/candidate_${tag}.tsv.gz"; } 2>"codex/timing_${tag}.log"
    mv -- "codex/candidate_${tag}.tsv.gz" "codex/hankel_${tag}.tsv.gz"
    python3 -B codex/analyze_valuations.py "$n" "$hi" --kmin "$lo" "${flags[@]}" \
        | tee "codex/analysis_${tag}.log"
}

build_rectangle 64 512 0
build_rectangle 257 4096 0
build_rectangle 513 4096 0
build_rectangle 1025 512 0
build_rectangle 1026 1026 1022
build_rectangle 2050 2050 2046
python3 -B codex/check_valuation_wall.py | tee codex/verification2.log
