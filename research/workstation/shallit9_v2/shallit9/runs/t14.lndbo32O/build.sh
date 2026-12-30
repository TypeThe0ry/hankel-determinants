#!/usr/bin/env bash
set -euo pipefail
run=$(cd -- "$(dirname -- "$0")" && pwd)
cd "$run/../../lean"
export PATH=$PATH:/root/.elan/bin
export LEAN_NUM_THREADS=24
start=$SECONDS
mark() { printf '%(%FT%T%z)T %s\n' -1 "$*"; }
finish() {
    local rc=$?
    mark "exit=$rc elapsed_seconds=$((SECONDS-start))" \
      | tee "$run/result.tmp"
    mv "$run/result.tmp" "$run/result"
}
trap finish EXIT
sample() {
    printf 'time\tstage\tlean_processes\tlean_rss_kib\tgroup_rss_kib\tavailable_kib\tswap_free_kib\tdata_free_kib\n'
    while kill -0 "$$" 2>/dev/null; do
        printf '%(%FT%T%z)T\t%s\t' -1 "$(cat "$run/stage" 2>/dev/null || printf starting)"
        ps -eo pgid=,comm=,rss= | awk -v pgid="$$" '$1==pgid {all+=$3; if($2=="lean"){count++; lean+=$3}} END {printf "%d\t%d\t%d\t", count, lean, all}'
        awk '/^MemAvailable:/ {available=$2} /^SwapFree:/ {swap=$2} END {printf "%d\t%d\t",available,swap}' /proc/meminfo
        df -Pk . | awk 'NR==2 {print $4}'
        sleep 30
    done
}
sample >"$run/memory.tsv" &
run_stage() {
    local label=$1
    shift
    printf '%s\n' "$label" > "$run/stage"
    mark "start $label ($*)"
    /usr/bin/time -o "$run/$label.time" -f 'wall_seconds=%e peak_process_rss_kib=%M exit=%x' \
      "$@" >"$run/$label.log" 2>&1
    mark "done $label $(tail -n 1 "$run/$label.time")"
}
wait_for() {
    until [[ -s "$1" ]]; do
        if [[ -s "$run/generate.log" ]] && rg -q 'generation_wall=.*exit=[1-9]' "$run/generate.log"; then
            cat "$run/generate.log" >&2
            return 1
        fi
        sleep 5
    done
}
for range in 97:97 98:100 101:104 105:108 109:112 113:116 117:120 121:124 125:128; do
    lo=${range%:*} hi=${range#*:}
    wait_for "ShallitOP9/Cert/WindowRange5/N$hi.lean"
    targets=()
    for ((n=lo; n<=hi; n++)); do targets+=("+ShallitOP9.Cert.WindowRange5.N$n:olean"); done
    run_stage "n$lo-$hi" lake --fail-fast --no-cache --no-ansi --log-level=error build "${targets[@]}"
done
wait_for ShallitOP9/Window5.lean
run_stage window5 lake --fail-fast --no-cache --no-ansi --log-level=error build +ShallitOP9.Window5:olean
run_stage axioms lake env lean "$run/Axioms.lean"
python3 - "$run/axioms.log" <<'PY'
import re
import sys
from pathlib import Path
text = Path(sys.argv[1]).read_text()
match = re.search(r"'ShallitOP9\.hankel_det_ne_zero_all_k_le128' depends on axioms: \[([^\]]*)\]", text)
expected = {'propext', 'Classical.choice', 'Quot.sound'}
if match is None or {name.strip() for name in match[1].split(',')} != expected:
    raise SystemExit(f'Unexpected axiom report: {text}')
print(text, end='')
PY
