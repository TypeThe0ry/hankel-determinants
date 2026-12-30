#!/bin/bash
# roundwatch.sh: plain background watcher (no model calls). Blocks until a chain event, then writes
# ROUND_DONE_SIGNAL.txt (atomically, with an increasing SEQ) and re-arms itself, forever.
# Events: a new CODEX_LEDGER.tsv line (round finished), chain process gone, a stop file, a startup-hang
# event in CHAIN_STATUS.md, or /data free < 25G, or new finished heavy jobs.
# Usage: roundwatch.sh [--emit-now]
B=/data/projects/math/shallit9_ideas
S=/data/projects/math/scratch
SIG=$B/ROUND_DONE_SIGNAL.txt
cd "$B" || exit 1
[ -f "$SIG" ] && seq=$(grep -m1 '^SEQ ' "$SIG" | awk '{print $2}') || seq=0
seq=${seq:-0}

state() {  # fingerprint of everything we watch except heavy jobs
  echo "L=$(wc -l < CODEX_LEDGER.tsv)"
  echo "H=$(grep -c 'startup hang detected' CHAIN_STATUS.md)"
  echo "STOP=$(ls CHAIN_STOP CHAIN_STALLED* CHAIN_STOPPED_BY_ROUND CHAIN_DEADLINE_REACHED FINAL_RESULT* NEED_HUMAN* SOLVED_BY_OTHERS* 2>/dev/null | tr '\n' ' ')"
  p=$(cat CHAIN_PID 2>/dev/null); if [ -n "$p" ] && kill -0 "$p" 2>/dev/null; then echo "CH=alive"; else echo "CH=down"; fi
  f=$(df -BG --output=avail /data | tail -1 | tr -dc '0-9'); [ "${f:-99}" -lt 25 ] && echo "DISK=low"
  echo "HD=$(wc -l < $S/heavy_src/heavy_done.log 2>/dev/null)"
}

emit() {
  reason=$1
  seq=$((seq+1))
  last=$(awk -F'\t' 'NR>1{r=$1;rc=$4;st=$2;en=$3;nonok=$6}END{print r"\t"rc"\t"en"\t"nonok}' CODEX_LEDGER.tsv)
  r=$(echo "$last" | cut -f1); rc=$(echo "$last" | cut -f2); en=$(echo "$last" | cut -f3); nonok=$(echo "$last" | cut -f4)
  d=$S/s9codex_r$r
  tmp=$SIG.tmp
  {
    echo "SEQ $seq"
    echo "time: $(date -Is)"
    echo "reason: $reason"
    echo "last finished round: $r rc=$rc end=$en manifest_nonOK=$nonok"
    echo "chain: $( [ -f CHAIN_PID ] && ps -o pid=,etime= -p $(cat CHAIN_PID) 2>/dev/null | tr -s ' ' || echo down ) ; running codex: $(ps -eo etime,args | grep 'codex exec -m gpt-6.2-astra --sandbox' | grep -v grep | awk '{print $1}' | head -1)"
    echo "route headline:"
    if [ -f "$d/ROUTE.md" ]; then grep -v '^#' "$d/ROUTE.md" | grep -v '^\s*$' | grep -v '^|' | head -2 | cut -c1-400; else echo "  (no ROUTE.md in $d)"; fi
    echo "report status:"
    if [ -f "$d/REPORT.md" ]; then grep -v '^#' "$d/REPORT.md" | grep -v '^\s*$' | head -1 | cut -c1-400; else echo "  (no REPORT.md)"; fi
    echo "subagents spawned: $(grep -c 'collab: SpawnAgent' "$d/codex.err" 2>/dev/null)"
    echo "stop/notify files: $(ls CHAIN_STOP CHAIN_STALLED* CHAIN_STOPPED_BY_ROUND FINAL_RESULT* NEED_HUMAN* SOLVED_BY_OTHERS* 2>/dev/null | tr '\n' ' ') $(ls $d/FINAL_RESULT.md $d/NEED_HUMAN.md $d/SOLVED_BY_OTHERS.md 2>/dev/null | tr '\n' ' ')"
    echo "hang events total: $(grep -c 'startup hang detected' CHAIN_STATUS.md)"
    echo "heavy jobs finished since last signal:"
    n=$(wc -l < $S/heavy_src/heavy_done.log 2>/dev/null); n=${n:-0}
    if [ "$n" -gt "${hd_prev:-0}" ]; then tail -n $((n-${hd_prev:-0})) $S/heavy_src/heavy_done.log | cut -c1-140; else echo "  (none)"; fi
    echo "/data free: $(df -h /data | tail -1 | awk '{print $4}')"
  } > "$tmp"
  mv "$tmp" "$SIG"
  hd_prev=$(wc -l < $S/heavy_src/heavy_done.log 2>/dev/null)
}

hd_prev=$(wc -l < $S/heavy_src/heavy_done.log 2>/dev/null)
if [ "${1:-}" = "--emit-now" ]; then emit "emit-now test"; exit 0; fi
base=$(state)
while true; do
  sleep 30
  cur=$(state)
  if [ "$cur" != "$base" ]; then
    # reason = first differing key
    reason=$(diff <(echo "$base") <(echo "$cur") | grep '^>' | head -3 | tr '\n' ';')
    emit "$reason"
    base=$(state)
  fi
done
