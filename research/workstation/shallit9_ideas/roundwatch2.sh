#!/bin/bash
# roundwatch2.sh: plain background watcher for the PARALLEL chain (no model calls).
# Events: new PLEDGER.tsv rows (a branch round finished), chain down, stop files, hang/failed/leftover events,
# new finished heavy jobs, /data < 25G. Signals are COALESCED: at most one ROUND_DONE_SIGNAL.txt per 20 min
# (events that arrive earlier are accumulated and reported in the next signal). SEQ keeps increasing.
B=/data/projects/math/shallit9_ideas
S=/data/projects/math/scratch
SIG=$B/ROUND_DONE_SIGNAL.txt
MINGAP=1200
cd "$B" || exit 1
seq=$(grep -m1 '^SEQ ' "$SIG" 2>/dev/null | awk '{print $2}'); seq=${seq:-0}
last_emit=0
sig_rows=$(wc -l < PLEDGER.tsv 2>/dev/null); sig_rows=${sig_rows:-1}
hd_prev=$(wc -l < $S/heavy_src/heavy_done.log 2>/dev/null); hd_prev=${hd_prev:-0}

state() {
  echo "R=$(wc -l < PLEDGER.tsv 2>/dev/null)"
  echo "H=$(grep -c 'startup hang' CHAIN_STATUS.md)"
  echo "LF=$(grep -c 'lost; rerun once' CHAIN_STATUS.md)"
  echo "LO=$(grep -c 'leftover pid' CHAIN_STATUS.md)"
  echo "STOP=$(ls CHAIN_STOP PSTOP CHAIN_STOPPED_BY_ROUND FINAL_RESULT* NEED_HUMAN* SOLVED_BY_OTHERS* 2>/dev/null | tr '\n' ' ')"
  p=$(cat CHAIN_PID 2>/dev/null); if [ -n "$p" ] && kill -0 "$p" 2>/dev/null; then echo "CH=alive"; else echo "CH=down"; fi
  f=$(df -BG --output=avail /data | tail -1 | tr -dc '0-9'); [ "${f:-99}" -lt 25 ] && echo "DISK=low"
  echo "HD=$(wc -l < $S/heavy_src/heavy_done.log 2>/dev/null)"
}

emit() {
  seq=$((seq+1))
  tmp=$SIG.tmp
  nrows=$(wc -l < PLEDGER.tsv)
  {
    echo "SEQ $seq"
    echo "time: $(date -Is)"
    echo "reason: $1"
    echo "supervisor: $(cat CHAIN_PID 2>/dev/null) $(ps -o etime= -p $(cat CHAIN_PID 2>/dev/null) 2>/dev/null | tr -d ' ') ; running Codex leads: $(ps -eo args | grep 'codex exec -m gpt-6.2-astra --sandbox' | grep -v grep | grep -vc 'timeout')"
    echo "active branches: $(cat parallel_active.txt 2>/dev/null)"
    echo "rounds finished since last signal:"
    if [ "$nrows" -gt "$sig_rows" ]; then
      tail -n $((nrows-sig_rows)) PLEDGER.tsv | while IFS=$'\t' read -r r br st en rc dir nonok killed; do
        sub=$(grep -c 'collab: SpawnAgent' "$dir/codex.err" 2>/dev/null)
        st1=$(grep -v '^#' "$dir/REPORT.md" 2>/dev/null | grep -v '^\s*$' | head -1 | cut -c1-240)
        echo "- r$r branch $br rc=$rc nonOK=$nonok killed=$killed subagents=$sub end=$en"
        echo "    $st1"
      done
    else echo "  (none)"; fi
    echo "stop/notify files: $(ls CHAIN_STOP PSTOP CHAIN_STOPPED_BY_ROUND FINAL_RESULT* NEED_HUMAN* SOLVED_BY_OTHERS* 2>/dev/null | tr '\n' ' ')"
    echo "hang events: $(grep -c 'startup hang' CHAIN_STATUS.md) ; reruns of lost rounds: $(grep -c 'lost; rerun once' CHAIN_STATUS.md) ; leftover kills: $(grep -c 'leftover pid' CHAIN_STATUS.md)"
    echo "heavy jobs finished since last signal:"
    n=$(wc -l < $S/heavy_src/heavy_done.log 2>/dev/null); n=${n:-0}
    if [ "$n" -gt "$hd_prev" ]; then tail -n $((n-hd_prev)) $S/heavy_src/heavy_done.log | cut -c1-140; else echo "  (none)"; fi
    echo "master route updated: $(stat -c %y MASTER_ROUTE.md 2>/dev/null | cut -c1-16)"
    echo "/data free: $(df -h /data | tail -1 | awk '{print $4}') ; RAM used: $(awk '/^MemTotal:/{t=$2}/^MemAvailable:/{a=$2}END{printf "%d%%", (t-a)*100/t}' /proc/meminfo)"
  } > "$tmp"
  mv "$tmp" "$SIG"
  sig_rows=$nrows
  hd_prev=$(wc -l < $S/heavy_src/heavy_done.log 2>/dev/null); hd_prev=${hd_prev:-0}
  last_emit=$(date +%s)
}

base=$(state); pending=""
while true; do
  sleep 30
  cur=$(state)
  if [ "$cur" != "$base" ]; then
    pending="$pending$(diff <(echo "$base") <(echo "$cur") | grep '^>' | tr '\n' ';')"
    base=$cur
  fi
  if [ -n "$pending" ] && [ $(( $(date +%s) - last_emit )) -ge "$MINGAP" ]; then
    emit "$pending"; pending=""
  fi
done
