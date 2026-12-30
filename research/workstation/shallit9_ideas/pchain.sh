#!/bin/bash
# Parallel supervisor for the Shallit Problem 9 Codex chain (TT 12-09: maximum concurrency).
# K concurrent Codex lead branches (letters listed in parallel_active.txt), each in its own round dir
# /data/projects/math/scratch/r<N>_<branch>/, plus a merge lead (branch M) that runs whenever K branch
# rounds have finished since the last merge. Every branch loop has its own startup-hang guard,
# failed-round guard (rerun once), leftover guard (kills only processes whose cwd is under THAT round's dir),
# ledger lines (tagged with the branch), and auto-archive to the NAS.
# Stops only on: CHAIN_STOP, .handoff_pending (handoffs), PSTOP, a round's FINAL_RESULT/NEED_HUMAN/SOLVED_BY_OTHERS.
set -u
BASE=/data/projects/math/shallit9_ideas
S=/data/projects/math/scratch
GOAL=$BASE/CODEX_GOAL_20261207.md
LEDGER=$BASE/CODEX_LEDGER.tsv
PLEDGER=$BASE/PLEDGER.tsv
STATUS=$BASE/CHAIN_STATUS.md
ACTIVE=$BASE/parallel_active.txt
BRANCHES=$BASE/BRANCHES.md
MASTER_DIR=$BASE/MASTER_DIRECTIONS.md
MASTER_ROUTE=$BASE/MASTER_ROUTE.md
COUNTER=$BASE/.round_counter
INIT_PREV=${INIT_PREV:-/data/projects/math/scratch/s9codex_r103}
cd "$BASE" || exit 1
exec 9>"$BASE/.chain.lock"
flock -n 9 || { echo "another chain holds the lock"; exit 1; }
echo $$ > "$BASE/CHAIN_PID"
trap 'if [ -f "$BASE/CHAIN_PID" ]; then mv --no-copy -T -- "$BASE/CHAIN_PID" "$BASE/CHAIN_PID.stopped.$$"; fi' EXIT
[ -f "$PLEDGER" ] || printf 'round\tbranch\tstart\tend\trc\tdir\tnonOK\tkilled\n' > "$PLEDGER"
if [ ! -f "$COUNTER" ]; then
  last=$(awk -F'\t' 'NR>1{r=$1}END{print r}' "$LEDGER")
  echo $((last+1)) > "$COUNTER"
fi
[ -f "$ACTIVE" ] || echo "A B C D" > "$ACTIVE"

next_round() { ( flock 8; n=$(cat "$COUNTER"); echo $((n+1)) > "$COUNTER"; echo "$n" ) 8>>"$COUNTER.lock"; }
should_stop() {
  [ -e "$BASE/CHAIN_STOP" ] || [ -e "$BASE/.handoff_pending" ] || [ -e "$BASE/PSTOP" ] || [ -e "$BASE/CHAIN_STOPPED_BY_ROUND" ]
}
log() { echo "$(date -Is) $*" >> "$STATUS"; }

find_left() {  # $1 = round dir
  local dir=$1 p pid c
  for p in /proc/[0-9]*; do
    pid=${p#/proc/}
    c=$(readlink "$p/cwd" 2>/dev/null)
    case "$c" in "$dir"|"$dir"/*) echo "$pid"; continue;; esac
    tr '\0' ' ' < "$p/cmdline" 2>/dev/null | grep -qF -- "--command-cwd $dir" && echo "$pid"
  done
}
resources_ok() {
  local free used
  free=$(df -BG --output=avail /data | tail -1 | tr -dc '0-9')
  [ "${free:-0}" -ge 25 ] || return 1
  used=$(awk '/^MemTotal:/{t=$2}/^MemAvailable:/{a=$2}END{printf "%d", (t-a)*100/t}' /proc/meminfo)
  [ "${used:-0}" -lt 85 ] || return 1
  return 0
}
is_active() { tr ' ' '\n' < "$ACTIVE" | grep -qx "$1"; }

last_dir_of() {  # latest existing round dir of branch $1 from PLEDGER, else INIT_PREV
  local d
  for d in $(awk -F'\t' -v b="$1" 'NR>1&&$2==b{print $6}' "$PLEDGER" | tac); do [ -d "$d" ] && { echo "$d"; return; }; done
  echo "$INIT_PREV"
}
# run_round <branch> <round> <dir> <prev dir> <extra header text file or empty>
# sets globals: rc hang failed killed leftover
run_round() {
  local b=$1 r=$2 dir=$3 prev=$4 extra=$5 cpid age ex lp left2 pid
  SKIPPED=0
  mkdir -p "$dir"
  {
    cat "$GOAL"
    printf '\n\n---\n# ROUND %s HEADER (branch %s, written by pchain.sh)\n\n' "$r" "$b"
    printf 'This is round %s, branch %s, of the PARALLEL goal chain. Your directory (write only here): %s\n' "$r" "$b" "$dir"
    printf 'Your own previous round directory (read first: REPORT.md, ROUTE.md, STATE_OF_PROOF.md, PROOFS.md): %s\n' "$prev"
    printf 'Other branches run CONCURRENTLY in sibling directories %s/r*_*: read them freely, never write there.\n' "$S"
    printf 'Master files: directions %s ; master route %s ; branch assignments %s (read the section for your branch).\n' "$MASTER_DIR" "$MASTER_ROUTE" "$BRANCHES"
    printf 'Chain log: %s ; ledger: %s\n' "$STATUS" "$LEDGER"
    printf 'Write temporary data only under %s/tmp and keep it bounded.\n' "$dir"
    printf 'ROLE: you are the LEAD/strategist (model gpt-6.2-astra). Delegate to 20 or more concurrent subagents running model gpt-6.2-sol (set the spawn tool model parameter to gpt-6.2-sol on EVERY spawn; there is no cap besides API rate limits: on a rate-limit error back off and keep going). Run your own compute niced (nice -n 10). Write REPORT.md (with a Panel calls table), ROUTE.md and STATE_OF_PROOF.md in your directory, then SHA256SUMS last.\n'
    printf '\n## Your branch (%s) assignment\n\n' "$b"
    awk -v b="$b" '$0 ~ "^## Branch " b "( |$)"{f=1;print;next} /^## Branch /{f=0} f' "$BRANCHES"
    [ -n "$extra" ] && [ -f "$extra" ] && cat "$extra"
    printf '\nRound start (SGT): %s. Your budget ends at about %s.\n' "$(date '+%F %H:%M')" "$(date -d '+90 minutes' '+%F %H:%M')"
  } > "$dir/prompt.md"
  out=$BASE/codex_round${r}_${b}_$(date +%Y%m%d).md
  start=$(date -Is); t0=$(date +%s)
  # concurrency cap (file max_leads, default 5): take a free slot lock, wait while all are busy
  cap=$(cat "$BASE/max_leads" 2>/dev/null || echo 5); slot=0
  while [ "$slot" = 0 ]; do
    for i in $(seq 1 "$cap"); do
      exec {sfd}>"$BASE/.slot_$i"
      if flock -n "$sfd"; then slot=$i; break; else exec {sfd}>&-; fi
    done
    [ "$slot" = 0 ] && { should_stop && { SKIPPED=1; return 0; }; sleep 20; }
  done
  # stagger Codex starts: at least start_stagger_s seconds (default 90) between any two session starts
  ( flock 7; last=$(cat "$BASE/.last_start" 2>/dev/null || echo 0); now=$(date +%s); st=$(cat "$BASE/start_stagger_s" 2>/dev/null || echo 90); w=$((last+st-now)); [ "$w" -gt 0 ] && sleep "$w"; date +%s > "$BASE/.last_start" ) 7>"$BASE/.start_lock"
  log "round $r branch $b start dir=$dir"
  ( cd "$dir" && nice -n 10 timeout --kill-after=60 5700 codex exec -m gpt-6.2-astra --sandbox workspace-write --skip-git-repo-check -C "$dir" - < "$dir/prompt.md" > "$out" 2> "$dir/codex.err" ) &
  cpid=$!
  hang=0
  while kill -0 "$cpid" 2>/dev/null; do
    sleep 30
    age=$(( $(date +%s) - $(stat -c %Y "$dir/codex.err" 2>/dev/null || date +%s) ))
    ex=$(ls -A "$dir" 2>/dev/null | grep -vxE 'prompt.md|codex.err' | wc -l)
    thr=$(cat "$BASE/hang_threshold_s" 2>/dev/null || echo 480)
    if [ "$age" -ge "$thr" ] && [ "$ex" -eq 0 ]; then
      hang=1; log "round $r branch $b startup hang (codex.err idle ${age}s, no output files): terminating Codex"
      pkill -TERM -P "$cpid" 2>/dev/null; break
    fi
  done
  wait "$cpid"; rc=$?
  exec {sfd}>&-
  end=$(date -Is)
  echo "$rc" > "$dir/rc.txt"
  killed=0; leftover=0
  lp=$(find_left "$dir")
  if [ -n "$lp" ]; then
    for pid in $lp; do log "round $r branch $b leftover pid=$pid ($(tr '\0' ' ' < /proc/$pid/cmdline 2>/dev/null | cut -c1-70)): SIGTERM"; kill -TERM "$pid" 2>/dev/null && killed=$((killed+1)); done
    sleep 20
    for pid in $(find_left "$dir"); do log "round $r branch $b leftover pid=$pid survived SIGTERM: SIGKILL"; kill -KILL "$pid" 2>/dev/null; done
    sleep 3
    left2=$(find_left "$dir")
    [ -n "$left2" ] && { log "round $r branch $b leftovers remain after SIGKILL: $left2"; leftover=1; }
  fi
  nonok=NA
  [ -f "$dir/SHA256SUMS" ] && nonok=$(cd "$dir" && sha256sum -c SHA256SUMS 2>&1 | grep -vc ': OK')
  failed=0
  [ ! -f "$dir/REPORT.md" ] && [ ! -f "$dir/ROUTE.md" ] && failed=1
  {
    printf '\n## Round %s branch %s (%s -> %s, rc=%s, %ss)\n' "$r" "$b" "$start" "$end" "$rc" "$(( $(date +%s) - t0 ))"
    printf 'dir: %s ; manifest non-OK: %s ; leftovers killed: %s ; failed(no REPORT/ROUTE): %s\n\n' "$dir" "$nonok" "$killed" "$failed"
    printf 'Codex final message (first 40 lines):\n\n'
    head -40 "$out" | sed 's/^/> /'
    printf '\n'
  } >> "$STATUS"
  RC=$rc; HANG=$hang; FAILED=$failed; START=$start; END=$end; NONOK=$nonok; KILLED=$killed; LEFTOVER=$leftover; OUT=$out
}

record() {  # $1 round $2 branch $3 dir
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$START" "$END" "$RC" "$3" "$NONOK" "$KILLED" >> "$PLEDGER"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$START" "$END" "$RC" "$3" "$NONOK" "$KILLED" "$OUT" >> "$LEDGER"
}
stop_files() {  # $1 dir
  local f
  for f in FINAL_RESULT.md NEED_HUMAN.md SOLVED_BY_OTHERS.md; do
    if [ -f "$1/$f" ]; then log "round dir $1 wrote $f -> all branches stop"; touch "$BASE/CHAIN_STOPPED_BY_ROUND"; return 0; fi
  done
  return 1
}

branch_loop() {
  local b=$1 prev1 prev2="" r dir fails=0 retried=0
  prev1=$(last_dir_of "$b")
  while true; do
    should_stop && { log "branch $b exits (stop/handoff flag)"; return; }
    if ! is_active "$b"; then sleep 60; continue; fi
    if ! resources_ok; then log "branch $b waiting: disk<25G or RAM>=85%"; sleep 180; continue; fi
    r=$(next_round); dir=$S/r${r}_$b
    run_round "$b" "$r" "$dir" "$prev1" ""
    [ "${SKIPPED:-0}" = 1 ] && { log "branch $b exits (stop flag while waiting for a lead slot)"; return; }
    record "$r" "$b" "$dir"
    stop_files "$dir" && return
    if { [ "$HANG" = 1 ] || [ "$FAILED" = 1 ]; } && [ "$retried" = 0 ]; then
      retried=1; fails=$((fails+1))
      mv "$dir" "${dir}_failed_$(date +%H%M)" && log "branch $b round $r lost; rerun once (old dir kept as ${dir}_failed_*)"
      sleep $((60*fails)); continue
    fi
    retried=0
    [ "$FAILED" = 1 ] && { fails=$((fails+1)); sleep $((60*fails)); } || fails=0
    [ "$LEFTOVER" = 1 ] && { log "branch $b stops: unkillable leftovers"; return; }
    [ -n "$prev2" ] && [ -d "$prev2" ] && "$BASE/archive_round.sh" "$prev2" delete >> "$STATUS" 2>&1
    [ -d "$dir" ] && "$BASE/archive_round.sh" "$dir" keep >> "$STATUS" 2>&1
    prev2=$prev1; prev1=$dir
  done
}

merge_loop() {
  local prev1 r dir seen=0 n k lastmerge=0 xf
  prev1=$(last_dir_of M)
  while true; do
    should_stop && { log "merge loop exits"; return; }
    k=$(tr ' ' '\n' < "$ACTIVE" | grep -c .)
    n=$(awk -F'\t' 'NR>1&&$2!="M"{c++}END{print c+0}' "$PLEDGER")
    if [ $((n-lastmerge)) -lt "$k" ] || ! resources_ok; then sleep 120; continue; fi
    r=$(next_round); dir=$S/r${r}_M
    xf=$dir.extra; mkdir -p "$dir"
    {
      printf '\n## MERGE round assignment\n\nYou are the MERGE lead. Read the REPORT.md / ROUTE.md / STATE_OF_PROOF.md of every branch round finished since the last merge (see %s, last %s rows, branch != M), compare the branches, and write (1) a merged ROUTE.md and STATE_OF_PROOF.md in your directory, (2) MERGED_DIRECTIONS.md in your directory: the next concrete assignment for each active branch (what to continue, what is dead, what to try). The supervisor copies your ROUTE.md to %s for the branches to read. Do not edit MASTER_DIRECTIONS.md (that is the Claude master'"'"'s file).\n' "$PLEDGER" "$k" "$MASTER_ROUTE"
    } > "$xf"
    run_round M "$r" "$dir" "$prev1" "$xf"
    [ "${SKIPPED:-0}" = 1 ] && { log "merge loop exits (stop flag while waiting for a lead slot)"; return; }
    record "$r" M "$dir"
    stop_files "$dir" && return
    if [ -f "$dir/ROUTE.md" ]; then cp -p "$dir/ROUTE.md" "$MASTER_ROUTE.tmp" && mv "$MASTER_ROUTE.tmp" "$MASTER_ROUTE"; fi
    [ -f "$dir/MERGED_DIRECTIONS.md" ] && cp -p "$dir/MERGED_DIRECTIONS.md" "$BASE/MERGED_DIRECTIONS.md"
    lastmerge=$(awk -F'\t' 'NR>1&&$2!="M"{c++}END{print c+0}' "$PLEDGER")
    prev1=$dir
  done
}

log "parallel supervisor start (PID $$), active branches: $(cat "$ACTIVE"), first round number $(cat "$COUNTER")"
for b in A B C D E F; do ( branch_loop "$b" ) & sleep 20; done
( merge_loop ) &
wait
log "parallel supervisor: all loops ended"
