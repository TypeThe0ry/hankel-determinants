#!/bin/bash
# Parallel supervisor for the Shallit Problem 9 Codex chain (TT 12-09: maximum concurrency).
# K concurrent Codex lead branches (letters listed in parallel_active.txt), each in its own round dir
# /data/projects/math/scratch/r<N>_<branch>/, plus a merge lead (branch M) that runs whenever K branch
# rounds have finished since the last merge. Every branch loop has its own startup-hang guard,
# failed-round guard (rerun once), leftover guard (kills only processes whose cwd is under THAT round's dir),
# ledger lines (tagged with the branch), and auto-archive to the NAS.
# Code lives in pchain_lib.sh and is re-sourced every loop iteration (live reload); config files (max_leads, start_stagger_s,
# hang_threshold_s, parallel_active.txt, goal/directions/branches files) are re-read each round.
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
exec 9>"$BASE/.chain_120100.lock"
flock -n 9 || { echo "another chain holds the lock"; exit 1; }
echo $$ > "$BASE/CHAIN_PID"
trap 'if [ -f "$BASE/CHAIN_PID" ]; then mv --no-copy -T -- "$BASE/CHAIN_PID" "$BASE/CHAIN_PID.stopped.$$"; fi' EXIT
[ -f "$PLEDGER" ] || printf 'round\tbranch\tstart\tend\trc\tdir\tnonOK\tkilled\n' > "$PLEDGER"
if [ ! -f "$COUNTER" ]; then
  last=$(awk -F'\t' 'NR>1{r=$1}END{print r}' "$LEDGER")
  echo $((last+1)) > "$COUNTER"
fi
[ -f "$ACTIVE" ] || echo "A B C D" > "$ACTIVE"

GENFILE=$BASE/.gen_$$
touch "$GENFILE"
. "$BASE/pchain_lib.sh"

branch_loop() {
  local b=$1 prev1 prev2="" r dir fails=0 retried=0
  prev1=$(last_dir_of "$b")
  while true; do
    . "$BASE/pchain_lib.sh"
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
    . "$BASE/pchain_lib.sh"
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
