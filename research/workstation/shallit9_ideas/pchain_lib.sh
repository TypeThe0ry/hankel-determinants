#!/bin/bash
# pchain_lib.sh: functions of the parallel supervisor. Re-sourced at the start of EVERY loop iteration,
# so edits here apply to the next round of every branch without restarting the supervisor.
next_round() { ( flock 8; n=$(cat "$COUNTER"); echo $((n+1)) > "$COUNTER"; echo "$n" ) 8>>"$COUNTER.lock"; }
should_stop() {
  [ -e "$BASE/CHAIN_STOP" ] || [ -e "$BASE/PSTOP" ] || [ -e "$BASE/CHAIN_STOPPED_BY_ROUND" ] && return 0
  # a handoff request only stops loops that started BEFORE it (loops of a newer supervisor ignore an older request)
  [ -e "$BASE/.handoff_pending" ] && [ "$BASE/.handoff_pending" -nt "${GENFILE:-/nonexistent}" ] && return 0
  return 1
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
quota_ok() {  # while $BASE/.quota_blocked exists, probe codex at most every 30 min; no rounds until it succeeds
  local f="$BASE/.quota_blocked" now m out rc
  [ -e "$f" ] || return 0
  now=$(date +%s); m=$(stat -c %Y "$f" 2>/dev/null || echo 0)
  [ $((now-m)) -ge 1800 ] || return 1
  mkdir "$BASE/.quota_probe.lock" 2>/dev/null || return 1
  touch "$f"
  out=$(echo 'Reply OK only.' | timeout 150 codex exec -m gpt-6.3-astra --skip-git-repo-check -s read-only -C /tmp - 2>&1); rc=$?
  rmdir "$BASE/.quota_probe.lock" 2>/dev/null
  if [ $rc -eq 0 ] && ! echo "$out" | grep -qi "usage limit"; then
    rm -f "$f"; echo 2 > "$BASE/max_leads"; log "quota probe OK: rounds resume, max_leads=2"; return 0
  fi
  log "quota probe failed (rc=$rc); next probe in 30 min"; return 1
}
resources_ok() {
  quota_ok || return 1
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
sweep_failed() {  # archive (verified) and delete finished failed/hung round dirs; archive_round.sh refuses busy dirs
  local d
  for d in "$S"/r*_failed_* "$S"/r*_hung_*; do
    [ -d "$d" ] || continue
    "$BASE/archive_round.sh" "$d" delete >> "$STATUS" 2>&1
  done
}
# run_round <branch> <round> <dir> <prev dir> <extra header text file or empty>
# sets globals: rc hang failed killed leftover
run_round() {
  local b=$1 r=$2 dir=$3 prev=$4 extra=$5 cpid age ex lp left2 pid
  SKIPPED=0
  local LEADM; LEADM=$(awk -v b="$b" '$1==b{print $2}' "$BASE/role_models.txt" 2>/dev/null | head -1); [ -n "$LEADM" ] || LEADM=gpt-6.3-astra; local LEADE; LEADE=$(awk -v b="$b" '$1==b{print $3}' "$BASE/role_models.txt" 2>/dev/null | head -1); [ -n "$LEADE" ] || LEADE=medium
  mkdir -p "$dir"
  {
    cat "$GOAL"
    printf '\n\n---\n# ROUND %s HEADER (branch %s, written by pchain.sh)\n\n' "$r" "$b"
    printf 'This is round %s, branch %s, of the PARALLEL goal chain. Your directory (write only here): %s\n' "$r" "$b" "$dir"
    printf 'Your own previous round directory (read first: REPORT.md, ROUTE.md, STATE_OF_PROOF.md, PROOFS.md): %s\n' "$prev"
    printf 'Other branches run CONCURRENTLY in sibling directories %s/r*_*: read them freely, never write there.\n' "$S"
    printf 'Optional background (not binding): master route %s ; directions history %s ; branch history %s.\n' "$MASTER_ROUTE" "$BASE/MASTER_DIRECTIONS_HISTORY.md" "$BASE/BRANCHES_HISTORY.md"
    printf 'Chain log: %s ; ledger: %s\n' "$STATUS" "$LEDGER"
    printf 'Write temporary data only under %s/tmp and keep it bounded.\n' "$dir"
    printf 'ROLE: you are the lead (model %s). You decide the method, route, subagents (model gpt-6.3-astra only, set explicitly on every spawn) and round organisation yourself. Run your own compute niced (nice -n 10). Write REPORT.md, ROUTE.md and STATE_OF_PROOF.md in your directory, then SHA256SUMS last.\n' "$LEADM"
    [ -n "$extra" ] && [ -f "$extra" ] && cat "$extra"
    printf '\nRound start (SGT): %s. Your budget ends at about %s.\n' "$(date '+%F %H:%M')" "$(date -d '+90 minutes' '+%F %H:%M')"
  } > "$dir/prompt.md"
  out=$BASE/codex_round${r}_${b}_$(date +%Y%m%d).md
  start=$(date -Is); t0=$(date +%s)
  # concurrency cap (file max_leads, default 5): take a free slot lock; waiting loops are served oldest-first
  # (a ticket file .wait_<branch> holds "<enqueue epoch> <pid>"; tickets of dead pids are ignored)
  cap=$(cat "$BASE/max_leads" 2>/dev/null || echo 5); slot=0
  mywait="$BASE/.wait_${b}"; echo "$(date +%s) $BASHPID" > "$mywait"
  while [ "$slot" = 0 ]; do
    myt=$(cut -d' ' -f1 "$mywait"); oldest=1
    for w in "$BASE"/.wait_*; do
      [ -f "$w" ] && [ "$w" != "$mywait" ] || continue
      wt=$(cut -d' ' -f1 "$w"); wp=$(cut -d' ' -f2 "$w")
      kill -0 "$wp" 2>/dev/null || { rm -f "$w"; continue; }
      [ "${wt:-0}" -lt "$myt" ] && oldest=0
    done
    if [ "$oldest" = 1 ]; then
      for i in $(seq 1 "$cap"); do
        exec {sfd}>"$BASE/.slot_$i"
        if flock -n "$sfd"; then slot=$i; break; else exec {sfd}>&-; fi
      done
    fi
    [ "$slot" = 0 ] && { should_stop && { rm -f "$mywait"; SKIPPED=1; return 0; }; sleep 8; }
  done
  rm -f "$mywait"
  # stagger Codex starts: at least start_stagger_s seconds (default 90) between any two session starts
  ( flock 7; last=$(cat "$BASE/.last_start" 2>/dev/null || echo 0); now=$(date +%s); st=$(cat "$BASE/start_stagger_s" 2>/dev/null || echo 90); w=$((last+st-now)); [ "$w" -gt 0 ] && sleep "$w"; date +%s > "$BASE/.last_start" ) 7>"$BASE/.start_lock"
  log "round $r branch $b start dir=$dir"
  ( cd "$dir" && nice -n 10 timeout --kill-after=60 5700 codex exec -m "$LEADM" -c model_reasoning_effort="$LEADE" --sandbox workspace-write --skip-git-repo-check -C "$dir" - < "$dir/prompt.md" > "$out" 2> "$dir/codex.err" ) &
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
  if [ "$rc" -ne 0 ] && grep -qi "hit your usage limit" "$dir/codex.err" 2>/dev/null; then touch "$BASE/.quota_blocked"; echo 1 > "$BASE/max_leads"; log "round $r hit Codex usage limit: .quota_blocked set, max_leads=1, probing every 30 min"; fi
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

