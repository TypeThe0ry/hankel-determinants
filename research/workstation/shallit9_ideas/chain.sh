#!/bin/bash
# Supervisor for the Shallit Problem 9 Codex goal chain (rounds 56 onward).
# Runs ONE Codex round at a time (no overlap), 90 min each, until a stop condition.
# Started by the workstation Claude session on 2026-12-07 at the coordinator's request
# (user TT handed the whole task to Codex as a goal until Wednesday afternoon SGT).
#
# Stop conditions: file $BASE/CHAIN_STOP; a round writes FINAL_RESULT.md / NEED_HUMAN.md /
# SOLVED_BY_OTHERS.md in its own directory; deadline passed; /data low on space; 4 consecutive
# failed (very short) rounds.
#
# The round owns cleanup of its recorded helper PIDs. The supervisor reports any
# remaining process in the closed round and stops before starting another.
set -u
BASE=/data/projects/math/shallit9_ideas
GOAL=$BASE/CODEX_GOAL_20261207.md
LEDGER=$BASE/CODEX_LEDGER.tsv
STATUS=$BASE/CHAIN_STATUS.md
DEADLINE=4102444800   # TT 12-09: no deadline (year 2100); the chain stops only on stop files / disk guard / round stop files
PREV=/data/projects/math/scratch/s9codex_r100
FIRST=101
cd "$BASE" || exit 1
exec 9>"$BASE/.chain.lock"
flock -n 9 || { echo "another chain.sh holds the lock"; exit 1; }
echo $$ > "$BASE/CHAIN_PID"
trap 'if [ -f "$BASE/CHAIN_PID" ]; then mv --no-copy -T -- "$BASE/CHAIN_PID" "$BASE/CHAIN_PID.stopped.$$"; fi' EXIT
[ -f "$LEDGER" ] || printf 'round\tstart\tend\trc\tdir\tmanifest_nonOK\tstray_killed\toutput\n' > "$LEDGER"
[ -f "$STATUS" ] || printf '# Shallit P9 Codex chain status (appended by chain.sh)\n\nGoal: %s\n\n' "$GOAL" > "$STATUS"
short=0
r=$FIRST
while true; do
  [ -f "$BASE/CHAIN_STOP" ] && { echo "$(date -Is) CHAIN_STOP file" >> "$STATUS"; break; }
  [ -f "$BASE/.handoff_pending" ] && { echo "$(date -Is) handoff requested (.handoff_pending), chain exits for restart" >> "$STATUS"; break; }
  if [ "$(date +%s)" -ge "$DEADLINE" ]; then echo "$(date -Is) deadline reached, chain ends" >> "$STATUS"; touch "$BASE/CHAIN_DEADLINE_REACHED"; break; fi
  free_gb=$(df -BG --output=avail /data | tail -1 | tr -dc '0-9')
  if [ "${free_gb:-0}" -lt 20 ]; then echo "$(date -Is) /data free ${free_gb}G < 20G, chain stalls" >> "$STATUS"; touch "$BASE/CHAIN_STALLED_DISK"; break; fi
  # no overlap: wait (up to 20 min) until no process has its cwd under another round directory
  waited=0
  while :; do
    busy=0
    for p in /proc/[0-9]*; do c=$(readlink "$p/cwd" 2>/dev/null); case "$c" in /data/projects/math/scratch/s9codex_*) busy=1; break;; esac; done
    [ "$busy" = 0 ] && break
    sleep 30; waited=$((waited+30)); [ "$waited" -ge 1200 ] && break
  done
  if [ "$busy" = 1 ]; then echo "$(date -Is) round directory still busy, chain stopped" >> "$STATUS"; break; fi
  dir=/data/projects/math/scratch/s9codex_r$r
  out=$BASE/codex_round${r}_$(date +%Y%m%d).md
  mkdir -p "$dir"
  {
    cat "$GOAL"
    printf '\n\n---\n# ROUND %s HEADER (written by chain.sh)\n\n' "$r"
    printf 'This is round %s of the autonomous goal chain. Your directory: %s\n' "$r" "$dir"
    printf 'Previous round directory (read its REPORT.md, PROOF_ATTEMPT.md, PREDICTIONS.md, PROOFS.md first): %s\n' "$PREV"
    printf 'Write temporary data only under %s/tmp and keep its size bounded; files stay in the math workspace.\n' "$dir"
    printf 'Chain log: %s ; ledger: %s ; goal file: %s\n' "$STATUS" "$LEDGER" "$GOAL"
    printf 'Your final message is logged into CHAIN_STATUS.md by the supervisor and seeds the next round together with REPORT.md.\n'
    printf 'Do not repeat what the previous round already did; take the best surviving direction deeper, or invent a different one.\n'
    printf 'ROLE: you are the LEAD/strategist (model gpt-6.2-astra). Propose the ideas, delegate sub-tasks to 3-5 parallel subagents running model gpt-6.2-sol as an expert panel (set the spawn tool model parameter to gpt-6.2-sol on EVERY spawn), then integrate and write REPORT.md yourself, including a table titled Panel calls (one row per subagent call with the pinned model). See the section Update 12-08 TT in the goal file.\n'
    printf 'Round start (SGT): %s. Your 90-minute budget ends at about %s.\n' "$(date '+%F %H:%M')" "$(date -d '+90 minutes' '+%F %H:%M')"
  } > "$dir/prompt.md"
  start=$(date -Is); t0=$(date +%s)
  echo "$(date -Is) round $r start dir=$dir" >> "$STATUS"
  ( cd "$dir" && timeout --kill-after=60 5700 codex exec -m gpt-6.2-astra --sandbox workspace-write --skip-git-repo-check -C "$dir" - < "$dir/prompt.md" > "$out" 2> "$dir/codex.err" ) &
  cpid=$!
  hang=0
  # startup-hang guard (master decision 12-09): codex.err unchanged for 15 min while the round dir holds nothing but prompt.md/codex.err
  while kill -0 "$cpid" 2>/dev/null; do
    sleep 30
    age=$(( $(date +%s) - $(stat -c %Y "$dir/codex.err" 2>/dev/null || date +%s) ))
    extra=$(ls -A "$dir" 2>/dev/null | grep -vxE 'prompt.md|codex.err' | wc -l)
    if [ "$age" -ge 900 ] && [ "$extra" -eq 0 ]; then
      hang=1
      echo "$(date -Is) round $r startup hang detected (codex.err idle ${age}s, no output files): terminating Codex" >> "$STATUS"
      pkill -TERM -P "$cpid" 2>/dev/null
      break
    fi
  done
  wait "$cpid"
  rc=$?
  end=$(date -Is); dur=$(( $(date +%s) - t0 ))
  echo "$rc" > "$dir/rc.txt"
  # Master decision 12-09: terminate leftovers of THIS round only (cwd under its own dir, or its sandbox wrapper's --command-cwd), TERM then KILL after 20 s; log them.
  killed=0
  leftover=0
  find_left() {
    for p in /proc/[0-9]*; do
      pid=${p#/proc/}; [ "$pid" = "$$" ] && continue
      c=$(readlink "$p/cwd" 2>/dev/null)
      case "$c" in "$dir"|"$dir"/*) echo "$pid"; continue;; esac
      tr '\0' ' ' < "$p/cmdline" 2>/dev/null | grep -qF -- "--command-cwd $dir" && echo "$pid"
    done
  }
  lp=$(find_left)
  if [ -n "$lp" ]; then
    for pid in $lp; do echo "$(date -Is) round $r leftover pid=$pid ($(tr '\0' ' ' < /proc/$pid/cmdline 2>/dev/null | cut -c1-80)): SIGTERM" >> "$STATUS"; kill -TERM "$pid" 2>/dev/null && killed=$((killed+1)); done
    sleep 20
    for pid in $(find_left); do echo "$(date -Is) round $r leftover pid=$pid survived SIGTERM: SIGKILL" >> "$STATUS"; kill -KILL "$pid" 2>/dev/null; done
    sleep 3
    left2=$(find_left)
    if [ -n "$left2" ]; then echo "$(date -Is) round $r leftovers still present after SIGKILL: $left2" >> "$STATUS"; leftover=1; fi
  fi
  nonok=NA
  [ -f "$dir/SHA256SUMS" ] && nonok=$(cd "$dir" && sha256sum -c SHA256SUMS 2>&1 | grep -vc ': OK')
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$r" "$start" "$end" "$rc" "$dir" "$nonok" "$killed" "$out" >> "$LEDGER"
  {
    printf '\n## Round %s  (%s -> %s, rc=%s, %ss)\n' "$r" "$start" "$end" "$rc" "$dur"
    printf 'dir: %s ; manifest non-OK entries: %s (after final cleanup) ; leftover processes killed under own dir: %s\n\n' "$dir" "$nonok" "$killed"
    printf 'Codex claims (final message, first 80 lines):\n\n'
    head -80 "$out" | sed 's/^/> /'
    printf '\n'
  } >> "$STATUS"
  # stop conditions written by Codex inside its own directory
  for f in FINAL_RESULT.md NEED_HUMAN.md SOLVED_BY_OTHERS.md; do
    if [ -f "$dir/$f" ]; then
      echo "$(date -Is) round $r wrote $dir/$f -> chain stops" >> "$STATUS"
      touch "$BASE/CHAIN_STOPPED_BY_ROUND"
      exit 0
    fi
  done
  failed=0
  [ ! -f "$dir/REPORT.md" ] && [ ! -f "$dir/ROUTE.md" ] && failed=1
  if { [ "$hang" = 1 ] || [ "$failed" = 1 ]; } && [ "${hang_retry_r:-}" != "$r" ]; then
    hang_retry_r=$r
    mv "$dir" "${dir}_failed_$(date +%H%M)" && echo "$(date -Is) round $r lost (hang=$hang, no REPORT.md/ROUTE.md); rerunning the SAME round number once (old dir kept as ${dir}_failed_*)" >> "$STATUS"
    sleep 20
    continue
  fi
  [ "$leftover" = 1 ] && break
  if [ "$dur" -lt 300 ]; then
    short=$((short+1)); echo "$(date -Is) round $r ended after ${dur}s (rc=$rc): short round $short/4" >> "$STATUS"
    if [ "$short" -ge 4 ]; then echo "$(date -Is) 4 consecutive short rounds: chain stalled" >> "$STATUS"; touch "$BASE/CHAIN_STALLED"; break; fi
    sleep 900
  else
    short=0
  fi
  # Keep all work and temporary files under the math root. NAS holds historical archives.
  if [ -d "$PREV" ]; then "$BASE/archive_round.sh" "$PREV" keep >> "$STATUS" 2>&1 || echo "$(date -Is) archive of $PREV failed or skipped (kept locally)" >> "$STATUS"; fi
  PREV=$dir
  r=$((r+1))
done
