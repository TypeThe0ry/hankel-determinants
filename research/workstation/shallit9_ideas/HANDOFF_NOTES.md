# HANDOFF_NOTES.md - how to change the Shallit-9 parallel chain without losing capacity

Written 2026-12-10 by the workstation Claude after the 12:51 drain-restart cost about an hour of Codex capacity
(7 rounds running -> 2: every branch loop exits at the end of its round and nothing starts until the last one ends).

## Rule: no more drain-restarts

Do NOT use `handoff_pchain.sh` / `handoff2.sh` / `handoff_parallel.sh` for the parallel chain. They wait for every
loop to exit and relaunch (a drain).

## Live reload (current design: pchain3.sh + pchain_lib.sh)

- `pchain_lib.sh` holds all functions (run_round, guards, record, stop_files, resources_ok, ...). It is re-sourced at the
  start of EVERY loop iteration of every branch loop and of the merge loop. Edit it with copy + atomic `mv`; the change
  applies at the next round of each branch, with no restart.
- These config files are re-read at the start of each round: `max_leads`, `start_stagger_s`, `hang_threshold_s`,
  `parallel_active.txt`, and the prompt inputs (CODEX_GOAL_20261207.md, MASTER_DIRECTIONS.md, BRANCHES.md, MASTER_ROUTE.md).
- `pchain3.sh` (the supervisor and the two loop functions branch_loop / merge_loop) is the only code that needs a new
  supervisor to change.

## Changing pchain3.sh itself: start a new supervisor WITHOUT draining

1. `touch /data/projects/math/shallit9_ideas/.handoff_pending`  (older loops exit after their current round).
2. `kill -TERM <old supervisor PID>` (CHAIN_PID). Its loops are subshells and keep running their current rounds
   (the unit uses KillMode=process).
3. Start the new supervisor as a new unit right away, for example
   `systemd-run --unit=shallit9-chainN -p KillMode=process -p WorkingDirectory=... bash -c 'exec ./pchain3.sh >> chain.stdout 2>&1'`.
   It creates its own `.gen_<pid>` file AFTER the handoff request, so `should_stop` in its loops ignores that older request
   (a request only stops loops that started before it: `.handoff_pending -nt $GENFILE`). The lead cap (`max_leads`, slot
   locks `.slot_N`) is shared, so old and new rounds never exceed it.
4. Old loops exit by themselves as their rounds end.
A supervisor restart is also fine whenever at most 1 lead is running.

## Other rules learned
- Never put a stop-like file name (CHAIN_STOP) in the chain directory while a round runs: the round-97 lead obeyed it. The
  hidden `.handoff_pending` is what the supervisor looks for.
- A SOLVED_BY_OTHERS claim needs the primary source with the exact same problem statement (see the goal file).
- Startup hangs (Codex starts, writes nothing): guarded by `hang_threshold_s` (480 s) and a rerun-once.
- The paused branch B: `pause_b_when_done.sh` removes B from `parallel_active.txt` after PRIOR_ART_COMPARISON.md exists.

### PAUSED by TT 12-14 07:50 SGT
TT asked to pause. NO_REVIVE created, shallit9-revive.timer and supervisor shallit9-chainr103647 stopped, pchain processes ended; no round was running. All files kept. Resume on TT word: rm NO_REVIVE .quota_blocked(optional; probe gate), then ./revive_chain.sh and recreate the shallit9-revive timer.
