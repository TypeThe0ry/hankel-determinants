#!/bin/bash
# Switch from the sequential chain to the parallel supervisor at a round boundary:
# .handoff_pending makes the sequential chain exit after its current round; then pchain.sh starts as unit shallit9-chain.
cd /data/projects/math/shallit9_ideas || exit 1
OLD=$(cat CHAIN_PID)
touch .handoff_pending
echo "$(date -Is) handoff_parallel: .handoff_pending set, waiting for old chain $OLD" >> handoff.log
while kill -0 "$OLD" 2>/dev/null; do sleep 10; done
echo "$(date -Is) old chain gone" >> handoff.log
busy=1
for i in $(seq 1 18); do
  busy=0
  for p in /proc/[0-9]*; do c=$(readlink "$p/cwd" 2>/dev/null); case "$c" in /data/projects/math/scratch/s9codex_*) busy=1;; esac; done
  [ $busy = 0 ] && break
  sleep 10
done
[ $busy = 1 ] && { echo "$(date -Is) round dir busy, abort relaunch" >> handoff.log; exit 1; }
last=$(awk -F'\t' 'NR>1{r=$1}END{print r}' CODEX_LEDGER.tsv)
for m in .handoff_pending CHAIN_STOP CHAIN_STALLED CHAIN_STALLED_DISK CHAIN_STOPPED_BY_ROUND CHAIN_DEADLINE_REACHED PSTOP; do
  [ -e "$m" ] && mv -- "$m" "$m.handoff_parallel.$(date +%s)"
done
echo $((last+1)) > .round_counter
systemd-run --unit=shallit9-chain -p KillMode=process -p WorkingDirectory=/data/projects/math/shallit9_ideas \
  -E INIT_PREV=/data/projects/math/scratch/s9codex_r$last \
  /usr/bin/bash -c 'exec nice -n 0 ./pchain.sh >> chain.stdout 2>&1' >> handoff.log 2>&1
sleep 30
echo "$(date -Is) parallel supervisor PID $(cat CHAIN_PID 2>/dev/null), first parallel round $((last+1)), INIT_PREV=r$last" >> handoff.log
