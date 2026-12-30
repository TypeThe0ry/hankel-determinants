#!/bin/bash
# Stop the old chain at the next round boundary, then relaunch with the new chain.sh (deadline 14:00 SGT)
# as a transient systemd unit. Never interrupts a Codex round; never runs two rounds at once.
cd /data/projects/math/shallit9_ideas || exit 1
OLD=$(cat CHAIN_PID)
touch .handoff_pending
echo "$(date -Is) handoff2: .handoff_pending set, waiting for old chain $OLD" >> handoff.log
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
next=$((last+1))
sed -i "s|^FIRST=.*|FIRST=$next|; s|^PREV=.*|PREV=/data/projects/math/scratch/s9codex_r$last|" chain.sh
bash -n chain.sh || { echo "$(date -Is) chain.sh syntax error, abort" >> handoff.log; exit 1; }
# set the stop/stall markers aside (renamed, not deleted)
for m in .handoff_pending CHAIN_STOP CHAIN_STALLED CHAIN_STALLED_DISK CHAIN_STOPPED_BY_ROUND CHAIN_DEADLINE_REACHED; do
  [ -e "$m" ] && mv -- "$m" "$m.handoff2.$(date +%s)"
done
systemd-run --unit=shallit9-chain -p KillMode=process -p WorkingDirectory=/data/projects/math/shallit9_ideas \
  /usr/bin/bash -c 'exec nice -n -3 ./chain.sh >> chain.stdout 2>&1' >> handoff.log 2>&1
sleep 20
echo "$(date -Is) new chain PID $(cat CHAIN_PID 2>/dev/null) FIRST=$next PREV=r$last" >> handoff.log
