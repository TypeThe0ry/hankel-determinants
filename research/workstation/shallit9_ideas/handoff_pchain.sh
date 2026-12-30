#!/bin/bash
# Restart the parallel supervisor at round boundaries: .handoff_pending makes every branch loop exit after its
# current round; when the supervisor has exited, relaunch pchain.sh (round counter and PLEDGER are kept).
cd /data/projects/math/shallit9_ideas || exit 1
OLD=$(cat CHAIN_PID)
touch .handoff_pending
echo "$(date -Is) handoff_pchain: .handoff_pending set, waiting for supervisor $OLD" >> handoff.log
while kill -0 "$OLD" 2>/dev/null; do sleep 15; done
echo "$(date -Is) supervisor gone" >> handoff.log
sleep 5
busy=0
for p in /proc/[0-9]*; do c=$(readlink "$p/cwd" 2>/dev/null); case "$c" in /data/projects/math/scratch/r[0-9]*_*) busy=1;; esac; done
[ $busy = 1 ] && { echo "$(date -Is) round dir busy, waiting 120s" >> handoff.log; sleep 120; }
for m in .handoff_pending CHAIN_STOP CHAIN_STOPPED_BY_ROUND PSTOP; do
  [ -e "$m" ] && mv -- "$m" "$m.handoff_pchain.$(date +%s)"
done
systemd-run --unit=shallit9-chain -p KillMode=process -p WorkingDirectory=/data/projects/math/shallit9_ideas \
  /usr/bin/bash -c 'exec nice -n 0 ./pchain.sh >> chain.stdout 2>&1' >> handoff.log 2>&1
sleep 30
echo "$(date -Is) parallel supervisor relaunched PID $(cat CHAIN_PID 2>/dev/null)" >> handoff.log
