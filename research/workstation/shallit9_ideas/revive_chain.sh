#!/bin/bash
# Restart the Shallit-9 parallel supervisor if it died (e.g. stray SIGTERM). Only ours; never kills anything.
B=/data/projects/math/shallit9_ideas
cd "$B" || exit 0
[ -e "$B/PSTOP" ] || [ -e "$B/CHAIN_STOP" ] && exit 0
ls "$B"/FINAL_RESULT* "$B"/NEED_HUMAN* "$B"/SOLVED* >/dev/null 2>&1 && exit 0
[ -e "$B/NO_REVIVE" ] && exit 0
for u in $(systemctl list-units --all --plain --no-legend 'shallit9-chain*' | awk '{print $1}'); do
  [ "$(systemctl is-active "$u")" = active ] && exit 0
done
pgrep -f 'pchain[0-9]*\.sh' >/dev/null && exit 0
id=$(date +%H%M%S)
sed "s/\.chain3\.lock/.chain_$id.lock/" pchain3.sh > "pchain_r$id.sh"; chmod +x "pchain_r$id.sh"
echo "$(date -Is) revive: starting shallit9-chainr$id" >> "$B/revive.log"
systemd-run --unit="shallit9-chainr$id" -p KillMode=process -p WorkingDirectory="$B" bash -c "exec nice -n 0 ./pchain_r$id.sh >> chain.stdout 2>&1" >> "$B/revive.log" 2>&1
ls -t pchain_r*.sh 2>/dev/null | tail -n +6 | xargs -r rm -f
