#!/bin/bash
# heartbeat: log codex status every 10 min until REPORT4 and REPORT5 exist
cd /data/projects/math/shallit9/shallit9
while [ ! -f codex/REPORT4.md ] || [ ! -f codex/REPORT5.md ]; do date -u +%FT%TZ >> codex/heartbeat.log; sleep 600; done
echo done >> codex/heartbeat.log
