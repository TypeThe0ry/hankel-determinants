#!/bin/bash
# Keep branch B active until it has written PRIOR_ART_COMPARISON.md, then pause it (remove B from parallel_active.txt).
# No model calls. Exits after pausing B.
B=/data/projects/math/shallit9_ideas
S=/data/projects/math/scratch
while true; do
  f=$(ls "$S"/r*_B/PRIOR_ART_COMPARISON.md 2>/dev/null | head -1)
  if [ -n "$f" ]; then
    new=$(tr ' ' '\n' < "$B/parallel_active.txt" | grep -vx B | grep . | tr '\n' ' ')
    echo "$new" > "$B/parallel_active.txt.new" && mv "$B/parallel_active.txt.new" "$B/parallel_active.txt"
    echo "$(date -Is) B paused: found $f; active now: $new" >> "$B/handoff.log"
    exit 0
  fi
  sleep 60
done
