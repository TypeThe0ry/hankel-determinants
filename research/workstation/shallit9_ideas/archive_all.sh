#!/bin/bash
set -eu
shopt -s nullglob
for dir in /data/projects/math/scratch/s9codex_*; do
  "/data/projects/math/shallit9_ideas/archive_round.sh" "$dir" keep
done
