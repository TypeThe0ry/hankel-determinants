#!/bin/bash
set -eu
base=/data/projects/math/shallit9_ideas
scratch=/data/projects/math/scratch
cd "$base"
[ ! -e CHAIN_PID ] || { echo 'CHAIN_PID exists' >&2; exit 1; }
[ ! -e CHAIN_STOP ] || { echo 'CHAIN_STOP exists' >&2; exit 1; }
[ ! -e "$scratch/s9codex_r78" ] || { echo 'r78 already exists' >&2; exit 1; }
setsid nohup nice -n -3 ./chain.sh >> chain.stdout 2>&1 < /dev/null &
