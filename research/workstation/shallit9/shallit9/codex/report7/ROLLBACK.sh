#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 1 ]]; then
  printf 'usage: %s TARGET_COPY\n' "$0" >&2
  exit 2
fi
target=$1
if [[ -e "$target" || -L "$target" ]]; then
  rm -f -- "$target"
fi
[[ ! -e "$target" && ! -L "$target" ]]
