#!/usr/bin/env bash
# Downloads sequences of The Event-Camera Dataset (text zip) into a folder. Usage: fetch_data.sh <dir> [sequence...]
set -euo pipefail
DIR="$1"; shift
[ $# -gt 0 ] || set -- shapes_6dof poster_6dof boxes_6dof
mkdir -p "$DIR"
for s in "$@"; do
  curl -fL -C - --retry 50 --retry-delay 5 --speed-limit 10000 --speed-time 60 -o "$DIR/$s.zip" \
    "https://download.ifi.uzh.ch/rpg/web/datasets/davis/$s.zip"
done
