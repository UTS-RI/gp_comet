#!/usr/bin/env bash
# Original against docker/speedup.patch: same events, no added noise, no downsampling, first 0.1 s of the bundled seeds.
set -euo pipefail
OUT="${OUT_DIR:-$(mktemp -d)}"
for v in gp_comet_paper gp_comet_fast; do
  mkdir -p "$OUT/$v"
  sed -e "s#\.\./data/#/opt/gp_comet/data/#; s#^result_path:.*#result_path: \"$OUT/$v/\"#; /^downsample:/d" \
      -e "s/^add_noise:.*/add_noise: 0.0/; s/^limit_track_length:.*/limit_track_length: ${TRACK_LIMIT:-0.1}/" \
      "/opt/$v/config.yaml" > "$OUT/$v.yaml"
  SECONDS=0
  "/opt/$v/build/app/gp_comet" -c "$OUT/$v.yaml" > "$OUT/$v.log" 2>&1
  echo "[speedup] $v: ${SECONDS} s, $(grep -c 'at nb event' "$OUT/$v.log") batches"
done
python3 /opt/docker/compare_tracks.py "$OUT/gp_comet_paper" "$OUT/gp_comet_fast"
