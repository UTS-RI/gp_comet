#!/usr/bin/env bash
# Default demo: the bundled poster_6dof sample, the five bundled seeds and config.yaml as shipped
# (downsample: 600), except that the tracks end after TRACK_LIMIT seconds (0.3; config.yaml has 5.0) because one batch
# of 1250 events (about 30 ms of this sample) takes several seconds. DOWNSAMPLE=0 is the paper's setting (slower).
set -euo pipefail
SRC=/opt/gp_comet
OUT="${OUT_DIR:-$(mktemp -d)}"
mkdir -p "$OUT/tracks"
sed -e "s#\.\./data/#$SRC/data/#; s#^result_path:.*#result_path: \"$OUT/tracks/\"#" \
    "$SRC/config.yaml" > "$OUT/config.yaml"
if [ -n "${DOWNSAMPLE:-}" ]; then
  sed -i "s/^downsample:.*/downsample: $DOWNSAMPLE/" "$OUT/config.yaml"
fi
sed -i "s/^limit_track_length:.*/limit_track_length: ${TRACK_LIMIT:-0.3}/" "$OUT/config.yaml"
echo "[demo] gp_comet on data/sample_data.zip (poster_6dof, 6 s to 10 s), output in $OUT"
SECONDS=0
export OMP_NUM_THREADS="${DEMO_THREADS:-3}"
"$SRC/build/app/gp_comet" -c "$OUT/config.yaml" > "$OUT/gp_comet.log" 2>&1
echo "[demo] run time ${SECONDS} s, $(grep -c 'at nb event' "$OUT/gp_comet.log") event batches"
python3 /opt/docker/check_demo.py "$OUT/tracks"
