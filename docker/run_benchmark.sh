#!/usr/bin/env bash
# Fig. 5 protocol for one sequence and one method.
#   run_benchmark.sh <sequence> <method>    method: ours | b2b | se2 (8ecc8c5 with speedup.patch), head | approx (this checkout), haste
# /data/<sequence>.zip or .bag is the dataset file; results go to $OUT_DIR/<sequence>.
# JOBS (3) seed times are processed at the same time; TRACK_LIMIT (2.05 s) ends the tracks. Finished parts are kept.
set -euo pipefail
SEQ="$1"; METHOD="$2"
export METHOD
OUT="${OUT_DIR:?set OUT_DIR to a writable folder}/$SEQ"
SRC="${DATA_DIR:-/data}/$SEQ"
[ -f "$SRC.bag" ] && SRC="$SRC.bag" || SRC="$SRC.zip"
HERE=/opt/docker
[ -f "$OUT/frames.npz" ] || python3 "$HERE/prepare_sequence.py" "$SRC" "$OUT"
[ -f "$OUT/seeds.txt" ] || python3 "$HERE/make_seeds.py" "$OUT" --times "${SEED_TIMES:-15}" --count "${SEED_EVENTS:-15000}"
WORK="$OUT/$METHOD"
[ -d "$WORK" ] || python3 "$HERE/slice_events.py" "$OUT" "$WORK" "$METHOD" "${TRACK_LIMIT:-2.05}"

run_part() {
  cd "$1"
  [ -f done.txt ] && return 0
  local start=$SECONDS
  case "$METHOD" in
    haste)
      # In this version of the app, --centered_initialization=false selects the centred start (inverted test)
      /opt/haste/build/tracking_app_file --events_file=events.txt --camera_params_file=calib.txt \
        --seeds_file=seeds.txt --tracker_type=haste_correlation_star --centered_initialization=false \
        --visualize=false --output_file=tracks/haste.txt > run.log 2>&1 ;;
    head|approx) /opt/gp_comet/build/app/gp_comet -c config.yaml > run.log 2>&1 ;;
    *) /opt/gp_comet_fast/build/app/gp_comet -c config.yaml > run.log 2>&1 ;;
  esac
  echo "$((SECONDS - start)) s, $(grep -c 'at nb event' run.log || true) batches" | tee done.txt
  rm -f events.txt
}
export -f run_part
SECONDS=0
find "$WORK" -mindepth 1 -maxdepth 1 -type d | sort | xargs -P "${JOBS:-3}" -I{} bash -c 'run_part "$1"' _ {}
echo "[benchmark] $SEQ $METHOD: $SECONDS s"
