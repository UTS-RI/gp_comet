#!/usr/bin/env python3
"""Summary and check of the default demo: track lengths and sharpness of the compensated events."""
import glob
import os
import sys

import numpy as np

MIN_LENGTH_S = 0.25


def sharpness(events, shape=(180, 240)):
    """Variance of the image of event counts (contrast): higher means sharper edges."""
    img, _, _ = np.histogram2d(events[:, 2], events[:, 1], bins=shape,
                               range=[[-0.5, shape[0] - 0.5], [-0.5, shape[1] - 0.5]])
    return float(img.var())


def main():
    folder = sys.argv[1]
    files = sorted(f for f in glob.glob(os.path.join(folder, "track_*.txt")) if "events" not in f)
    long_tracks = 0
    sharper = 0
    for name in files:
        track = np.loadtxt(name, ndmin=2)
        if len(track) == 0:
            print("[demo] %s: empty (stopped in the first batches)" % os.path.basename(name))
            continue
        length = track[-1, 0] - track[0, 0]
        raw = np.loadtxt(name[:-4] + "_raw_events.txt", ndmin=2)
        und = np.loadtxt(name[:-4] + "_undistorted_events.txt", ndmin=2)
        raw = raw[raw[:, 0] <= und[-1, 0]]
        s_raw, s_und = sharpness(raw), sharpness(und)
        gain = s_und / s_raw * len(raw) ** 2 / len(und) ** 2
        print("[demo] %s: %.2f s, (%.1f, %.1f) -> (%.1f, %.1f), events %d raw / %d compensated, contrast gain %.2f"
              % (os.path.basename(name), length, track[0, 1], track[0, 2], track[-1, 1], track[-1, 2],
                 len(raw), len(und), gain))
        if length >= MIN_LENGTH_S:
            long_tracks += 1
            sharper += int(gain > 1.0)
    ok = len(files) == 5 and long_tracks >= 3 and sharper == long_tracks
    print("[demo] %d track files, %d of at least %.2f s, %d of these sharper after compensation"
          % (len(files), long_tracks, MIN_LENGTH_S, sharper))
    print("[demo] RESULT: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
