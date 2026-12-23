#!/usr/bin/env python3
"""One folder per seed time: events.txt of [t - before, t + length], seeds of that time and one config per variant."""
import os
import sys

import numpy as np

VARIANTS = {"ours": ("gp_comet_fast", "homography_template", {}),
            "b2b": ("gp_comet_fast", "homography_frame", {}),
            "se2": ("gp_comet_fast", "se2_only", {}),
            "head": ("gp_comet", "homography_template", {}),
            "approx": ("gp_comet", "homography_template", {"approx_only": "true"})}


def main():
    seq_dir, work_dir, method, limit = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    downsample = os.environ.get("DOWNSAMPLE", "")
    seeds = np.loadtxt(os.path.join(seq_dir, "seeds.txt"), ndmin=2)
    events = np.load(os.path.join(seq_dir, "events.npy"), mmap_mode="r")
    with open(os.path.join(seq_dir, "calib.txt")) as f:
        calib = f.read()
    for t in np.unique(seeds[:, 1]):
        folder = os.path.join(work_dir, "t%06.3f" % t)
        os.makedirs(os.path.join(folder, "tracks"), exist_ok=True)
        first, last = np.searchsorted(events[:, 0], [t - 0.5, t + limit + 0.05])
        np.savetxt(os.path.join(folder, "events.txt"), events[first:last], fmt=["%.9f", "%d", "%d", "%d"])
        sel = seeds[seeds[:, 1] == t]
        with open(os.path.join(folder, "calib.txt"), "w") as f:
            f.write(calib)
        if method == "haste":
            with open(os.path.join(folder, "seeds.txt"), "w") as f:
                f.writelines("%.6f,%.4f,%.4f,0.0,%d\n" % (s[1], s[2], s[3], s[0]) for s in sel)
            continue
        with open(os.path.join(folder, "seeds.txt"), "w") as f:
            f.writelines("%d %.6f %.4f %.4f\n" % tuple(s) for s in sel)
        source, tracker, extra = VARIANTS[method]
        values = {"event_path": '"%s/events.txt"' % folder, "calib_path": '"%s/calib.txt"' % folder,
                  "result_path": '"%s/tracks/"' % folder, "feature_path": '"%s/seeds.txt"' % folder,
                  "time_offset": '""', "limit_track_length": "%.3f" % limit, "write_events": "false",
                  "tracker_type": '"%s"' % tracker}
        values.update(extra)
        with open("/opt/%s/config.yaml" % source) as f, open(os.path.join(folder, "config.yaml"), "w") as g:
            for line in f:
                key = line.split(":")[0].strip()
                if key == "downsample":  # not used in the paper's evaluation (README)
                    line = "downsample: %s\n" % downsample if downsample else ""
                elif key in values:
                    line = "%s: %s\n" % (key, values[key])
                g.write(line)


if __name__ == "__main__":
    main()
