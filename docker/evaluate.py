#!/usr/bin/env python3
"""KLT-based evaluation of tracks as functions of the lifetime (metric of Fig. 5, re-implemented).

KLT parameters are the defaults of uzh-rpg/rpg_feature_tracking_analysis (21 px window, 1 pyramid level). KLT starts
at the track's position in the first frame after its start. For a lifetime L, over the tracks that last L and whose KLT
track is alive until L: inlier = error never above 10 px up to L; ratio = inliers / tracks; error = mean over the
inliers of their RMS error up to L.
"""
import argparse
import glob
import json
import os

import cv2
import numpy as np

LIFETIMES = np.arange(1, 9) * 0.25


def load_tracks(folder):
    tracks = {}
    for name in glob.glob(os.path.join(folder, "t*", "tracks", "*.txt")):
        if "events" in name or os.path.getsize(name) == 0:
            continue
        if name.endswith("haste.txt"):
            data = np.loadtxt(name, delimiter=",", ndmin=2)
            for i in np.unique(data[:, 4]):
                tracks[int(i)] = data[data[:, 4] == i][:, :3]
        else:
            tracks[int(os.path.basename(name)[6:-4])] = np.loadtxt(name, ndmin=2)[:, :3]
    return tracks


def klt_error(track, t_img, frames):
    """Times since the first frame and distances to KLT; the KLT track ends when it is lost or the track ends."""
    order = np.argsort(track[:, 0], kind="stable")
    track = track[order]
    first = np.searchsorted(t_img, track[0, 0])
    ages, errors = [], []
    point = None
    for i in range(first, len(t_img)):
        if t_img[i] > track[-1, 0]:
            break
        est = np.array([np.interp(t_img[i], track[:, 0], track[:, 1]), np.interp(t_img[i], track[:, 0], track[:, 2])])
        if point is None:
            point = est.astype(np.float32).reshape(1, 1, 2)
        else:
            point, status, _ = cv2.calcOpticalFlowPyrLK(frames[i - 1], frames[i], point, None, winSize=(21, 21), maxLevel=1)
            if status[0, 0] != 1:
                return np.array(ages), np.array(errors), True
        ages.append(t_img[i] - track[0, 0])
        errors.append(float(np.hypot(*(est - point.ravel()))))
    return np.array(ages), np.array(errors), False


def curves(tracks, t_img, frames, frame_dt=0.05):
    data = []
    for track in tracks.values():
        ages, errors, lost = klt_error(track, t_img, frames)
        data.append((track[:, 0].max() - track[:, 0].min(), ages, errors, lost))
    out = {"n_tracks": len(tracks), "err": [], "ratio": [], "inliers": [], "alive": []}
    for life in LIFETIMES:
        rms, alive = [], 0
        for length, ages, errors, _ in data:
            if length < life or len(ages) == 0 or ages[-1] < life - frame_dt:
                continue
            alive += 1
            used = errors[ages <= life]
            if used.max() <= 10.0:
                rms.append(np.sqrt(np.mean(used ** 2)))
        out["alive"].append(alive)
        out["inliers"].append(len(rms))
        out["ratio"].append(len(rms) / alive if alive else float("nan"))
        out["err"].append(float(np.mean(rms)) if rms else float("nan"))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out_dir")
    parser.add_argument("sequences", nargs="+")
    parser.add_argument("--methods", nargs="+", default=["ours", "b2b", "se2", "haste"])
    parser.add_argument("--raw_frames", action="store_true", help="do not undistort the frames")
    parser.add_argument("--json", default="")
    args = parser.parse_args()
    result = {}
    print("%-12s %-7s %7s  %s" % ("sequence", "method", "tracks", "  ".join("L=%.2f" % v for v in LIFETIMES)))
    for seq in args.sequences:
        base = os.path.join(args.out_dir, seq)
        data = np.load(os.path.join(base, "frames.npz"))
        c = np.loadtxt(os.path.join(base, "calib.txt"))
        k = np.array([[c[0], 0, c[2]], [0, c[1], c[3]], [0, 0, 1]])
        frames = data["img"] if args.raw_frames else [cv2.undistort(im, k, c[4:9]) for im in data["img"]]
        for method in args.methods:
            if not os.path.isdir(os.path.join(base, method)):
                continue
            res = curves(load_tracks(os.path.join(base, method)), data["t"], frames)
            result.setdefault(seq, {})[method] = res
            for key, fmt in (("err", "%6.2f"), ("ratio", "%6.2f"), ("inliers", "%6d"), ("alive", "%6d")):
                print("%-12s %-7s %7s  %s" % (seq, method, res["n_tracks"] if key == "err" else key,
                                              "  ".join(fmt % v for v in res[key])))
    if args.json:
        with open(args.json, "w") as f:
            json.dump(result, f, indent=1)


if __name__ == "__main__":
    main()
