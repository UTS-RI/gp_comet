#!/usr/bin/env python3
"""Track seeds: spread Harris corners on images of undistorted events.

Stands in for the feature detection of Zhu et al. (ICRA 2017), which the paper uses to start all methods and whose
seeds are not published. Same idea as its detect_corners.m: Harris corners, 31 px border, spread uniformly.
"""
import argparse
import os

import cv2
import numpy as np

W, H, BORDER = 240, 180, 31


def undistort(xy, calib):
    k = np.array([[calib[0], 0, calib[2]], [0, calib[1], calib[3]], [0, 0, 1]])
    return cv2.undistortPoints(xy.reshape(-1, 1, 2).astype(np.float64), k, np.array(calib[4:9]), None, k).reshape(-1, 2)


def event_image(events, t, count, calib):
    end = np.searchsorted(events[:, 0], t)
    xy = undistort(events[max(0, end - count):end, 1:3], calib)
    img, _, _ = np.histogram2d(xy[:, 1], xy[:, 0], bins=(H, W), range=[[-0.5, H - 0.5], [-0.5, W - 0.5]])
    return np.clip(img, 0, 5).astype(np.float32)


def detect(img, number):
    """The strongest corners, dropping those close to a stronger one; the distance shrinks until there are enough."""
    response = cv2.cornerHarris(cv2.GaussianBlur(img, (0, 0), 1.0), 5, 3, 0.04)
    peak = (response == cv2.dilate(response, np.ones((3, 3)))) & (response > 0.01 * response.max())
    peak[:BORDER] = peak[H - BORDER:] = False
    peak[:, :BORDER] = peak[:, W - BORDER:] = False
    rows, cols = np.nonzero(peak)
    order = np.argsort(-response[rows, cols])
    pts = np.stack([cols, rows], 1)[order].astype(float)
    chosen = []
    for dist in range(60, 4, -5):
        chosen = []
        for p in pts:
            if all(np.hypot(*(p - q)) >= dist for q in chosen):
                chosen.append(p)
            if len(chosen) == number:
                return np.array(chosen)
    return np.array(chosen).reshape(-1, 2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seq_dir")
    parser.add_argument("--times", type=int, default=15)
    parser.add_argument("--per_time", type=int, default=6)
    parser.add_argument("--first", type=float, default=1.0)
    parser.add_argument("--last", type=float, default=22.5)
    parser.add_argument("--count", type=int, default=15000, help="events per image")
    args = parser.parse_args()
    events = np.load(os.path.join(args.seq_dir, "events.npy"), mmap_mode="r")
    calib = np.loadtxt(os.path.join(args.seq_dir, "calib.txt"))
    ident = 1
    with open(os.path.join(args.seq_dir, "seeds.txt"), "w") as f:
        for t in np.linspace(args.first, args.last, args.times):
            for x, y in detect(event_image(events, t, args.count, calib), args.per_time):
                f.write("%d %.6f %.4f %.4f\n" % (ident, t, x, y))
                ident += 1
    print("[seeds] %s: %d seeds at %d times" % (args.seq_dir, ident - 1, args.times))


if __name__ == "__main__":
    main()
