#!/usr/bin/env python3
"""Largest distance between the tracks of two result folders."""
import glob
import os
import sys

import numpy as np

for name in sorted(glob.glob(os.path.join(sys.argv[1], "track_*.txt"))):
    other = os.path.join(sys.argv[2], os.path.basename(name))
    if "events" in name:
        continue
    a, b = np.loadtxt(name, ndmin=2), np.loadtxt(other, ndmin=2)
    if len(a) == 0 or len(b) == 0:
        print("[speedup] %s: %d and %d samples" % (os.path.basename(name), len(a), len(b)))
        continue
    # the event filter can keep a few events more or less: compare at the times of the first folder
    bx, by = np.interp(a[:, 0], b[:, 0], b[:, 1]), np.interp(a[:, 0], b[:, 0], b[:, 2])
    dist = np.hypot(a[:, 1] - bx, a[:, 2] - by)
    print("[speedup] %s: %d and %d samples, %.3f s, largest difference %.6f px, moved %.1f px"
          % (os.path.basename(name), len(a), len(b), a[-1, 0] - a[0, 0], dist.max(),
             np.hypot(*(a[-1, 1:3] - a[0, 1:3]))))
