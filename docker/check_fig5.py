#!/usr/bin/env python3
"""Checks the JSON of evaluate.py against Fig. 5 of the paper (values read from the vector figure)."""
import json
import sys

PAPER_ERR = {"shapes_6dof": 2.85, "poster_6dof": 2.81, "boxes_6dof": 2.23}      # Ours, 0.5 s, px
PAPER_RATIO = {"shapes_6dof": 0.92, "poster_6dof": 0.89, "boxes_6dof": 0.85}    # Ours, 0.5 s
HALF, ONE = 1, 3  # positions of 0.5 s and 1.0 s in the lifetimes


def pooled(result, method, k):
    inliers = sum(result[s][method]["inliers"][k] for s in PAPER_ERR)
    alive = sum(result[s][method]["alive"][k] for s in PAPER_ERR)
    return inliers / alive


def main():
    with open(sys.argv[1]) as f:
        res = json.load(f)
    ours = {s: res[s]["ours"] for s in PAPER_ERR}
    c1 = all(ours[s]["err"][HALF] <= PAPER_ERR[s] + 1.0 and ours[s]["inliers"][HALF] >= 5 for s in PAPER_ERR)
    c2 = all(ours[s]["ratio"][HALF] >= PAPER_RATIO[s] - 0.15 for s in PAPER_ERR) and pooled(res, "ours", ONE) >= 0.70
    values = [pooled(res, m, k) for k in (HALF, ONE) for m in ("ours", "haste")]
    c3 = values[0] > values[1] and values[2] > values[3]
    se2 = res["shapes_6dof"]["se2"]["ratio"][HALF]
    c4 = se2 <= ours["shapes_6dof"]["ratio"][HALF] - 0.2
    print("[fig5] C1 inlier error at 0.5 s: %s" % ("PASS" if c1 else "FAIL"))
    print("[fig5] C2 inlier ratio, pooled at 1.0 s %.2f: %s" % (pooled(res, "ours", ONE), "PASS" if c2 else "FAIL"))
    print("[fig5] C3 pooled ratio ours/HASTE %.2f/%.2f at 0.5 s, %.2f/%.2f at 1.0 s: %s"
          % (*values, "PASS" if c3 else "FAIL"))
    print("[fig5] C4 shapes_6dof ratio at 0.5 s, SE(2) only %.2f, ours %.2f: %s"
          % (se2, ours["shapes_6dof"]["ratio"][HALF], "PASS" if c4 else "FAIL"))
    print("[fig5] RESULT: %s" % ("PASS" if c1 and c2 and c3 and c4 else "FAIL"))


if __name__ == "__main__":
    main()
