#!/usr/bin/env python3
"""Largest difference per quantity between two outputs of check_cost."""
import sys


def read(name):
    with open(name) as f:
        return [line.split() for line in f]


largest = {}
for a, b in zip(read(sys.argv[1]), read(sys.argv[2])):
    diff, value = largest.get(a[0], (0.0, 0.0))
    for u, v in zip(map(float, a[1:]), map(float, b[1:])):
        diff, value = max(diff, abs(u - v)), max(value, abs(u))
    largest[a[0]] = (diff, value)
for key, (diff, value) in largest.items():
    print("[cost] %-14s largest difference %.2e, largest value %.3e" % (key, diff, value))
