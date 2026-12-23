#!/usr/bin/env python3
"""First seconds of an Event-Camera Dataset sequence (.zip or .bag) as events.npy, frames.npz and calib.txt."""
import argparse
import os
import zipfile

import cv2
import numpy as np


def from_zip(path, t_end):
    with zipfile.ZipFile(path) as z:
        calib = z.read("calib.txt").decode().split()
        rows = []
        with z.open("events.txt") as f:
            while True:
                lines = f.readlines(64 * 1024 * 1024)
                if not lines:
                    break
                block = np.array(b" ".join(lines).split(), dtype=np.float64).reshape(-1, 4)
                rows.append(block[block[:, 0] <= t_end])
                if block[-1, 0] > t_end:
                    break
        times, frames = [], []
        for line in z.read("images.txt").decode().splitlines():
            t, name = line.split()
            if float(t) <= t_end:
                times.append(float(t))
                frames.append(cv2.imdecode(np.frombuffer(z.read(name), np.uint8), cv2.IMREAD_GRAYSCALE))
    return np.concatenate(rows), np.array(times), np.array(frames), [float(v) for v in calib]


def from_bag(path, t_end):
    from rosbags.rosbag1 import Reader
    from rosbags.serde import deserialize_cdr, ros1_to_cdr
    from rosbags.typesys import get_types_from_msg, register_types

    register_types(get_types_from_msg("uint16 x\nuint16 y\ntime ts\nbool polarity\n", "dvs_msgs/msg/Event"))
    # The fixed 13-byte event record is decoded with numpy: much faster than one object per event
    record = np.dtype([("x", "<u2"), ("y", "<u2"), ("s", "<u4"), ("n", "<u4"), ("p", "u1")])
    events, times, frames, calib, t0 = [], [], [], None, None
    with Reader(path) as bag:
        for con, _, raw in bag.messages():
            if con.topic == "/dvs/events":
                raw = bytes(raw)
                pos = 12 + 4 + int.from_bytes(raw[12:16], "little") + 8
                count = int.from_bytes(raw[pos:pos + 4], "little")
                ev = np.frombuffer(raw, record, count, pos + 4)
                if t0 is None and count:
                    t0 = (int(ev["s"][0]), int(ev["n"][0]))
                t = (ev["s"].astype(np.int64) - t0[0]) + (ev["n"].astype(np.int64) - t0[1]) * 1e-9
                events.append(np.stack([t, ev["x"], ev["y"], ev["p"]], 1))
                if count and t[0] > t_end:
                    break
            elif con.topic == "/dvs/image_raw":
                msg = deserialize_cdr(ros1_to_cdr(raw, con.msgtype), con.msgtype)
                times.append((msg.header.stamp.sec, msg.header.stamp.nanosec))
                frames.append(np.asarray(msg.data).reshape(msg.height, msg.step)[:, :msg.width].copy())
            elif con.topic == "/dvs/camera_info" and calib is None:
                msg = deserialize_cdr(ros1_to_cdr(raw, con.msgtype), con.msgtype)
                k = msg.K if hasattr(msg, "K") else msg.k
                d = list(msg.D if hasattr(msg, "D") else msg.d)
                calib = [k[0], k[4], k[2], k[5]] + (d + [0.0] * 5)[:5]
    ev = np.concatenate(events)
    t_img = np.array([(s - t0[0]) + (n - t0[1]) * 1e-9 for s, n in times])
    keep = (t_img >= 0) & (t_img <= t_end)
    return ev[ev[:, 0] <= t_end], t_img[keep], np.array(frames)[keep], calib


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source")
    parser.add_argument("out_dir")
    parser.add_argument("--t_end", type=float, default=25.0)
    args = parser.parse_args()
    reader = from_bag if args.source.endswith(".bag") else from_zip
    events, times, frames, calib = reader(args.source, args.t_end)
    os.makedirs(args.out_dir, exist_ok=True)
    np.save(os.path.join(args.out_dir, "events.npy"), events)
    np.savez_compressed(os.path.join(args.out_dir, "frames.npz"), t=times, img=frames)
    with open(os.path.join(args.out_dir, "calib.txt"), "w") as f:
        f.write(" ".join("%.12g" % v for v in calib) + "\n")
    print("[prepare] %s: %d events, %d frames, up to %.2f s; monotonic times: %s; calib %s"
          % (os.path.basename(args.source), len(events), len(times), events[-1, 0],
             bool(np.all(np.diff(events[:, 0]) >= 0)), " ".join("%.5g" % v for v in calib)))


if __name__ == "__main__":
    main()
