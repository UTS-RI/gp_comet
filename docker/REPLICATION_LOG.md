---
venue: ICRA
year: 2023
repo: UTS-CAS__gp_comet
url: https://github.com/UTS-CAS/gp_comet
commit: 4eed768
paper: Continuous-Time Gaussian Process Motion-Compensation for Event-Vision Pattern Tracking with Distance Fields
languages: C++
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/ (run_demo.sh, check_demo.py, run_benchmark.sh, prepare_sequence.py, make_seeds.py, slice_events.py, evaluate.py, check_fig5.py, fetch_data.sh, speedup.patch, check_cost.*, compare_cost.py, check_speedup.sh, compare_tracks.py)
base_image: ubuntu:20.04
gpu_required: "no"
data: "bundled 4 s poster_6dof sample; downloaded Event-Camera Dataset poster_6dof (zip, 0.7 GB), shapes_6dof and boxes_6dof (bags, 2.1 GB)"
demo: tracks the 5 bundled seeds of the poster_6dof sample and checks track length and sharpness of the motion-compensated events; run_benchmark.sh and evaluate.py repeat the protocol of Fig. 5
run_command: docker build -t gp_comet:demo . && docker run --rm gp_comet:demo
result: partial
result_detail: "Fig. 5 protocol, our seeds (90 per sequence) and our KLT metric, pre-written criterion PASS: Ours error at 0.5 s 1.08 / 0.77 / 1.24 px on shapes / poster / boxes_6dof (paper 2.85 / 2.81 / 2.23), inlier ratio 1.00 / 0.98 / 0.93 (0.92 / 0.89 / 0.85); pooled ratio at 1.0 s 0.96 vs HASTE 0.83; SE(2)-only 0.72 vs 1.00 on shapes; Zhu baseline and Fig. 4 not run"
fixes: "Pangolin 0.6 added (not in the README); evaluation on commit 8ecc8c5 (before the later preprocessing) without downsample; speedup.patch with the same cost, gradient and residuals (about 12x faster on the bundled sample; tracks up to 2.4 px from the original's, a repeat of the original up to 1.2 px); own seeds and KLT evaluation because neither is published; HASTE built with OpenCV 4 and without glog's CMake config"
image_size: 3.5 GB
build_minutes: 7
work_minutes: 200
date: "2026-12-23"
---

## Summary

GP-COMET builds on Ubuntu 20.04 and tracks patterns from events only. With the paper's settings (commit 8ecc8c5, no
downsampling) and the protocol of Fig. 5 on the first 25 s of three Event-Camera Dataset sequences, 90 seeds each, the full
method kept 93 to 100 % of its tracks within 10 px of KLT at 0.5 s (paper: 85 to 92 %), with errors of 0.77 to 1.24 px (paper:
2.2 to 2.9 px). It ends with fewer outliers than HASTE on the same seeds, and the SE(2)-only variant is clearly worse, as in the
paper. The criterion written before the runs passed. The result is `partial` because the seeds and the evaluation code of the
paper are not published (both are ours), the evaluation used a speed patch of ours, and the Zhu et al. baseline, B2B on two
sequences and the simulated experiment of Fig. 4 were not run.

## Repository

- `app/src/egp_demo.cpp`: the only program, `gp_comet -c config.yaml`. `library/src/event_gp/se2_frontend.cpp`: tracks,
  SE(2) motion compensation, homographies, template, stop tests. `library/src/event_gp/cost_functions.cpp`: costs.
- Bundled data: `data/sample_data.zip`, `poster_6dof` from 6 s to 10 s (4,314,206 events, no images) with 5 seeds and no reference
  tracks. No evaluation code, no seeds of the evaluation, no simulated data of Fig. 4.
- Five commits. The README says that `config.yaml` has the paper's parameters except `downsample: 600`, and that a
  "preprocessing" step (lumped-matrix approximation) was added on 29/05/2023, after the paper. That is the last commit
  (4eed768). **8ecc8c5 (21/03/2023) is the last commit before it** and differs from the public release (ff862b9,
  05/03/2023) only in README, licence and typo commits, so it is the version closest to the paper; it was used for the evaluation.
- The repository is now at https://github.com/UTS-RI/gp_comet.
- No issues or pull requests (open or closed), one branch.
- `tracker_type` gives the three variants of the paper: `se2_only` (Ours-SE(2)), `homography_frame` (Ours-B2B),
  `homography_template` (Ours).

## Steps

1. Read the paper (arXiv PDF, text and page image). Target: **Fig. 5**, KLT-based metric over the first 25 s of `shapes_6dof`,
   `poster_6dof` and `boxes_6dof`. The figure is a vector drawing, so its values were read from the paths of the PDF
   and agree with the page image. Fig. 4 (simulated motion compensation, ESIM) cannot be repeated: the
   scenes and trajectories are not published. The legend of Fig. 5 cites [45] for the second baseline, the text [46] (HASTE).
2. **Pass criterion, written before the first run** and never changed. 90 seeds per sequence (6 at each of 15
   times in [1.0, 22.5] s), the same for all methods, tracks cut at 2.05 s because Fig. 5 ends at 2 s:
   - C1: Ours, inlier error at 0.5 s at most 1.0 px above the paper in each sequence, with at least 5 inlier tracks.
   - C2: Ours, inlier ratio at 0.5 s at least the paper's minus 0.15 in each sequence, and at least 0.70 pooled at 1.0 s.
   - C3: pooled inlier ratio of Ours above HASTE at 0.5 s and at 1.0 s.
   - C4: `shapes_6dof`, SE(2)-only ratio at 0.5 s at least 0.2 below Ours.
3. Docker image on Ubuntu 20.04 (the README's system): Ceres 1.14, Boost 1.71, Eigen 3.3.7 as in the README; OpenCV 4.2 from
   Ubuntu instead of 4.6. Pangolin 0.6 had to be added: the front end includes cilantro's visualizer, and the README does not
   list it. HASTE (955c80a) needed OpenCV 4 accepted, `find_package(glog)` removed and its Eigen submodule fetched.
4. The code is slow, as the README says. On the bundled sample, one thread, in 40 s including loading: 6 batches of 1250
   events with HEAD and `downsample: 600`, 4 with 8ecc8c5 and 600, 1 with 8ecc8c5 and no downsampling. The paper
   gives about 25 s per batch. The planned evaluation would have taken days.
5. **`docker/speedup.patch`** (applied to a separate copy of 8ecc8c5, `/opt/gp_comet_fast`): the same cost, gradient and
   residuals, computed faster. The gradient of `1' K^-1 1` needs one pass over the pairs of events instead of one
   1250 x 1250 matrix per parameter; the kernel (lengthscale 0.5 px) is zero in double precision beyond 4.6 px, so the
   events are sorted by x and the Cholesky decomposition stays inside the band; the distance-field residuals skip terms below
   exp(-50) of the largest; Ceres uses 1 thread instead of 14, since three processes share 3 CPUs. Checks:
   - `check_cost.sh`, same inputs to both versions: largest difference 1.1e-13 for a cost of 395, 2.7e-12
     for gradients up to 156, 1.8e-12 and 1.4e-14 for the two homography residuals and their Jacobian entries.
   - `check_speedup.sh`, bundled seeds without added noise: 166 s with the original and 14 s with the patch for the same 7 batches
     (3 CPUs); the two non-empty tracks differ by at most 0.0067 and 0.0057 px. Two runs of the original
     differ by 0.0067 px. An earlier version of the patch, with equally exact costs, gave 0.46 px on one of
     the two tracks: the optimiser can stop at a slightly different point after a change in the last digits.
   - Longer check, added on 2026-12-23 while preparing the pull request: three seeds at each of two times (1.0 s and 11.75 s) of
     `shapes_6dof` and `boxes_6dof`, no added noise, 2 CPUs, 0.2 to 0.8 s per track. The patch was 14 to 19 times faster
     (for example 230 s and 12 s, 1214 s and 73 s). Of the 10 tracks obtained (two seeds stopped at once in both versions), 4 differ by at
     most 0.012 px and 6 by 0.19 to 2.35 px at the worst moment. The original is not exactly repeatable either: two runs of it differ
     by 1.24 px on a `boxes_6dof` track where the patch differs by 0.46 and 1.15 px. With the default noise (`add_noise: 0.09`),
     three runs of the patched version differ by 0.28 to 3.86 px on three `boxes_6dof` tracks. So the patch keeps the cost, but not
     the exact tracks; the differences are of the size of those between repeated runs.
   - The patch applies to 8ecc8c5 (`git apply -C1 docker/speedup.patch`), not to the current `main`, and needs an x86 CPU.
   A first evaluation run with an earlier version of the patch was stopped for its speed, before any accuracy was computed.
6. Seeds. The paper starts all methods from the detections of Zhu et al. [24], which are not published (its detector is
   MATLAB). `make_seeds.py` does the same kind of detection: Harris corners on an image of the last events, 31 px border, spread
   uniformly. The number of events per image was chosen with the authors' 5 bundled seeds: with 15000 events, 4 of the 5 are
   within 3.0 px of one of our 30 corners (the fifth at 6.4 px), the best of 7 values.
7. Metric. `evaluate.py` follows the description of Sec. IV-B with the parameters of `uzh-rpg/rpg_feature_tracking_analysis`
   (window 21 px, 1 pyramid level): KLT starts at the track's position in its first frame; a track is an inlier at lifetime L if
   its error never exceeds 10 px up to L. This code is ours: the authors' script is not published. gp_comet and HASTE
   undistort the events with `calib.txt`, so the frames were undistorted too.
8. Runs on 3 CPUs: Ours 371 s, 1022 s and 776 s for the three sequences, SE(2)-only on `shapes_6dof` 549 s,
   Ours-B2B on `shapes_6dof` 481 s (stopped after this sequence for time; B2B is not in the criterion). Then the default demo on HEAD.

## Result

Fig. 5 at lifetimes 0.5 s / 1.0 s. Paper values are read from the figure. "Raw frames" is
a supplementary evaluation in which the frames are not undistorted.

| sequence | method | error paper | error ours | error, raw frames | ratio paper | ratio ours | ratio, raw frames | inliers/tracks |
|---|---|---|---|---|---|---|---|---|
| shapes_6dof | Ours | 2.85 / 3.05 | 1.08 / 1.02 | 2.04 / 2.43 | 0.92 / 0.93 | 1.00 / 1.00 | 0.96 / 0.91 | 25/25, 11/11 |
| shapes_6dof | Ours-B2B | 2.68 / 3.06 | 1.02 / 1.02 | 1.99 / 2.34 | 0.91 / 0.88 | 1.00 / 0.94 | 1.00 / 0.94 | 36/36, 16/17 |
| shapes_6dof | Ours-SE(2) | 3.12 / 3.46 | 2.44 / 2.71 | 2.62 / 3.18 | 0.41 / 0.18 | 0.72 / 0.62 | 0.74 / 0.58 | 42/58, 21/34 |
| shapes_6dof | HASTE | 2.48 / 2.84 | 1.08 / 1.10 | 2.20 / 2.38 | 0.85 / 0.75 | 0.82 / 0.82 | 0.81 / 0.71 | 50/61, 27/33 |
| poster_6dof | Ours | 2.81 / 3.62 | 0.77 / 0.99 | 1.64 / 2.33 | 0.89 / 0.84 | 0.98 / 1.00 | 0.98 / 0.97 | 46/47, 30/30 |
| poster_6dof | HASTE | 2.78 / 3.37 | 0.95 / 1.07 | 1.84 / 2.44 | 0.70 / 0.65 | 0.98 / 0.97 | 0.95 / 0.87 | 56/57, 37/38 |
| boxes_6dof | Ours | 2.23 / 3.12 | 1.24 / 1.48 | 1.82 / 2.20 | 0.85 / 0.77 | 0.93 / 0.90 | 0.93 / 0.79 | 43/46, 26/29 |
| boxes_6dof | HASTE | 2.50 / 3.21 | 1.41 / 1.60 | 2.14 / 2.51 | 0.77 / 0.54 | 0.91 / 0.73 | 0.91 / 0.79 | 64/70, 35/48 |

```
[fig5] C1 inlier error at 0.5 s: PASS
[fig5] C2 inlier ratio, pooled at 1.0 s 0.96: PASS
[fig5] C3 pooled ratio ours/HASTE 0.97/0.90 at 0.5 s, 0.96/0.83 at 1.0 s: PASS
[fig5] C4 shapes_6dof ratio at 0.5 s, SE(2) only 0.72, ours 1.00: PASS
[fig5] RESULT: PASS
```

- Ours and HASTE have similar errors, and Ours has the higher inlier ratio, as the paper says. Ours-B2B and Ours are close on
  `shapes_6dof`, also as in the paper.
- **Where the higher ratio comes from**: on the seeds that both methods still track at 1.0 s, the inliers are
  almost the same (Ours 66 of 69, HASTE 62 of 69; at 0.5 s 113 and 114 of 116). The advantage is mostly that gp_comet stops doubtful
  tracks and HASTE never does, which the paper also states.
- HASTE does better here than in the paper on `poster_6dof` (0.97 against 0.65 at 1.0 s). The seeds are different.
- Our errors are 1.0 to 2.6 px lower than in Fig. 5 for all methods except SE(2)-only (0.7 px). With raw frames they rise to 1.6 to 2.5 px, much
  closer to the figure, and so do several ratios (`shapes_6dof` at 1.0 s: Ours 0.91, HASTE 0.71; paper 0.93, 0.75). Did the paper
  compare undistorted event tracks with KLT on distorted frames? Not confirmed.
- Of the 90 seeds, Ours gave a non-empty track for 54 (`shapes_6dof`), 84 and 74; the others stopped in the first batches.
  At 1.0 s only 11 to 30 tracks per sequence remain, so single ratios have a wide uncertainty.

Default demo (HEAD, `config.yaml` as shipped except the track length, first of two runs; the second also PASS):

```
[demo] gp_comet on data/sample_data.zip (poster_6dof, 6 s to 10 s), output in /tmp/tmp.fYCW3AL2GP
[demo] run time 154 s, 24 event batches
[demo] track_1.txt: 0.32 s, (82.4, 31.9) -> (64.3, 28.9), events 3750 raw / 3264 compensated, contrast gain 2.88
[demo] track_2.txt: 0.33 s, (113.6, 129.3) -> (103.3, 117.4), events 5000 raw / 4414 compensated, contrast gain 2.74
[demo] track_3.txt: 0.32 s, (129.6, 53.1) -> (111.0, 43.7), events 8750 raw / 7642 compensated, contrast gain 2.75
[demo] track_4.txt: 0.22 s, (198.7, 35.8) -> (184.2, 21.5), events 7499 raw / 6530 compensated, contrast gain 2.25
[demo] track_5.txt: 0.33 s, (90.4, 40.5) -> (63.0, 39.7), events 5000 raw / 4509 compensated, contrast gain 3.78
[demo] 5 track files, 4 of at least 0.25 s, 4 of these sharper after compensation
[demo] RESULT: PASS
```

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/UTS-CAS__gp_comet.git
cd UTS-CAS__gp_comet
docker build -t gp_comet:demo .          # add --build-arg NATIVE=OFF for an image that runs on other x86-64 CPUs
docker run --rm gp_comet:demo   # default demo

# Fig. 5 protocol
bash docker/fetch_data.sh <data>         # shapes_6dof, poster_6dof, boxes_6dof (zip)
mkdir -p <out> && chmod 777 <out>
run="docker run --rm -v <data>:/data:ro -v <out>:/out -e OUT_DIR=/out gp_comet:demo"
for s in shapes_6dof poster_6dof boxes_6dof; do
  for m in haste ours b2b; do $run bash /opt/docker/run_benchmark.sh $s $m; done
done
$run bash /opt/docker/run_benchmark.sh shapes_6dof se2
$run python3 /opt/docker/evaluate.py /out shapes_6dof poster_6dof boxes_6dof --json /out/eval.json
$run python3 /opt/docker/check_fig5.py /out/eval.json
# speed patch: $run bash /opt/docker/check_cost.sh ; $run bash /opt/docker/check_speedup.sh
```

Here `shapes_6dof` and `boxes_6dof` were read from the bags of the dataset and `poster_6dof` from the zip; `prepare_sequence.py`
reads both.

## Limitations / notes

- **The metric and the seeds are ours.** The numbers are comparable with Fig. 5 in protocol, not track by track. The number of tracks
  in Fig. 5 (third column) cannot be compared: it depends on the number of seeds.
- The evaluation ran with `docker/speedup.patch`. The unpatched code was only run on the bundled sample and in the checks of step 5.
- Each method was run once per sequence. gp_comet adds random jitter to the events (`add_noise: 0.09`, random seed from the
  system), so a repeat gives different tracks (up to 3.9 px apart in the check of step 5).
- Not done: Zhu et al. [24] (MATLAB), Ours-B2B on `poster_6dof` and `boxes_6dof`, Fig. 4, `approx_only`, and Fig. 5 with HEAD.
- The default demo ends the tracks after 0.3 s (`config.yaml`: 5 s) to finish in about 3 minutes; `TRACK_LIMIT` changes it.
- HASTE: `tracker_type` `haste_correlation_star`, as in its README. In its app the test of `--centered_initialization` is inverted, so
  `false` was passed to start each tracker centred on its seed.
- `-march=native` is upstream's default (through cilantro): the image only runs on CPUs like the build host's unless built with
  `--build-arg NATIVE=OFF`. That build was tested on 2026-12-23: the default demo passes (245 s with 2 CPUs), and the programs
  contain no AVX instructions. It was not run on another CPU model.
- Containers ran with `--cpus=3` and builds with 2 jobs, on a host shared with other runs: times are only indicative.

## Reviewer note (2026-12-23)

- Result `partial` confirmed: the seeds and the evaluation code are ours, a speed patch was used, and the Zhu et al. baseline, B2B on two sequences and Fig. 4 were not run. The criterion was written at 01:51, before the first build, and was not changed.
- All 16 rows of the Fig. 5 comparison (errors, ratios, inliers, tracks) were recomputed from the raw track files and frames with a separate KLT script, with the same numbers.
- Control added in the review: a point that stays where its track starts would be an inlier in only 6 % of the cases of "Ours" at 0.5 s (7 of 118) and in none at 1.0 s. So the high ratios are not due to slow motion.
- The mean distance to KLT at the end of 0.5 s (instead of the RMS up to 0.5 s) is 1.24, 0.94 and 1.72 px for Ours; also below the values of Fig. 5. The definition of the error therefore does not explain the difference from the paper.
- The advantage over HASTE is small on common seeds (66 and 62 inliers of 69 at 1.0 s); it comes mostly from the tracks that gp_comet stops, as the log says.
