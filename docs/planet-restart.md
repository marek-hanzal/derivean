# Verify planet restart

Run the [socket driver](../@app/test/planet/verify_restart.py) from a checkout
on macOS with a release game binary. Supply the commit used to build the
binary. The driver records the platform, commit and binary SHA-256.

```sh
python3 -B @app/test/planet/verify_restart.py \
  --binary .out/app/derivean --revision HEAD --measure
```

The driver starts private `--mcp --headless` children and calls the
[native socket tools](planet-control.md#saving-and-loading). It verifies
that Foundation resolves the isolated profile before starting a child.
Each validation uses unique named slots under `.out/planet/`. The driver
removes the temporary profiles and retains screenshots, JSONL observations
and result files in the printed directory. Use `--seed 42 --volumes 800` to
repeat one pair. Run on an otherwise idle machine for performance comparisons.

## Physical state and view

Within each 200-, 800- or 3,200-volume grid for seeds 42 and 43, compare an
uninterrupted headless process, a writer and a reader. The writer exits
normally and removes its socket before the reader starts with no planet.
The reader compares the seed, revision, exact clock, point and constituent
counts, full archive and the same globe and section after loading the
four boundaries below.

| Boundary | Exact physical time | Continuation |
| --- | --- | --- |
| Step 0 of 16 | 0 Julian years | Advance to 1, then to 5 to reproduce refinement from the year-zero archive. |
| Step 5 of 16 | 1,427,500,000 Julian years | Advance to 6 and compare against an uninterrupted step. |
| Step 16 of 16 | 4,568,000,000 Julian years | Enter Day Time while preserving the original Deep Time boundary. |
| Day Time after interval 37 | Age at step 16 plus 37/128 s | Confirm the next 1/128 s against the uninterrupted process. |

The year-zero probes use (−2,496,000, 1,872,000, 2,340,000) m and its
antipode. The later probes use an appended child's centroid and its
antipode. The writer selects the child in the inspector and queries the
far site out of view. After the load, select the far site first, then
restore the same camera and cut through the child. Compare both sites'
point values, containing geometry and 100 km and 500 km half-width
integrals. At step 5 also compare the archived common face of the two
partitioned parents, the probe on each side and the extrema of these
readings. Match the central RGB area and verify two projected pixel
samples in each view against screen queries. The output retains the exact
XYZ coordinates and the original 1440 × 900 screenshots.

Compare every byte of the v2 envelope and payload after normalizing the
writer identity. Check the original checksum separately. This covers the
actual tetrahedra, conserved quantities, initial configuration, physical
versions, revision and clock. The separate [affine restart and
continuation checks](adaptive-replay.md) exercise stored gradients and
a calculation sensitive to their fine-scale variation under different
worker counts.

## Rejection and publication

On the first selected pair, load a missing slot, a truncated archive, a
file one byte above the 64 MiB limit, an incorrect checksum, a v1 version,
and an incompatible graph version.
Also test a component-range error, coincident vertices and zero mass in
one point. The malformed payloads have updated checksums so table and
physical checks must reject them. The previous run, boundary, view and
physical payload must survive every rejection. The resumed step must
still match the uninterrupted process.

Switch the running game to a different seed and grid, then load the
saved final Deep Time boundary. Verify the replacement selects a new
identity, correctly publishes the archived state and rejects a command
issued against the superseded run.

## Measurements

`--measure` adds a matched pair of 16-step games for every selected seed
and grid, one with a step 5 save and one without. Both perform the same
view and state probes and then advance to 10. The results record the file size, command
acknowledgement, time to terminal save or load status, the phase and
round trip of each state poll, and each child's peak resident bytes from
`wait4`. The client includes socket work and polling delay in the timing.
A save that finishes before the first state poll yields only a
post-completion observation.

The [format](planet-archive.md) sets a 64 MiB ceiling and defines how to
compute space from the actual point and gradient counts. Whole-planet
play currently publishes homogeneous tetrahedra. The controlled affine
restart check covers nonzero coefficients and physical continuation.
Window input response and Windows require their own measurements.

## macOS arm64 measurements

All six seeded cases passed with the production game built from
`6940ca0fda021de5ee9053fc0cdf1921832d4dff` on macOS 27.0.1. The game SHA-256
was `1c90b9de9428fc5f135efe99958d1b47ce6e96e944cd9ab5fff6958ef2a95e61`.
The two seed jobs used separate profiles and shared the machine with other
verification. Reopening compared the v2 payload, the two site and integral
readings and the screenshots at all four boundaries. Rejected loads also
left the previous state byte-identical. The reader resumed from year zero,
the subdivided step 5 and Day Time.

| Seed | Initial → step 5 points | Step 0 / 5 bytes | Step 5 save ms | Step 5 load s | Pending state probes / median ms | Peak continuous / writer / reader MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 42 | 200 → 202 | 32,915 / 33,249 | 34.14 | 0.755 | 22 / 10.45 | 14.1 / 102.9 / 102.5 |
| 42 | 800 → 802 | 131,315 / 131,649 | 35.44 | 3.127 | 94 / 9.95 | 18.9 / 99.7 / 101.3 |
| 42 | 3,200 → 3,202 | 524,915 / 525,249 | 53.58 | 28.775 | 827 / 10.76 | 35.3 / 124.7 / 117.0 |
| 43 | 200 → 202 | 32,915 / 33,249 | 35.64 | 0.746 | 22 / 10.31 | 14.2 / 100.1 / 101.2 |
| 43 | 800 → 802 | 131,315 / 131,649 | 46.38 | 3.136 | 94 / 10.01 | 19.3 / 104.8 / 101.6 |
| 43 | 3,200 → 3,202 | 524,915 / 525,249 | 49.47 | 21.739 | 628 / 11.33 | 36.1 / 124.6 / 116.1 |

The largest file was the 3,202-point Day Time archive at 525,251 bytes,
0.783% of the 64 MiB limit. For each grid and seed, the two added points
account for 328 bytes and the longer exact-time representation adds six
bytes between step 0 and step 5. The most expensive observed load was the
3,200-point year-zero boundary at 29.284 s, including reconstruction
and observation by the client. A 64 MiB plus one byte input was rejected
before decoding. The live test covers the production refinement cap.
The separate affine fixture covers persistence of spatial coefficients.

In each matched pair the first state poll found the save complete. Thus the
state round trips below cover post-save response. Load polling in the first
table measures state response while a load was pending.

| Seed | Initial points | State round trip with / without save ms | Step 5 → 10 with / without save ms |
| --- | ---: | ---: | ---: |
| 42 | 200 | 18.86 / 18.12 | 37.26 / 36.14 |
| 42 | 800 | 17.98 / 18.48 | 35.79 / 35.91 |
| 42 | 3,200 | 17.57 / 18.08 | 36.04 / 36.78 |
| 43 | 200 | 15.95 / 17.68 | 36.56 / 37.44 |
| 43 | 800 | 16.31 / 16.42 | 37.21 / 33.69 |
| 43 | 3,200 | 18.92 / 18.45 | 37.47 / 37.56 |
