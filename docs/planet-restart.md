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

`--measure` adds matched seed 42, 800-volume, 16-step games with and
without a step 5 save. Both perform the same view and state probes and
then advance to 10. The results record the file size, command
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
