# Verify adaptive planets through MCP

## Current S10 check

On macOS use release binaries built from the same commit. From that checkout
run this focused check of both seeds on 200 initial volumes.

```sh
python3 -B @app/test/planet/verify_adaptive.py \
  --binary .out/app/derivean --engine .out/engine/derivean-engine-tests \
  --revision HEAD --volumes 200 --seed 42 --seed 43 --review
```

The [driver](../@app/test/planet/verify_adaptive.py) starts a separate headless
game and private profile per case. It lists instances and discovers the socket
tools. With `--review`, open each startup PNG at the printed path before
continuing. The [clock](../@app/test/planet/boundaries.py) divides Deep Time
into N = 14415511680000000 steps of 10 s. Inspect step 0 at revision 1,
request five steps together, then inspect step 5 at 50 s and revision 6.

The command runs four cases. For the two unmixed cases alone append
`--mixing-amplitude 0`. Use `--mixing-amplitude 0.01` for the mixed pair.
Explicit seeds apply at both amplitudes. Without seed selection the driver
runs 42 and 43 at 0.01 and only 42 at zero. Without a volume selection it
repeats the cases independently on 200, 800 and 3,200 initial volumes.
The larger runs can take hours. The printed directory under `.out/planet/`
contains `build.json` with both binary hashes, per-case screenshots, socket
observations, CPU replies and measurements, and the aggregate `results.json`.
Temporary profiles and their planet archives expire after the cases.

## What to compare

The globe and iron section both select A at (−2,496,000, 1,872,000, 2,340,000) m.
The second reading uses its antipode. Both views use a fixed unlit camera.
The driver checks screenshot pixels against screen queries and verifies the
inspector uses the same point and both box integrals as the fixed CPU query.
The half-widths are 100,000 m and 500,000 m. Carry the open inspector through
the advance and reject another command against the consumed revision. Zoom the
cut without changing the selection. Require identical point and box readings.
Check the radial depths against the archived surfaces and record changes in
the central ray crossings between 0 and 50 s.

At step 5 measure the signed height of vacuum along the ray through A. Sample
halfway across the gap when the equal-volume sphere lies outside the surface
and otherwise 50 km beyond the surface. The sign follows the current geometry.
A cube around a vacuum point can intersect matter. Check zero mass and
undefined intensive values in a second cube farther out.

At 0.01 find a shared same-layer face with different Fe fractions in the
current archive, preferring a face with an appended owner. Probe each interior
at one part in 10,000 of its altitude toward the opposite vertex. Require Fe
mass percentages to differ beyond roundoff and record local extrema and box
integrals at the face center. If the partition grew, inspect the appended
centroid nearest A and verify its ownership and CPU measurements. Otherwise
record `childQueryAndCpu.reason = noSplit`. Add `--require-child` to fail when
any selected case lacks that comparison. The [native control](planet-adaptation.md#reproduction-and-limits-of-the-check)
exercises a forced split separately. Compare the physical archive bytes before
and after the visits at step 5 to detect changes from observation.

Compare only cases with the same initial grid. Check identical initial supports
and masses at ±A. Two unmixed seeds must agree on the initial component table,
initial resultant acceleration and final XYZ velocity at both probes. Both
can move identically or stay at rest. For other pairs require distinct initial
component tables and report the two vector differences as magnitudes. Use the
[independent initial loads](motion-reference.md#independent-initial-load) and
[first step study](motion-reference.md#first-step-and-numerical-resolution) for
the direction of motion and the response to mixing.

The separate [CPU query](../@engine/test/planet-view/QueryPlanet.cpp) starts
from the same configuration for each target, reads S01 material, S04 state,
S05 field and S10 motion, and scans tetrahedra with a separate box clipper.
Compare A at both boundaries and any appended probe at step 5. Point values
match exactly except mass percentages, which allow four binary64 spacings
for a different arithmetic order. Box integrals allow a relative difference
of 5 × 10⁻¹⁰ for independent clipping and accumulation. Require exact zeros.

## Wall-clock limits

| Initial volumes | MCP start or +5 (s each) | CPU run to target (s) | Python CPU process limit (s) |
| ---: | ---: | ---: | ---: |
| 200 | 300 | 300 | 320 |
| 800 | 600 | 600 | 620 |
| 3,200 | 7,200 | 7,200 | 7,220 |

The socket client polls separately after each accepted command. Each individual
socket read still has a 30 s timeout. The native CPU deadline includes both
initialization and all steps to the target. Python allows 20 more seconds for
launch, direct queries and shutdown. A timeout fails the check.

These are finite test budgets. The [3D solve](initial-equilibrium.md#three-dimensional-check)
alone took 56.57 s on 800 volumes and 2,168.86 s on 3,200 without a batch
callback. The separate 3,200-volume 10 s control took three substeps with
one rejection. For a planning estimate assume four full attempts per 10 s,
two gravity evaluations per [smooth attempt](../@simulation/src/planet-motion-step/fn/TrialMotion.cpp)
and one extra evaluation per step. At [36.37 s per direct evaluation](motion-gravity.md#deterministic-pair-batches)
this gives 2,168.86 + 5 × 9 × 36.37 = 3,805.51 s for the solve and gravity
alone. The measurements used different configurations. Contact, recovery,
other work on the machine and further cuts can increase elapsed time. The
7,200 s deadline has not been validated by a full 3,200-volume run to 50 s.

## Historical S09 observations

At `c6c27ce5` the static driver used N = 16. Its step 5 represented
1,427,500,000 Julian years. The unchanged unmixed tables, negative vacuum
height in the 800-volume reference and mandatory appended child on the mixed
800-volume seed 42 case belong to that setup. See the [earlier replay](adaptive-replay.md)
and [current motion measurements](motion-live.md) for their respective scopes.
