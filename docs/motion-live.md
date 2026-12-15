# Observing the moving planet through MCP

The [production check](../@app/test/planet/verify_motion.py) measures a paused
planet, the same material after a jump, and continuation in another process.
Use a macOS arm64 build of the named revision. From that checkout run

```sh
python3 -B @app/test/planet/verify_motion.py --binary .out/app/derivean \
  --revision HEAD --seed 42 --volumes 200 --step-seconds 10 --review
```

The two headless instances share a private profile under `.out/planet/motion-*`.
The report identifies binary SHA-256, revision, platform and settings. Each process
checks the instance list and socket tools, decodes the startup screenshot and pauses
with `--review`. Open the PNG before continuing. Measure only an available world.

Run `python3 -B @app/test/planet/compare_motion.py BEFORE AFTER` on two completed six-step
runs. Recheck each archive, projected depths, temperatures and pixels at the same seed,
grid, mixture, intervals, fixed XYZ sites and globe camera. Report after minus before
at 0 and 5 steps separately, plus process times, memory, voxel, texture and support.
Within either build, replay still requires exact physical bytes.

## Physical time and controls

Send N as a decimal string over MCP. Each Deep Time step spans 144155116800000000/N seconds.
With N = 14415511680000000 the first five steps end at 50 s, revision 6. The next ends at
60 s, revision 7. A different N changes the ordered intervals even at a matching elapsed time.

1. Start at revision 1. Save before and after the globe, local voxel and section visits.
   Request five steps, disconnect and reattach. Check the skipped revision and selected
   material before changing the view. Repeat the visits and save step 6 as well.
2. In another process restore step 5, repeat the measurements and take one step.
   Instantaneous diagnostics must match. Work is unavailable on load until the next interval.
3. Restart from the same initial conditions with single steps and no visits. Check all six
   balances and compare the jump's last interval to steps 4–5. It describes only that interval.

Check [archive v2](motion-archive.md), simulation version 3, length, CRC, writer, clock,
configuration and table extents. Zero only the writer identity and omit the checked CRC.
Compare all other bytes including corners, momenta, gradient rows and exact time.
Report the first differing offset. At step zero require rest and no gradients.

## Independent measurements

[The Python reader](../@app/test/planet/diagnostic_archives.py) integrates
the archived tetrahedra directly. For uniform density, mass m, centroid c,
volume V, total momentum p and momentum-density gradient G, set
`rᵢ = cornerᵢ − c` and `dᵢ = V G rᵢ` in kg m/s. The four offsets sum to
zero. From [Powell and Abel, 2015, equations 3.2 and 3.3, p. 15](https://arxiv.org/pdf/1412.4941#page=15)
and the [tetrahedral moment contract](credits.md#geometry-and-numerical-methods),
the centered quadratic mean is one twentieth of the four corner products.
The reader evaluates

- `K = (p·p + Σ dᵢ·dᵢ / 20) / (2m)` in J
- `L = c × p + Σ rᵢ × dᵢ / 20` in kg m²/s about the planet-frame origin
- `v(x) = (p + V G (x − c)) / m` in m/s.

This scope requires uniform component and internal-energy densities.
A unit right tetrahedron of density 1 kg/m³ with zero mean velocity and
`vᵧ = ±(x − 1/4 m) / 1 s` has K = 1/320 J and
L = ±(1/480, 0, 1/160) kg m²/s. Reversing the gradient reverses L only.
The reader rejects unsupported gradient tags and noncanonical rows.

For independent binary64 reductions allow 16 machine epsilons on the
magnitude of the contributing terms, including absolute products before
angular cancellation. Planetary coordinate reconstruction allows eight
spacings of the largest input coordinate for subtraction and projection.
Palette and emission comparisons allow one 8-bit code for shader rounding.
Replay bytes must match exactly. The [balance reader](../@app/test/planet/motion_balance.py)
checks ΔU, ΔK, ΔP and ΔL against the published endpoint sums, exactly without
remap and with the [S09e](material-refinement.md) relative budget per repair otherwise.
For [energy](motion-balance.md#energy-and-work) take P and B as absolute pressure and
gravity work sums. MCP lacks the individual gravitational load impulses needed by
[replay](motion-replay.md). Require P ≤ E ≤ max(P,B) for the published exchange E,
with equality at the upper end for zero opening momentum without remap. For P or B
positive require the exact allowance 0.001 E, even if E = 0. Check the total residual
against that allowance. With B positive bound the gravity discrepancy by 0.001 min(B,E).
Allow 16 spacings for separately rounded terms of work identities with positive budgets.
With no work, subtract the changed potential's 32ε storage allowance before checking
the kinetic residual and cap the remainder by 32ε of both kinetic stocks.

MCP omits absolute impulse sums. For these short runs use M Δt times each peak endpoint
acceleration, adding M times peak corner speed for momentum. Use the farthest reported
peak position as arm and Δt times the momentum scale divided by mass as travel.
Apply the [transport budgets](motion-balance.md#state-impulses-and-transport) independently
of reported displacement. Recompute center displacement from both archives. Compare
sampled pressure work with ΔU, impulses with ΔP and the signed remainder against
unsampled absolute work. Require at least one surviving sampled slot. These checks
cannot certify private drifts.

Use fixed XYZ sites A = (−2496000, 1872000, 2340000) m and −A. At A select the cut with
angle zero and zoom one. Check pressure, mean speed and three acceleration layers, including
the pixel inside the open marker. Distinguish S05 acceleration at XYZ from the acceleration
of a material owner. Check the latter's pressure and gravity sum, mean velocity, velocity
at the probe, local work and archived geometry. Track an owner while its slot retains the
same constituents and masses.
Only [pre-drift cuts](planet-adaptation.md#subdivision-and-publication) can commit.
Reverse each shared split by pairing its retained and appended slots in order.
Replay those cuts on the opening archive with exactly averaged coordinates rounded
once to binary64. Check both endpoints of the reported displacement and the maximum
over every corner. Reject incomplete or ambiguous pairings.
To test the reader alone, bisect the X edge from 6000000 to 6000004 m at Y = Z = 0.
Move the common midpoint 0.25 m along Y. Either child can report the maximum.
Replacing the start with the origin and recomputing the distance must fail.
A work sample containing only the appended child must also fail.

[The archive projection](../@app/test/planet/archive_projection.py) independently sums volumes and
mass moments for equal-volume radius and mass center. Cancel matching interior vertex triples
on the conforming mesh. On the plane normal to each radial ray the signed areas subtended by
the projected edges are proportional to barycentric weights. Interpolate vertex distances.
Compare the first surface beyond each buried probe with MCP depth. Use interior points away
from tangencies and require matching triangulations on internal faces.

With longitude 0.63 rad, latitude 0.31 rad, zoom one and daylight off, sample the central
globe ray 0.0625 m on either side of the exposed surface. The local orthographic center
pixel has its own ray. Check the S01 crossing, the native 0.125 m voxel by ray and index,
exposed texture source, S04 temperature, emission, Jolt contact and verified support
independently. A collision alone provides no evidence of structural strength.

[The pixel check](../@app/test/planet/surface_color.py) integrates the frequency form of Planck
radiance at the observed temperature with the [independent reader](../@simulation/test/material/BlackbodyReference.py).
See [CIE 17-24-005, the SI constants, CIE 018:2019 Table 6 and ICC A.7–8](credits.md#thermal-surface-rendering).
Check the bundled observer against the digest of every fifth original CSV row packed as
four little-endian binary64 values each. Integrate every bundled row with 5 nm weight.
Use 0.5 grey display emissivity and [exposure](globe-render.md#exposed-matter) as display assumptions.
Repeat the [1 nm CSV procedure](thermal-rendering.md#visible-radiance) at the observed temperatures.
Across seven paired captures the largest channel difference between 5 nm and 1 nm sampling
was below 1.07 × 10⁻⁶ of peak radiance. Both integrations gave the same 8-bit values.

## Historical boundaries before the S07 correction

Seed 42 on macOS arm64 with mixing 0.01. For control `c6c27ce5` (simulation v2)
use N = 1441551168000000 and the original socket reader at refinements 0 then 1
in one headless process. Record both sites at steps 0 and 5. For `fb2a7577` use
10 s steps. Times run to observed pause including reconnect on the moving run.

| Build | Initial → final volumes | Steps 0–5 | Creation (s) | Jump (s) | Central ray radius at 0 → 5 (m) |
| --- | --- | --- | --- | --- | --- |
| Control | 200 → 202 | 0–500 s | 0.895 | 0.725 | 6262196.632 → 6262196.632 |
| Control | 800 → 802 | 0–500 s | 3.341 | 2.981 | 6439689.600 → 6439689.600 |
| Moving | 200 → 200 | 0–50 s | 2.226 | 6.321 | 6262196.632 → 6269937.257 |

The control peaked at 117981184 bytes. The moving writer and reader peaked at 117506048 and
115539968 bytes. Loading step 5 took 0.440 s. At A, pressure went from 84.087566 to 82.957023 GPa
in 50 s. The initial resultant was 1.629951 m/s². Replay and restored continuation matched exactly.

## Corrected S07 on 200 volumes

Before 3D relaxation on macOS arm64 at `45c33794` use seed 42, mixing 0.01 and steps of 10 and 100 s.
The game SHA-256 was `4f0444819562a6fba1275b0b40ea70b2cb1e06d6cdaf4510529b0fe86aedc78c`.
Both start at rest. Verify four [cube-root mass intervals](hydrostatic.md) with mass shares
(1, 7, 19, 37)/64, 30% Fe and 70% forsterite globally. The pre-relaxation projection gave equal
density within each depth class across angular faces. Use the [2⁻⁴⁰ projection allowance](initial-graph.md)
plus [16 binary64 epsilons for component exchange](seeded-matter.md). Recompute center, radii and depths.
The independent CPU queries in `verify.py` repeat both historical XYZ probes for seeds 42 and 43,
the seed 0 site and the optional 3200-volume site on their own grids.

| Step | Start (s) | Jump (s) | Writer peak (bytes) | Radius change along the ray (m) | K after 5 steps (J) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 s | 1.381 | 7.268 | 116129792 | +22.256 | 2.277510 × 10²⁶ |
| 100 s | 0.961 | 50.592 | 111771648 | +15878.729 | 5.595515 × 10²⁷ |

Both start with equal-volume radius 6307097.577 m and measured surface radius 6273654.220 m.
Against the [independent spherical reference](initial-reference.md), the four-shell radius error
was −23216.839 m. The earlier −34735.505 m applies only to the original S07. At A the initial
resultant was 0.140334 m/s². Pressure and temperature went from 76.928300 GPa and 4077.123 K to
76.979690 GPa and 4077.810 K at 50 s. Owner 100 moved by (29.790, −85.176, 147.926) m.
Its volume decreased by 7.82431 × 10¹⁴ m³. The center voxel went from (38621202, 28159288,
15310659) to (38621340, 28159388, 15310713). Contact minus S01 distance went from +0.099070 to
−0.046509 m. At 500 s in the second run, A read 76.580482 GPa and 4072.471 K. Globe and native
colors agreed at 0, 50 and 500 s with (129, 88, 47), (129, 89, 47) and (126, 86, 45). Support was absent.

Both jumps, single-step replays and new-process restores agreed byte for byte at shared boundaries
through 60 and 600 s respectively. Each 10 s interval took one substep. Each 100 s interval took seven
accepted substeps after six cuts. Among the seven sampled boundaries of the 100 s run, the highest
pressure was 155.447 GPa at 500 s. The last energy residual was 7.5310 × 10²² J within 7.6617 × 10²⁵ J.

[PlanetBindings](../@engine/src/planet-run/fn/PlanetBindings.cpp) increments `motion.rejectedSubsteps`
for every cut. Each replaces one interval with two, so six subdivisions give seven accepted intervals.
The [duration check](../@simulation/src/planet-motion-stage/fn/AdvanceMotionStage.cpp) can request
a cut **before** calling `trialMotion`. A computed trial can also fail and request a cut. Neither
contributes time or work. Socket counters combine the two causes. The direct [law control](../@simulation/src/planet-motion/fn/AdvanceMotion.cpp)
chooses the shorter duration first and counts failed stage attempts separately.

## Corrected S07 on 800 volumes

Use `--volumes 800 --step-seconds 10 --first-interval`. At `45c33794` both fixed probes passed
at 0 and 10 s with seed 42. Owners 403 and 451 started at depth 2306911.168 m. At A, pressure
went from 76.891809 to 76.892465 GPa. The ray radius increased by 4.414 m. One accepted substep
with zero cuts gave K = 4.322034 × 10²⁴ J and residual −1.08855 × 10²⁰ J within 3.11950 × 10²³ J.
Creation took 7.105 s, the step 7.454 s, and the process peaked at 120733696 bytes. No restart.

## Relaxed initial geometry

At `455d2b41` [relaxation](../@simulation/src/initial-equilibrium-trial/fn/Evaluate.cpp) moves vertices at fixed
mass. Compare corresponding descendants of the 20 congruent [initial faces](../@simulation/src/hydrostatic-geometry/fn/ShellSurface.cpp)
by mass within 2⁻⁴⁰. Require positive volumes and exactly 20 × 4ʳ exposed faces for refinement r. On 200
volumes at seed 42 the innermost densities spanned 6071.663–6240.161 kg/m³. At 0 s, A gave 76.654247 GPa,
4073.379 K and 0.004479 m/s². With `--first-interval`, creation took 5.458 s. The pressure acceleration
screenshot timed out after 30 s before the first advance. [Both repeats on `b524d013`](planet-delivery.md#motion-after-three-dimensional-relaxation)
used the same initial matter and retained the 30 s socket timeout.

At `3db60584` repeat the 200-volume command above with `--first-interval`. The physical bytes at
0 and 10 s matched `b524d013`. Six owners passed. The largest displacement was 3.383208 m.
Pressure determined E. The energy residual was −1.66585 × 10¹⁸ J within 4.67108 × 10²² J.
Creation took 3.048 s, the step 0.721 s and peak resident memory was 112132096 bytes.

## Sensitivity at 100 s per step

Run the opening command with `--step-seconds 100` at `b524d013` and `dd9bdc81`, then use
`compare_motion.py`. Both started from identical physical bytes. With the [pressure increment check](../@simulation/src/planet-motion-stage/fn/PressureChange.cpp),
accepted counts changed from 8, 7, 8, 7, 7, 7 to 9, 9, 10, 10, 11, 11. The latter match
[native replay](motion-replay.md#3d-s07-initialization). Other solver changes also separate these builds.
Peak sampled pressure was 160.932004 GPa at 400 s. At 600 s the last energy residual was
4.00510 × 10¹⁹ J within 4.00147 × 10²⁴ J. Jump, single steps and restored continuation matched
byte for byte within the build. Creation, jump and load took 3.041, 45.880 and 1.051 s on
shared hardware. Writer and reader peaked at 118210560 and 119013376 bytes.

At 500 s pressure at A fell by 144464 Pa between builds. The central globe ray hit 0.15312 m
farther out (1.225 voxel widths). The local +X face hits fell on opposite sides of both the
Y = 3543630 m and Z = 1926728.75 m grid planes. The voxel changed from (38881452, 28349039,
15413829) to (38881452, 28349040, 15413830). Collision minus S01 distance changed from
−0.09754 to +0.04097 m. Neither hit verified support. Owner 190 supplied both textures.
The identifier changed from 1859213847094956947 to 6304185943137086337 and temperature
from 2866.670111 to 2866.669345 K. At fixed exposure the two radiances rounded to the
same globe and local RGB (128, 88, 46).

## Other production checks and limits

- [Adaptive checks](planet-adaptive-checks.md) compare seeds on each grid. Zero mixing permits rest.
  Use the [native seed and amplitude controls](motion-reference.md#independent-initial-load) for
  independent initial forces and [first direction](motion-reference.md#first-step-and-numerical-resolution).
  The adaptive, restart and voxel drivers report appended child coverage. Use `--require-child`
  for a mandatory CPU and socket comparison in each adaptive case. No split occurred above.
  The [native subdivision control](motion-archive.md) exercises a moving split and restoration.
- `verify_motion.py` and `verify_planet_diagnostics.py` accept `--terminal-archive`,
  as do the restart and voxel matrices. Use a separate native v2 boundary with
  matching seed, grid, mixture and version and its own positive N at k = N.
  A [prepared condition](../@engine/test/planet-restart/FinalIntervalControl.hpp)
  uses k = 1 matter. Load and re-save unchanged, verify exact matter on entry,
  then take two 1/128 s steps. This tests no preceding history. Without this
  input the reports cover Deep Time only.
- For [stellar light](planetary-light.md) use a fresh output directory.
  `python3 -B @app/test/planet/verify_stellar_light.py .out/app/derivean .out/stellar-headless --headless --review`
  checks the [50 s reference](../@engine/test/planetary-light/ReferenceLight.cpp)
  on 800 volumes, 954.724823 W/m² normal flux at 150956337189.51 m, facet and
  voxel orientations, occlusion, zero flux with daylight disabled and split replay.
- The [earlier 100 s control](motion-protocol.md#historical-pressure-rejection) on `588e5bbf` reached
  the 170 GPa applicability limit near 110.842 s and retained the 100 s boundary. This applies to
  the original initial state. No run above tests longer histories, Day Time or Windows.
