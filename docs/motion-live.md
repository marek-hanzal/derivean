# Observing the moving planet through MCP

The [production check](../@app/test/planet/verify_motion.py) measures a paused
planet, the same material after a jump, and continuation in another process.
Use a macOS arm64 build of the named revision. From that checkout run

```sh
python3 -B @app/test/planet/verify_motion.py --binary .out/app/derivean \
  --revision HEAD --seed 42 --volumes 200 --step-seconds 10 --review
```

The runner records the binary SHA-256, source revision, platform and run
settings under a fresh `.out/planet/motion-*`. It uses private headless
instances, isolated save slots and no desktop window. For each visual
process it checks the instance list and socket tools, copies and decodes
the initial screenshot, and pauses for inspection with `--review`. Open the
printed PNG before continuing. Measurements start only after the world is
available. The two processes share only the private profile. Keep the
observations, images, archives and timing reports together.

For a change to the initial state, keep both completed directories.
Run `python3 -B @app/test/planet/compare_motion.py BEFORE AFTER` with
the two paths in that order. The reader rechecks each archive, projected
depths, temperatures and pixels. It requires the same seed, grid, mixture,
intervals, fixed XYZ sites and globe camera. It reports after minus before
at 0 and 5 steps separately, plus process times, memory, voxel, texture
and support observations. Across versions the changes are measurements.
Within either build, replay still requires exact physical bytes.

## Physical time and controls

For Deep Time the step count N divides 144 155 116 800 000 000 seconds.
Send N as a decimal string over MCP. The short run uses
`N = 14415511680000000`, a 10 s step. A request for five steps ends at
50 s, revision 6. The next step ends at 60 s, revision 7. A different N
changes the ordered physical intervals even at a matching elapsed time.

1. Start at revision 1. Save before and after the globe, local voxel and
   section visits. Request five steps, disconnect and reattach to that
   private instance. Check the skipped-revision diagnostic and the
   selected material before changing the view. Repeat the visits and save
   the next step as well.
2. Start a new process. Restore step 5, repeat the measurements and take
   one step. The instantaneous diagnostics must match. Previous work is
   unavailable on load. The next accepted interval produces new work.
3. Start the same planet again. Advance one step per request without the
   visits, retaining all seven boundaries. Compare the jump's last
   interval to steps 4–5 and check all six balances. The newest interval
   alone cannot describe all five steps of a jump.

[Archive v2](motion-archive.md) and simulation version 3 are independent.
Verify their identifiers, length, CRC, writer, clock, configuration and
table extents. Zero only the writer identity and omit the already checked
CRC. Compare every remaining byte, including corners, momenta, gradient
rows and exact time. A mismatch reports its first byte offset. Initial
rest and a lack of gradients apply at step zero. Later states can move.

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
These allowances do not apply to replay bytes. For accepted work, compare
against the [published energy budget](motion-monitor.md#work-and-balance)
and allow 16 spacings of the exchange for separately rounded terms.

Use fixed XYZ sites A = (−2496000, 1872000, 2340000) m and −A. At A select
the cut with angle zero and zoom one. Check pressure, mean speed and the
three acceleration layers, including the pixel inside the open marker.
The S05 acceleration at XYZ is a separate quantity from the acceleration
of a material owner. Check the latter's pressure and gravity sum, mean
velocity, velocity at the probe, local work and the archived geometry.
Follow a selected owner only while its constituent inventory is retained.
After refinement the previous archive can bound displacement using retained
owners but cannot provide the unseen initial corners of a new child.

[The archive projection](../@app/test/planet/archive_projection.py) sums
occupied volumes and mass moments independently for the equal-volume
radius and mass center. Cancel matching interior vertex triples on the
conforming mesh. On the plane normal to each radial ray, the three signed
areas subtended by the projected edges are proportional to the barycentric
weights of the ray. Interpolate the distances of the vertices along the ray
and take the first surface beyond the buried sample. Compare that radial
depth with MCP. This check uses interior probes, away from tangencies, and
requires matching triangulations on internal faces.

The globe uses longitude 0.63 rad, latitude 0.31 rad, zoom one and daylight
off. Query the central ray and sample 0.0625 m on either side of the
exposed surface. The center pixel of the local orthographic view has its
own ray. Check the S01 plane crossing, the native 0.125 m voxel queried
by ray and index, exposed texture source, S04 temperature, emission, Jolt
contact and verified support independently. A voxel collision alone
provides no evidence of structural strength.

[The pixel check](../@app/test/planet/surface_color.py) integrates the
frequency form of Planck radiance at the observed temperature with the
[existing independent reader](../@simulation/test/material/BlackbodyReference.py).
See [CIE 17-24-005, the SI constants, CIE 018:2019 Table 6 and ICC A.7–8](credits.md#thermal-surface-rendering).
Check the bundled observer against the digest of every fifth original
CSV row packed as four little-endian binary64 values each. Integrate every
bundled row with 5 nm weight. Apply the 0.5 grey display emissivity and
[exposure](globe-render.md#exposed-matter). This predicts pixel values
from the selected S04 sample, without treating display assumptions as
measured optical properties. To compare resolution, follow the
[1 nm CSV procedure](thermal-rendering.md#visible-radiance) with the
observed temperatures. Across the seven paired globe and local captures
below the maximum channel difference between 5 nm and 1 nm sampling
was below 1.07 × 10⁻⁶ of peak radiance. Both integrations gave the same
8-bit values.

## Historical boundaries before the S07 correction

These are single observations on macOS arm64 with seed 42, mixing 0.01.
The control used `c6c27ce5`, simulation version 2, N = 1441551168000000
(100 s per step). Reproduce on that revision through its own socket and
archive reader. Start with surface refinements 0 and then 1 in the same
headless process, record the sites above at step zero, request five steps
and repeat after pausing. The moving build was `fb2a7577` with the explicit
10 s setting, before the stellar display change. Wall times cover a
request through observed pause, excluding later image inspection. The
moving jump includes reconnecting. The two time spans and workloads differ.

| Build | Initial → final volumes | Steps 0–5 | Creation (s) | Jump (s) | Central ray radius at 0 → 5 (m) |
| --- | --- | --- | --- | --- | --- |
| Control | 200 → 202 | 0–500 s | 0.895 | 0.725 | 6262196.632 → 6262196.632 |
| Control | 800 → 802 | 0–500 s | 3.341 | 2.981 | 6439689.600 → 6439689.600 |
| Moving | 200 → 200 | 0–50 s | 2.226 | 6.321 | 6262196.632 → 6269937.257 |

The control had zero kinetic energy at both boundaries on each grid.
At A the 200-volume control read 84.087566 GPa and 4169.978 K at both
times. Peak resident memory was 117981184 bytes across its two runs.
The moving writer and reader peaked at 117506048 and 115539968 bytes
respectively. Loading step 5 took 0.440 s.

In the 200-volume moving run, A stayed inside owner 100. Its centroid
shifted by (360.912, 1082.026, −1644.083) m in 50 s. Volume increased by
1.5886183 × 10¹⁶ m³, pressure went from 84.087566 to 82.957023 GPa and
temperature from 4169.978 to 4155.616 K. At step 5 the speed at A was
75.398 m/s. The magnitude of the owner's mean velocity was 78.587 m/s.
The resultant acceleration decreased from 1.629951 to 1.448799 m/s².

With the original S07 the equal-volume radius went from 6295578.911 to 6298656.959 m.
The mass center moved less than 10⁻⁹ m from the origin. Independently,
the central ray radius increased by 7740.625 m. The selected native voxel
changed from (38550669, 28107860, 15282697) to (38598321, 28142604,
15301588). Its exposed forsterite texture identifier changed from
`11949942379620927025` to `8670170113986297013`. Collision distance minus
the S01 ray distance changed from +0.025370 to −0.029517 m. Both support
queries missed. At the surface, 3206.307 K at step 0 and 3163.665 K
at step 5 gave emission-only colors (168, 124, 78) and (163, 120, 74)
respectively on both globe and native voxel. The step 5 observations
repeated after restoration.

Each of the six intervals used one accepted substep with zero retries.
The moving archives contained 600 momentum-gradient rows after step 1.
At 50 s and 60 s, K was 4.902961 × 10²⁸ and 6.781372 × 10²⁸ J. The last
interval energy residuals were −4.98748 × 10²³ and −5.47000 × 10²³ J,
within 7.44819 × 10²⁵ and 8.80387 × 10²⁵ J respectively. The jump,
single requests and restoration routes agreed byte for byte at shared
boundaries. These checks cover consistency and continuation, without
establishing the physical accuracy of the initial relaxation.

## Corrected S07 on 200 volumes

On macOS arm64, repeat the command above on `45c33794` with seed 42 and
mixing 0.01. Change only `--step-seconds` to 100 for the second run.
Both start at rest. The archive check verifies four [cube-root mass
intervals](hydrostatic.md) with mass shares (1, 7, 19, 37)/64, 30% Fe
and 70% forsterite globally. On each shell, compare mass per volume
across angular faces separately for each projected depth class.
Use the [2⁻⁴⁰ projection allowance](initial-graph.md) plus [16 binary64
epsilons for component exchange](seeded-matter.md). Recompute the mass
center, radii and depths for both visits. The independent CPU queries in
`verify.py` repeat both historical XYZ probes for seeds 42 and 43, the
seed 0 site and the optional 3200-volume site on their own grids.

| Step | Start (s) | Jump (s) | Writer peak (bytes) | Radius change along the ray (m) | K after 5 steps (J) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 s | 1.381 | 7.268 | 116129792 | +22.256 | 2.277510 × 10²⁶ |
| 100 s | 0.961 | 50.592 | 111771648 | +15878.729 | 5.595515 × 10²⁷ |

Both start with equal-volume radius 6307097.577 m and measured surface
radius 6273654.220 m. Compared with the [independent spherical reference](initial-reference.md),
the four-shell radius error was −23216.839 m. The earlier −34735.505 m
applies only to the original S07. At A the initial resultant was 0.140334 m/s².
Pressure and temperature went from 76.928300 GPa and 4077.123 K to
76.979690 GPa and 4077.810 K at 50 s. Owner 100 moved by (29.790,
−85.176, 147.926) m. Its volume decreased by 7.82431 × 10¹⁴ m³.
The center voxel went from (38621202, 28159288, 15310659) to (38621340,
28159388, 15310713). Contact minus S01 distance went from +0.099070 to
−0.046509 m. At 500 s in the second run, A read 76.580482 GPa and
4072.471 K. Globe and native colors agreed at 0, 50 and 500 s with
(129, 88, 47), (129, 89, 47) and (126, 86, 45). Support was absent.

Both jumps, single-step replays and new-process restores agreed byte for
byte at shared boundaries through 60 and 600 s respectively. Each 10 s
interval took one substep. Each 100 s interval took seven accepted
substeps with six rejected trials. Among the seven sampled boundaries
of the 100 s run, the highest reported pressure was 155.447 GPa at 500 s.
At 600 s the last energy residual was 7.5310 × 10²² J within 7.6617 × 10²⁵ J.

## Other production checks and limits

- `verify.py`, `verify_adaptive.py` and `verify_spatial_interaction.py`
  retain fixed-site and initial reference checks. At later times they use
  the current corners and compositions, testing appended owners when a
  split actually occurs. Each grid is a distinct initial world.
- `verify_planet_diagnostics.py` compares the short history with passive
  reads, an unread client and restart. `verify_restart.py` and
  `verify_voxel_visits.py` retain their longer matrices separately.
  All three accept `--terminal-archive` for additional Day Time checks.
  Supply a complete native Deep Time save matching the selected seed,
  grid, mixture, version and N. The runner verifies a private copy through
  load and re-save before entering Day Time. Without this input the
  reports cover Deep Time only. The runner never edits a clock.
- For [stellar light](planetary-light.md) run
  `python3 -B @app/test/planet/verify_stellar_light.py .out/app/derivean .out/stellar-headless --headless --review`
  in a fresh output directory. At 50 s on 800 volumes the [independent
  Cartesian reference](../@engine/test/planetary-light/ReferenceLight.cpp)
  gives 954.724823 W/m² normal flux at 150956337189.51 m. The test applies
  the actual facet and voxel orientations, checks occlusion and compares
  with a split no-display run. With daylight disabled, flux is zero and
  the clock still determines the direction.
- The [earlier 100 s control](motion-protocol.md#historical-pressure-rejection)
  on `588e5bbf` reached the 170 GPa applicability limit at about 110.842 s
  and retained the 100 s boundary. That result belongs to the original
  initial state. The corrected run still starts with a force imbalance.
  Neither duration tests longer histories, Day Time or Windows.
