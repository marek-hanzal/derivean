# Publishing the year-zero mixture

## Request and result

Call [initializePlanet](../@engine/src/initial-planet/fn/InitializePlanet.hpp) in
`derivean::engine::initialPlanet` with the S06 store, its retained `read()` handle,
a work queue, the Deep Time step count, the [scenario parameters](initial-planet.md),
shell count, number of surface refinements, empty index margin in metres and the
permitted maximum force residual relative to local weight. Keep the revision of the
code and these numerical settings with the four physical parameters for replay.

Preparation obtains the component kilograms and reference entropy for the selected
grid. A reference failure here has no graph occurrence and takes no lease.
The [S06 graph](hydrostatic-graph.md) owns the pressure iterations, the only
conversion to occupied tetrahedra and the single publication at time zero. It
compares recovered S04 states against the isentropic solution on the same shell
and checks every initial momentum vector against exactly zero. The force test
requires an S05 field belonging to the very same S01 fields.

The [final inventory check](../@engine/src/initial-planet/fn/VerifyBalance.hpp)
reads those immutable fields **before publication**. It sums each component by
key in point order and sums the signed internal joules of the points. Both use
[the S01 compensated sum](matter.md#intersections-and-balances), equivalent to
[Ogita, Rump and Oishi (2005)](credits.md#exact-geometry-of-repeated-gravity-pairs),
[algorithms 3.1 and 4.1](https://ogilab.w.waseda.jp/ogita/math/doc/2005_OgRuOi.pdf#page=9).
For each component, require the difference from the prepared kilograms to be
within the [S06 volume budget](hydrostatic-geometry.md#inventory-and-numerical-limits)
of 2⁻⁴⁰ times its prescribed mass. The point share multiplies mass and energy
by the same volume ratio. Compare the energy difference against 2⁻⁴⁰ times
the sum of absolute shell energies to allow cancellation.

The same callback then passes the original parameters and the selected radial
solution to [verifyCoverage](../@simulation/src/initial-planet/fn/VerifyCoverage.cpp).
A coarse solution can satisfy the balance tests while underestimating central
pressure. The [scenario check](initial-planet.md#checking-pressure-coverage-before-publication)
repeats preparation for the same inputs and runs bounded radial refinements
through S06. An unsupported state or inconclusive check vetoes publication.
The check returns only success or a diagnostic. It builds no geometry, field
or clock. The selected graph supplies every published point and its original
shell assignment, forces and balance. A failure at any stage preserves the previous sample and revision,
including the empty state.

The [result](../@engine/src/initial-planet/schema/Initialization.hpp) has three parts.

- `planet.sample` retains the S01 matter and clock. The other S06 columns describe that handle only.
- `parameters` identifies the requested mass, two mass fractions and potential temperature.
- [`balance`](../@engine/src/initial-planet/schema/Balance.hpp) gives the measured Fe and Mg₂SiO₄ kilograms, internal joules and separate S05 gravitational joules, including self energies. The spherical binding energy is a diagnostic.

Use the original S04 energy origins. [Fe](iron.md#one-potential-per-branch) retains
its branch offsets and the [silicate](forsterite.md) crystal has zero internal
energy at 0 Pa and 2163 K. Phase changes and compression are already included.
A subsequent redistribution must conserve both component totals and internal
energy and leave every momentum zero. At fixed geometry and fixed mass per point,
the gravitational field and its energy also stay fixed. Local composition, phases,
temperature and pressure can change. Recompute affected S04 readings. Do not
reapply the starting entropy or radial profile. No random source or additional
clock boundary enters this request.

## Checks and commands

Run `mise run test-engine` to build the separate engine binary and run the
[rollback checks](../@engine/test/initial-planet/CheckInitialBalance.cpp).
These cover invalid fractions, coexistence at 2163 K, unsupported Fe at 2501 K
and the [original Earth-mass trial](initial-planet.md#coverage-of-the-original-earth-mass-input)
in empty and populated stores. A converged Fe control also checks that a wrong
prescribed mass at the final validation stage cannot replace a live sample.

A single shell fails in preparation. The following cases reach final validation
with one surface refinement and force limit 1/6. M is 5.97217 × 10²⁴ kg. Each
[radial rejection](initial-controls.md) identifies the selected and failing
shell counts, pressure, enclosed mass interval q and silicate component 3.

| Input | Selected shells | Selected center (GPa) | Failing shells | Rejected pressure (GPa) | Location |
| --- | ---: | ---: | ---: | ---: | --- |
| M, 30/70, 2500 K | 2 | 169.909054 | 4 | 170.309796 | q = 1/128, sweep 6 |
| 0.90 M, 31/69, 2400 K | 4 | 165.660349 | 16 | 170.297806 | q = 0, sweep 21 |
| 0.90 M, 31/69, 2400 K | 8 | 169.066883 | 16 | 170.297806 | q = 0, sweep 21 |

On `bdcadc9c` the first two cases published 320 and 800 points respectively,
advancing revisions 0 → 1 and 1 → 2. On `1398ad9d` the same direct API tests
retained both handles and revisions. The slower eight-shell case was measured
separately on an empty store and a retained 0.88 M sample. Both rejections
kept the original handle and took 10.78 and 10.96 s respectively. Reproduce
a populated-store rejection with
`.out/engine/derivean-engine-tests --initial-planet 8 1 0.90`. Expect two
successful 30/70 publications in separate stores and a nonzero exit at the
31/69 comparison with the first store unchanged.

The [3D study](../@engine/test/initial-planet/CheckInitialPlanet.cpp) takes a
shell count and a surface refinement level. Its default is 0.85 M, 30/70 and
2400 K. A third number selects a test-only multiple of the original M.
Resolution, the [force budget](hydrostatic-balance.md#resolution-budget), zero
empty margin and one Deep Time step in the clock stay fixed across each
sensitivity study.

```sh
.out/engine/derivean-engine-tests --initial-planet 4 1
.out/engine/derivean-engine-tests --initial-reference 4 1
.out/engine/derivean-engine-tests --initial-reference 4 2
.out/engine/derivean-engine-tests --initial-reference 8 1
.out/engine/derivean-engine-tests --initial-reference 4 1 0.88
.out/engine/derivean-engine-tests --initial-reference 4 1 1
```

The first command runs the selected graph, replay and three single-input
changes. Each reference command runs one graph. The 0.88 M run is a
comparison. The final command must fail under the 170 GPa silicate limit.
The fifth sweep requests 171.635952 GPa at q = 1/128. No temperature, energy
or 3D sample exists for that failed trial. The store retains its handle.

[The independent check](../@engine/test/initial-planet/InspectPoints.cpp)
visits the points in reverse order. It reads the stored masses, energy and
coordinates and adds the binary64 contributions as exact
[Boost.Multiprecision rationals](credits.md#geometry-and-numerical-methods).
[Conversion from floating point](https://www.boost.org/doc/libs/latest/libs/multiprecision/doc/html/boost_multiprecision/tut/conversions.html)
is exact with unbounded integers. Allow two binary64 epsilons relative to the
rounded sum for comparison with the compensated totals on these positive inputs.
Check all local mass fractions within eight epsilons absolute for the common
share, products, sum and division. Require global mass agreement and the
one-percentage-point exchange to 16 epsilons on the corresponding mass scale,
the S06 inventory rounding allowance. The entropy tolerance is the S04
recovery budget of 10⁻⁹ J/(kg K). Splitting the full coverage at x = R/3 cuts
through volumes and includes empty space on both sides. The two clipped
inventories must recover the component totals and internal energy within the
S06 projection budget.

## Default graph and sensitivity

The prescribed mass is 5.0763445 × 10²⁴ kg. Multiplying in decimal by 0.30 and
0.70 gives 1.52290335 × 10²⁴ kg Fe and 3.55344115 × 10²⁴ kg Mg₂SiO₄. Compare
each prepared component directly to that decimal result within two binary64
epsilons relative for input rounding and multiplication. Compare the independent
sum over the committed points directly to the same target within the 16-epsilon
inventory allowance.

| Component | Prepared (kg) | Sum of 800 points, rounded to binary64 (kg) |
| --- | ---: | ---: |
| Fe | 1.5229033500000001 × 10²⁴ | 1.5229033500000001 × 10²⁴ |
| Mg₂SiO₄ | 3.5534411499999997 × 10²⁴ | 3.5534411500000002 × 10²⁴ |

On macOS arm64, Apple M3 Max, release, revision `d77a5e57`, the default study
published 800 points at each setting. One worker and a replay with two workers
gave identical S01 fields, time, shell assignments and balances in 42 sweeps.
The single graph node runs on the caller in either configuration. Both
initializations took 3.417 s. The full five-call study took 17.24 s
with peak resident memory of 8,814,592 bytes (`/usr/bin/time -l`). S01 field
storage was 134,536 bytes and the index used 42,296 bytes per sample.
For comparison, `--initial-planet 4 1 0.85` on `e2a36041` reported the same
physical values for all five runs in 16.87 s with 8,683,520 peak resident bytes.

The following rows change one input relative to the first. Volumes come from
actual tetrahedra, radii from occupied volume and central pressures from S06.
Energies are the two 3D totals. Fe was liquid throughout these runs.

| Input | Volume (10²¹ m³) | Radius (km) | Center (GPa) | Internal (10³¹ J) | Gravity (10³² J) | Liquid silicate (10²⁴ kg) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.85 M, 30/70, 2400 K | 1.045191 | 6295.58 | 155.523 | 1.808637 | −1.679044 | 3.094639 |
| 31/69 | 1.036253 | 6277.58 | 157.307 | 1.815324 | −1.683794 | 3.045970 |
| 2500 K | 1.053623 | 6312.46 | 154.107 | 1.890003 | −1.675076 | 3.208565 |
| 90% of the default mass | 0.958121 | 6115.67 | 141.538 | 1.543277 | −1.400322 | 2.817268 |
| 0.88 M comparison | 1.075503 | 6355.86 | 160.474 | 1.906534 | −1.782483 | 3.190710 |

Changing the fractions moved 5.0763445 × 10²² kg from silicate to Fe.
The tolerance on each change was 1.80348 × 10¹⁰ kg. Warming added
8.1366071 × 10²⁹ J of internal energy at unchanged masses. The maximum
absolute entropy error across the five calls was 9.44 × 10⁻¹¹ J/(kg K).

For the default baseline the first point of each shell gives the readings below.
The two liquid fractions use the silicate alone as denominator. The free face
carries 0 Pa. Even the outermost material sample represents a deep, coarse shell.

| Point | q | Pressure (GPa) | Temperature (K) | Density (kg/m³) | Internal (MJ/kg) | Liquid mass fraction | Liquid volume fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0.0078125 | 148.540 | 4967.30 | 6106.63 | 6.72825 | 0.682506 | 0.686999 |
| 80 | 0.0703125 | 125.787 | 4634.52 | 5898.28 | 5.93173 | 0.813369 | 0.810580 |
| 320 | 0.2734375 | 84.013 | 4170.80 | 5486.83 | 4.61793 | 0.823702 | 0.818714 |
| 560 | 0.7109375 | 27.246 | 3206.32 | 4423.80 | 2.48737 | 0.911087 | 0.912447 |

## Resolution and cost

For a separate comparison, `--initial-planet 4 1 0.88` took 16.54 s
and 8,814,592 peak resident bytes on `bdcadc9c`, then 16.51 s and 8,896,512
bytes on `1398ad9d`. All reported physical results and point counts matched.
These single process timings include ordinary run-to-run variation.

To isolate the extra work, prepare and solve the selected profile once, then
time 11 calls to `verifyCoverage(parameters, selected)` with a steady clock.
Median times on `1398ad9d` were 0.65, 20.14 and 9.27 ms for the three rejection
rows above, in order. At 0.88 M, 30/70 and 2400 K the median was 47.72 ms for
four selected shells and 93.07 ms for eight. The selected 3D projection and
gravity assessment have already run when this callback starts.

Each row below is one isolated `--initial-reference` invocation with the
0.85 M default on `d77a5e57`. Wall time covers the initialization call.
Peak resident memory covers the process including independent verification.

| Shells | Surface triangles | Points | Maximum force residual | Limit | Time (s) | Peak (bytes) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 80 | 800 | 0.161568 | 1/6 | 3.441 | 7,372,800 |
| 4 | 320 | 3200 | 0.082061 | 1/12 | 23.291 | 15,728,640 |
| 8 | 80 | 1760 | 0.160532 | 1/6 | 11.239 | 10,469,376 |

At four shells the smaller triangles reduce the maximum relative radius error
from 0.046133 to 0.011541. S05 gravitational energy changes to −1.679562 × 10³² J.
The radial solution is identical. With eight shells at the original angular
resolution the central pressure rises to 158.578 GPa, the radius to 6326.42 km
and the internal energy to 1.837315 × 10³¹ J. The outermost occupied point
represents 14.921 GPa and 2852.50 K. The coarse outer shells cannot resolve the
[low-pressure vapor regime](initial-evidence.md). These are numerical checks
of one discrete initialization. They establish neither experimental calibration
nor stability under future motion.
