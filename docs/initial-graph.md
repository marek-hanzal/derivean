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
pressure. The [scenario check](initial-planet.md) repeats preparation for the
same inputs and runs bounded radial refinements through S06. An unsupported
state or inconclusive check vetoes publication. The check returns only success
or a diagnostic. It builds no geometry, field or clock. The selected graph
supplies every published point and its original shell assignment, forces and
balance. A failure at any stage preserves the previous sample and revision,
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

The explicit [3D study](../@engine/test/initial-planet/CheckInitialPlanet.cpp)
takes a shell count and a surface refinement level. Without a third number it
uses the scenario defaults. A third number selects a test-only multiple of the
original 5.97217 × 10²⁴ kg at 30/70 and 2400 K. Resolution, the
[force budget](hydrostatic-balance.md#resolution-budget), zero empty margin and
one Deep Time step in the clock remain fixed across each sensitivity study.

```sh
.out/engine/derivean-engine-tests --initial-reference 4 1 1
.out/engine/derivean-engine-tests --initial-planet 4 1 0.85
.out/engine/derivean-engine-tests --initial-planet 4 1 0.88
.out/engine/derivean-engine-tests --initial-reference 4 1 0.88
.out/engine/derivean-engine-tests --initial-reference 4 2 0.88
.out/engine/derivean-engine-tests --initial-reference 8 1 0.88
```

The first command returns failure under the 170 GPa silicate limit. The fifth
sweep requests 171.635952 GPa at q = 1/128. No temperature, energy or 3D sample
exists for that failed trial. The other commands are diagnostics with explicitly
changed input mass. None changes the default or retries after an error.

[The independent check](../@engine/test/initial-planet/InspectPoints.cpp)
visits the points in reverse order. It reads the stored masses, energy and
coordinates and adds the binary64 contributions as exact
[Boost.Multiprecision rationals](credits.md#geometry-and-numerical-methods).
[Conversion from floating point](https://www.boost.org/doc/libs/latest/libs/multiprecision/doc/html/boost_multiprecision/tut/conversions.html)
is exact with unbounded integers. Allow two binary64 epsilons relative to the
rounded sum for comparison with the compensated totals on these positive inputs.
Check all local mass fractions within eight epsilons absolute for the common
share, products, sum and division. Require global mass agreement and the 0.01 M
exchange to 16 epsilons on the corresponding mass scale, the S06 inventory
rounding allowance. The entropy tolerance is the S04 recovery budget of
10⁻⁹ J/(kg K). Splitting the full coverage at x = R/3 cuts through volumes and
includes empty space on both sides. The two clipped inventories must recover the
component totals and internal energy within the S06 projection budget.

## Diagnostic results

On macOS arm64, Apple M3 Max, release, revision `10223b35`, the 0.88 study
published 800 points at each setting. One worker and a replay with two workers
gave identical S01 fields, time, shell assignments and balances in 42 sweeps.
The single graph node runs on the caller in either configuration. The two
initializations took 3.319 and 3.363 s. The full five-call study took 16.90 s
with peak resident memory of 8,601,600 bytes (`/usr/bin/time -l`). S01 field
storage was 134,536 bytes and the index used 42,296 bytes per sample.

The following rows change one input relative to the first. Volumes come from
actual tetrahedra, radii from occupied volume and central pressures from S06.
Energies are the two 3D totals. Fe was liquid throughout these particular runs.

| Input | Volume (10²¹ m³) | Radius (km) | Center (GPa) | Internal (10³¹ J) | Gravity (10³² J) | Liquid silicate (10²⁴ kg) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.88, 30/70, 2400 K | 1.075503 | 6355.86 | 160.474 | 1.906534 | −1.782483 | 3.190710 |
| 31/69 | 1.066311 | 6337.70 | 162.320 | 1.913586 | −1.787528 | 3.140558 |
| 2500 K | 1.084133 | 6372.81 | 158.935 | 1.990538 | −1.778256 | 3.312022 |
| 90% of the first mass | 0.985995 | 6174.41 | 145.947 | 1.625463 | −1.486519 | 2.907758 |

The reference stored 1.57665288 × 10²⁴ kg Fe and 3.67885672 × 10²⁴ kg silicate.
Changing the fractions moved 5.2555096 × 10²² kg between them, within
1.87 × 10¹⁰ kg of 0.01 M. Warming added 8.4003936 × 10²⁹ J of internal energy
at unchanged masses. The maximum absolute entropy error across all 800-point
variants was 9.55 × 10⁻¹² J/(kg K). The equivalent 0.85 study on `9835a9e8`
gave 1.52290335 × 10²⁴ kg Fe, 3.55344115 × 10²⁴ kg silicate, 155.523 GPa at
the center, 1.8086373 × 10³¹ J internal and −1.6790443 × 10³² J gravitational.

For the 0.88 baseline the first point of each shell gives the readings below.
The two liquid fractions use the silicate alone as denominator. The free face
carries 0 Pa. Even the outermost material sample represents a deep, coarse shell.

| Point | q | Pressure (GPa) | Temperature (K) | Density (kg/m³) | Internal (MJ/kg) | Liquid mass fraction | Liquid volume fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0.0078125 | 153.248 | 5077.91 | 6157.59 | 6.93273 | 0.613934 | 0.621143 |
| 80 | 0.0703125 | 129.741 | 4673.04 | 5931.72 | 6.05384 | 0.813008 | 0.810452 |
| 320 | 0.2734375 | 86.652 | 4203.89 | 5517.08 | 4.70321 | 0.822538 | 0.817644 |
| 560 | 0.7109375 | 28.108 | 3227.38 | 4452.04 | 2.52706 | 0.907423 | 0.908553 |

## Resolution and cost

On the same machine, the five-call `--initial-planet 4 1 0.88` study took 16.54 s
and 8,814,592 peak resident bytes on `bdcadc9c`, then 16.51 s and 8,896,512
bytes on `1398ad9d`. All reported physical results and point counts matched.
These single process timings include ordinary run-to-run variation.

To isolate the extra work, prepare and solve the selected profile once, then
time 11 calls to `verifyCoverage(parameters, selected)` with a steady clock.
Median times on `1398ad9d` were 0.65, 20.14 and 9.27 ms for the three rejection
rows above, in order. At 0.88 M, 30/70 and 2400 K the median was 47.72 ms for
four selected shells and 93.07 ms for eight. The selected 3D projection and
gravity assessment have already run when this callback starts.

Each row below is one isolated `--initial-reference` invocation for 0.88 at
2400 K from the earlier `10223b35` measurements. Wall time covers the initialization
call. Peak resident memory covers the process including independent verification.

| Shells | Surface triangles | Points | Maximum force residual | Limit | Time (s) | Peak (bytes) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 80 | 800 | 0.161641 | 1/6 | 3.380 | 7,356,416 |
| 4 | 320 | 3200 | 0.082118 | 1/12 | 26.680 | 15,745,024 |
| 8 | 80 | 1760 | 0.160546 | 1/6 | 11.588 | 10,551,296 |

At four shells the smaller triangles reduce the maximum relative radius error
from 0.046133 to 0.011541. S05 gravitational energy changes to −1.783032 × 10³² J.
The radial solution is identical. With eight shells at the original angular
resolution the central pressure rises to 163.691 GPa, the radius to 6388.13 km
and the internal energy to 1.936510 × 10³¹ J. The outermost occupied point
represents 15.385 GPa and 2868.22 K. The coarse outer shells cannot resolve the
[low-pressure vapor regime](initial-evidence.md). These are numerical checks
of one discrete initialization. They establish neither experimental calibration
nor stability under future motion.
