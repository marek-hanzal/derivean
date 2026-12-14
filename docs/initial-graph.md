# Publishing the year-zero mixture

## Request and result

Call [initializePlanet](../@engine/src/initial-planet/fn/InitializePlanet.hpp) in
`derivean::engine::initialPlanet` with the S06 store, its retained `read()` handle,
a work queue, the Deep Time step count, the [scenario parameters](initial-planet.md),
shell count, number of surface refinements, empty index margin in metres and the
permitted maximum relative force residual. The [same limit](motion-start.md)
applies to each volume and separately to every moving corner. Keep the
revision of the code and these numerical settings with the four physical
parameters for replay.

Preparation obtains the component kilograms and reference entropy for the selected
grid. A reference failure here has no graph occurrence and takes no lease.
The [S06 graph](hydrostatic-graph.md) owns the pressure iterations for the
[coverage diagnostic](initial-planet.md#checking-pressure-coverage-before-publication).
The [S07 binding](../@engine/src/initial-planet/schema/InitializationBindings.hpp)
passes its converged result to [verifyCoverage](../@simulation/src/initial-planet/fn/VerifyCoverage.cpp)
before constructing any material points. An unsupported or inconclusive check
vetoes publication. Its radial refinements create no geometry, field or clock.
After the graph joins its node batch, pass the caller's synchronous queue to
every initial [gravity integration](motion-gravity.md), including the check
on the final occupied fields. Repeated trials share no accumulated forces.

The binding then solves the [initial equilibrium](initial-equilibrium.md)
on the requested grid. It checks the spherical S07 prescription at its own
pressure and temperature readings. The occupied geometry can depart from
this prescription as the vertices move. At zero margin the [index bounds](../@simulation/src/planet-motion-field/fn/MotionLayout.cpp)
come from the final vertices in point order, as in archive restoration.
Recover S04 on each actual tetrahedron and check its pressure, the common
specific entropy, the mass fractions and zero initial momentum. The
[force check](motion-start.md) uses S10 pressure and gravity on these
same S01 fields.

The [final inventory check](../@engine/src/initial-planet/fn/VerifyBalance.hpp)
reads those immutable fields **before publication**. It sums each component by
key in point order and sums the signed internal joules of the points. Both use
[the S01 compensated sum](matter.md#intersections-and-balances), equivalent to
[Ogita, Rump and Oishi (2005)](credits.md#exact-geometry-of-repeated-gravity-pairs),
[algorithms 3.1 and 4.1](https://ogilab.w.waseda.jp/ogita/math/doc/2005_OgRuOi.pdf#page=9).
For each component, require the difference from the prepared kilograms to be
within the [S06 volume budget](hydrostatic-geometry.md#inventory-and-numerical-limits)
of 2⁻⁴⁰ times its prescribed mass. The energy allowance is 2⁻⁴⁰
times the sum of absolute occupied shell energies. The per-shell check uses the sum
of absolute point energies in that shell. Each tetrahedron retains the two
prescribed amounts during the geometry solve. Its final density follows
from their sum and the occupied volume. Its internal energy follows from
that mass and its specific energy on the isentrope. A failure at any stage preserves
the previous sample and revision, including the empty state.

The [result](../@engine/src/initial-planet/schema/Initialization.hpp) keeps
the following quantities separate.

- `planet.sample` retains the S01 matter and clock. The material and mechanical readings describe that handle. `planet.layerByPoint` tracks original shell membership.
- `planet.radial` describes the spherical prescription. Its half-mass readings do not set final point pressures or temperatures.
- `occupied` gives the actual volume and internal energy of each material layer. The equivalent radius in `planet.balance.diagnostics` comes from occupied volume.
- `planet.counts.evaluations` counts S06 graph sweeps, `planet.radial.diagnostics.iterations` the subsequent S07 column iterations and `relaxationIterations` the 3D iterations.
- `parameters` identifies the requested mass, two mass fractions and potential temperature.
- [`balance`](../@engine/src/initial-planet/schema/Balance.hpp) gives the measured Fe and Mg₂SiO₄ kilograms, internal joules and separate S10 gravitational joules, including self energies. The spherical binding energy is a diagnostic.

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
The 80-point test reassembles both forces and checks all corner accelerations.
It also rejects an altered half-mass temperature and a central pressure one
representable value above the silicate ceiling.

A single shell fails in preparation. The following cases reach the coverage check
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
kept the original handle and took 10.78 and 10.96 s respectively. On the
same historical revision reproduce a populated-store rejection with
`.out/engine/derivean-engine-tests --initial-planet 8 1 0.90`. Expect two
successful 30/70 publications in separate stores and a nonzero exit at the
31/69 comparison with the first store unchanged.

The [3D study](../@engine/test/initial-planet/CheckInitialPlanet.cpp) takes a
shell count and a surface refinement level. Its default is 0.85 M, 30/70 and
2400 K. A third number selects a test-only multiple of the original M.
Resolution, the [force budget](hydrostatic-balance.md#resolution-budget), zero
empty margin and 14,415,511,680,000,000 Deep Time steps of 10 s in the clock
stay fixed across each sensitivity study. Only k = 0 is initialized.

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

The [current S07 measurements](motion-start.md) use the 3D equilibrium.
See [the physical controls](motion-startproof.md) for composition, temperature,
mass and spatial sensitivity.

The prescribed mass is 5.0763445 × 10²⁴ kg. Multiplying in decimal by 0.30 and
0.70 gives 1.52290335 × 10²⁴ kg Fe and 3.55344115 × 10²⁴ kg Mg₂SiO₄. Compare
each prepared component directly to that decimal result within two binary64
epsilons relative for input rounding and multiplication. Compare the independent
sum over the committed points directly to the same target within the 16-epsilon
inventory allowance.

The earlier uniform-shell values of 6295.58 km and 155.523 GPa describe
the four-shell S06 midpoint calculation. Using that radius to query the
moving mesh would place the probe at a different site.

## Resolution and cost

Time the complete initialization of the requested grid, then measure the
peak resident size of the process separately. Include gravity and all
initial material inversions. Preserve the requested input when an attempted
resolution fails a local check. The [motion controls](motion-start.md)
report call and process costs with the exact settings. The [coverage
diagnostic](initial-planet.md#reproducing-the-coverage-checks) also has
separate timings because it can reject a grid before the 3D solve.
