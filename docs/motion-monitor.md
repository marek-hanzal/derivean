# Measuring committed planet motion

The [external observer](motion-observation.md) reads one retained snapshot per
[MCP request](planet-control.md#reading-confirmed-diagnostics). A physical interval is one Deep Time step or
one requested Day Time interval. The game retains only the latest confirmed
interval. Passive reads neither evaluate a trial nor advance a clock.

The instantaneous maxima, interval balance and owner work require the motion
report and S01 fields paired when constructing the [snapshot](../@engine/src/planet-run/schema/Snapshot.hpp).
An equal owner count and matching clock cannot establish that pairing. The
independent S01 inventory remains readable without the report.

## What moved

Use `instant.inventory.motion` to locate large values. The maximum of each
quantity is independent. A tie keeps the first volume and then its first
maximizing corner in published order. A point index is local to that sample.

- `meanVelocityMetersPerSecond` uses each volume's integrated S01 momentum and
  mass. `cornerVelocityMetersPerSecond` reads the four velocities from
  [the motion reconstruction](../@simulation/src/planet-motion-field/fn/MotionVelocities.cpp).
  For homogeneous fields every corner has the same velocity. At a shared vertex
  a new XYZ query can return the other volume. Compare owner data at the
  reported centroid and inspect `corner` within that owner.
- `pressureAccelerationMetersPerSecondSquared` and
  `gravityAccelerationMetersPerSecondSquared` are averages of the respective
  four [solved corner accelerations](../@simulation/src/planet-motion-force/fn/MotionForces.cpp)
  at the boundary. For `resultantAccelerationMetersPerSecondSquared`, add the
  two vectors on each owner before comparing magnitudes. Use the S05 probe
  for the gravitational field at a spatial position. Use the accepted impulses
  for momentum changes over time.
- `resolvedMotion` uses [the balance integral](../@simulation/src/motion-balance-integral/fn/IntegrateMotion.cpp)
  over the full inventory. It includes kinetic energy relative to each mean
  velocity and angular momentum within each volume. The common origin is the
  planet frame's fixed zero. Unsupported integrals report unavailability.
  See [Peraire and Widnall, equation 2, and Peacock and Hadjiconstantinou, p. 6](credits.md#geometry-and-numerical-methods)
  for angular momentum and kinetic energy.

`maximumCornerDisplacement` follows corresponding corners after initial S09e
refinement and through all drifts. It measures the endpoint chord. A corner
can travel farther along its path, and the maximum can occur inside the body.
To establish surface motion, compare the exposed crossings of the same ray
and the occupied side on both revisions. A changing signed height alone can
also reflect a change in the reference sphere.

`trackedMaterial` compares the geometric centroid, volume and S04 temperature
of one selected owner from the original selection. S10 keeps the slot and
constituent masses through motion. Splitting replaces the parent with a smaller
child and appends the remaining children. A change of run or constituent masses
invalidates this comparison. Selecting again establishes a new origin. Each
`game_query.lastIntervalWork` applies to the volume at the current site over
one confirmed interval, which can differ from the selected material and span.

## Work and balance

[RecordMotion](../@simulation/src/motion-graph/fn/RecordMotion.cpp) accepts a
contiguous sequence of positive subintervals in exact rational seconds. It sums
the accepted work and impulses per owner with compensation. Before publication,
[S03](../@engine/src/planet-run/fn/PlanetBindings.cpp) checks coverage against
the whole request and counts the accepted intervals. Both diagnostic paths
compare the snapshot, count and duration against the same report. The conversion
of the exact interval width to binary64 is shared with the solver. Subtracting
two rounded absolute times could lose a short Day Time interval.

`maximumRelativeError` is the largest accepted
[step indicator](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp)
for impulse, position or pressure work. It excludes the [pressure increment test](motion-reference.md#estimating-the-pressure-increment-before-acceptance)
and gives no global error bound. Rejected trials earn no work or time. Failure
retains the preceding sample. Read the run's phase and error separately.

Positive pressure work increases internal energy on compression. Positive
gravity work adds kinetic energy. The pressure impulse includes contact
impulses. The isolated system's energy change is the sum of changes in internal,
kinetic and S05 binding energies. Counting either work term again would count
an internal exchange twice. [Mullen, Hanawa and Gammie, equations 3–6, 9–11
and 57–59](credits.md#isolated-gravitational-field) give the continuum terms
and relate fixed-grid gravity work to transported mass. Here the
[work integrals](../@simulation/src/planet-motion-step/fn/PressureKick.cpp)
come from the moving material calculation. Those identities supply no material
error bounds.

The socket sums the signed owner integrals and separately sums their absolute
values. Opposite changes within the same owner can already have cancelled.
The [fixed-point reduction](../@world/src/matter/fn/EndpointSum.hpp) accumulates
finite binary64 terms in units of 2⁻¹⁰⁷⁴ and rounds each sum once, following
[Neal, pp. 4–5](credits.md#geometry-and-numerical-methods). This also preserves
small endpoint changes in large inventories. It cannot recover precision lost
before the reduction.

`lastInterval.motion.balance` describes motion from the repaired partition.
The [published endpoint comparison](motion-balance.md#spatial-integrals) also spans any remap.
Its remap allowance applies to the partition change alone.

The [exchange scale](../@simulation/src/motion-balance/fn/CheckEnergy.cpp) in joules is
`max(Σ|Wp|, min(Σ|Wg|, Σ|Wg − Vcm · Iload|))`. Each sum runs over owners.
Wp and Wg are their integrated pressure and gravity work. [Vcm](../@simulation/src/motion-balance/fn/CheckMotionBalance.cpp)
is the opening total momentum divided by total mass, rounded once per component to binary64 in m/s.
[Iload](../@simulation/src/planet-motion/schema/MotionWork.hpp) integrates the owner's S05 force in kg·m/s before shared vertex reactions.
Removing common translation can tighten the allowance. Signed work, kinetic energy and residuals
stay in the planet frame.

| Fields | Meaning |
| --- | --- |
| `internalEnergyChangeJoules`, `kineticEnergyChangeJoules`, `potentialEnergyChangeJoules` | Signed changes over the motion interval. |
| `energyResidualJoules`, `energyExchangeJoules`, `energyAllowanceJoules` | Combined energy change before rounding the separate changes, the exchange scale above and its [numerical allowance](planet-control.md#reading-confirmed-diagnostics). |
| `momentumResidualKilogramMetersPerSecond`, `angularMomentumResidualKilogramSquareMetersPerSecond` | Changes in total linear and angular momentum about the fixed origin. |
| `centerOfMassResidualMeters` | Center displacement after removing translation at the initial total momentum divided by total mass. |

## Reproducing a trace

1. Follow [socket discovery](architecture.md#mcp-control). Record the build,
   platform and instance. Start seed `"42"`, `surfaceRefinements: 0`,
   `mixingAmplitude: 0.01`, `stepCount: "14415511680000000"`, `targetStep: "0"`.
   This gives 200 initial volumes and 10 s per step. Wait for a paused world
   at 0 s. For a visual check, open each captured PNG before using its frame data.
2. Keep the diagnostics cursor, configuration, inventory and exact time.
   Use the initial resultant maximum's `centroidMeters` as `positionMeters`
   in `game_set_view` with `section: true` and `layer: "resultantAcceleration"`.
   Read `game_query` with no arguments, then with `halfWidthMeters: 100000`.
   Save the fixed XYZ site, reference radius, center of mass, depth and
   composition at this revision. Compare owners only on matching run and revision.
3. Issue `game_advance` with `steps: "1"` and the observed run and revision.
   Wait for the next paused boundary at 10 s. Pass the original cursor as
   `previous`. Check adjacency, coverage, work, balance and displacement.
   Repeat both site reads. If the owner moved away, follow its reported end
   centroid in a separate XYZ query. Check the returned owner index.
4. Save the cursor after each of five single steps. Compare the inventory at
   50 s and after one more step at 60 s with a separate run using a five-step
   request followed by a single step.
   A skipped revision starts a gap. Store each observed interval once. A
   version 2 archive with simulation version 3 restores instantaneous fields
   under a new run identity. Start a new series at that boundary, without
   inferring prior work. Compare the next accepted step with the uninterrupted run.
5. For sensitivity, repeat at the same resolution and fixed XYZ with mixing
   amplitude zero, then compare seeds 42 and 43 at the original amplitude.
   Keep the reported times and active partitions. Check occupancy and
   composition in each run. After an initialization change, locate the site
   again from the new geometry. A previous XYZ can have a different depth
   or lie in vacuum. Trends guide investigation.
   Physical validation needs an independent reference. The
   [socket checks](motion-protocol.md) exercise the production observation path.

For a longer interval, use `stepCount: "1441551168000000"` for 100 s per step.
Keep the last published boundary and its cursor on rejection. Record the
attempted location, time and reason from `game_get_state.error` separately.
A shorter observation interval cannot establish long-term stability.

### Historical readings before vertex equilibration

The radius and all six rows below describe `45c33794`, when S07 stopped after
spherical projection. S07 now [equilibrates shared vertices](initial-equilibrium.md#static-solve-on-the-actual-mesh)
before S08. For the resulting radii and peak pressures at 200 and 800 volumes,
see the [three-dimensional check at `a507b894`](initial-equilibrium.md#three-dimensional-check).
Compare the diagnostic readings with S01 and S04 from the same run and revision.

To reproduce the historical CPU check on macOS arm64, use `45c33794` and read every
occupied volume at revision 1 and 0 s. Call `initialEquilibrium::solve({}, 4, level, 0)`
with four shells, zero margin and `surfaceRefinements` (level) 0 or 1.
Assemble the private S01 fields at revision 0. Run `recoverMaterial` and
[redistribute](../@engine/src/seeded-planet/fn/Redistribute.hpp) before assembling
the revision 1 fields. Verify the exchange, call `recoverMotionMaterial` and
measure the equal-volume sphere. Its radius rounded to 6,307,097.577 m at both
resolutions.

| Volumes | Seed | Mixing amplitude | Pressure range in GPa | Iron mass percentage range |
| ---: | ---: | ---: | ---: | ---: |
| 200 | 42 | 0 | 15.5205–151.1697 | 30.0000–30.0000 |
| 200 | 42 | 0.01 | 15.5144–151.2266 | 29.9219–30.0884 |
| 200 | 43 | 0.01 | 15.5156–151.1517 | 29.8401–30.1174 |
| 800 | 42 | 0 | 15.5205–151.1697 | 30.0000–30.0000 |
| 800 | 42 | 0.01 | 15.5140–151.2264 | 29.9167–30.1071 |
| 800 | 43 | 0.01 | 15.5129–151.2106 | 29.8113–30.1447 |

The diagnostic pressure extrema matched the S04 column exactly. For each
owner at its centroid, the JSON values from `describeReading` matched S01
energy, component masses and mass fractions, S04 pressure, temperature and
density, and the measured reference radius. The table rounds the ranges
after comparison. For each configuration, repeating the diagnostic read
produced the same JSON object. The isolated check omitted S05 and the
motion report. Potential energy, acceleration and interval work were unavailable.
This check covers the initial data path through the JSON builders. It excludes
socket transport and evolution.

### Historical pressure limit control

At `588e5bbf`, the [standalone motion control](motion-state.md#historical-s07-and-s08-measurements)
used seed 42, 200 initial volumes, mixing amplitude 0.01 and 100 s per call.
The first call covered 100 s in seven substeps. The second failed at point 3
near 110.842 s at the S04 pressure limit of 170 GPa. This time belongs to
the rejected attempt with that revision's S07 and S08 initial conditions.
Recompute the trajectory after a change to the initial state. The S04 limit
still applies.

## Isolated reading controls

These inputs exercise the reductions and wire format independently of the
integrator. The original measurements used `63a6759b`. They make no claim
about a physically accepted planet step.

- Give the unit tetrahedron at the origin with vertices on the three positive
  axes a mass of 2 kg, uniform density 12 kg/m³, zero integrated momentum and
  a Y derivative of X momentum density of 48 kg/(m³·s). The X velocity in m/s
  is `4(y − 1/4)` for y in metres. Direct integration gives mean y of 1/4,
  variance 3/80 and covariance of y and z of −1/80 in SI. The observed mean
  velocity was zero, the corner peak 3 m/s and the probe at (⅛, ½, ⅛) m
  read (1, 0, 0) m/s. Kinetic energy was 0.6000000000000001 J and angular
  momentum (0, −0.10000000000000002, −0.30000000000000004) kg·m²/s. The
  absolute tolerance of 10⁻¹⁵ in each SI quantity allows about nine spacings
  at 0.6 for products and the four-corner sum against 0.6 and (0, −0.1, −0.3).
- Supply owner work values (2⁶⁰, 8, −2⁶⁰) J for pressure and (−7, 7, 0) J
  for gravity. The signed sums were exactly 8 J and 0 J. The absolute gravity
  work sum was 14 J. A common shift of (3, 4, 0) m gave a 5 m maximum.
- With two accepted subintervals of 30 and 70 s, a 50 s report or an accepted
  count of one made coverage unavailable. A separate ⅓ s Day Time interval
  retained the exact duration at the end of Deep Time. A missing work row,
  nonfinite work or lost material origin yielded no substitute measurement.
- Copy the three-owner snapshot and replace only its report with another
  covering the same 100 s at the same revision. At `b60dbf55`, this changed
  the reported pressure acceleration peak from 5 to 42 m/s² and pressure work
  from 8 to 32 J. Repeat with the original report and a different set of
  material fields. In both cases the reader must withhold the motion maxima,
  balance, total work and owner work. An unchanged copy retains the readings.

A separate control at `3f1302dd` used three copies of the unit tetrahedron
at X offsets of 0, 10 and 20 m with zero momentum. Double all coordinates.
Replace the first owner's 2 kg of iron with 0.5 kg iron and 1.5 kg forsterite,
retaining 2 kg of iron in each other volume. The reported reference radius
doubled, each volume grew by a factor of eight and the center of mass moved
to (20.5, 0.5, 0.5) m. The selected owner reported mass fractions of 0.25
and 0.75. Inventory masses were 4.5 kg and 1.5 kg. This control uses synthetic
S04 columns to isolate the reader from the initialization method.

## Cost of a passive read

On macOS arm64 at `63a6759b`, use a release build with 200 and 800 disjoint
copies of the affine control above at X offsets of 10 m per owner. Give every corner the same
(3, 4, 0) m shift between snapshots. Use a synthetic 10 s report with 3 and 7 s
subintervals and alternating pressure and gravity work of ±2 J and ±7 J per
owner. Time `recordCommittedInterval` and `describePlanetDiagnostics` separately
after one warm-up. Check the returned JSON against the first read each time.

| Volumes | Median recording time, 31 calls | Median reading time, 31 calls |
| ---: | ---: | ---: |
| 200 | 0.098 ms | 0.112 ms |
| 800 | 0.397 ms | 0.345 ms |

The process peaked at 10,436,608 resident bytes across both cases, including
the two inventories and the harness. Reading includes construction of the
JSON object. Both timings exclude physical evolution, text encoding, socket
transport and rendering. End-to-end observation costs require a running game.
