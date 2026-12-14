# Measuring a seeded planet at time zero

The [engine study](../@engine/test/seeded-planet/CheckSeededPlanet.cpp) starts each
planet in an empty store using [S07](initial-graph.md) defaults, zero extra
margin and the force budget for the selected grid. Each successful run commits
revision 1 at k = 0 of 14,415,511,680,000,000 Deep Time steps. Reads during
initialization must still see an empty store. The [queue observer](../@engine/test/seeded-planet/ObservedQueue.hpp)
tracks the type-erased gravity callbacks separately from the point callbacks.
Two S04 passes each visit every point. Require complete sets of unordered pairs
before the first pass, one complete set between passes and none afterward.
On 80 points these were 34,760 and 3,160 pairs in batches of up to 3,160.
On 200 points they were 258,700 and 19,900 pairs in batches of up to 4,096.

```sh
mise run test-engine
.out/engine/derivean-engine-tests --seeded-planet 4 1 2
.out/engine/derivean-engine-tests --seeded-planet 4 0 2
/usr/bin/time -l .out/engine/derivean-engine-tests --seeded-reference 4 1 2 42
.out/engine/derivean-engine-tests --seeded-gravity 4 1 2 42
```

The first three numbers are the radial shell count, surface refinement level
and worker count including the caller. The study requires two or more workers
and also runs a single-worker control. Each resolution gets a fresh S07 and
its own acceptance checks. The two single-run commands take a fourth argument
for the unsigned 64-bit seed, then optional amplitude and length in metres.
The reference prints the time spent in the S08 initializer alone. Peak resident
memory from macOS `time -l` includes the whole process, including subsequent
inventory checks. Gravity mode also times a fresh S10 integration.

The automatic test uses two shells and refinement zero (80 points). It checks
seed 42 against S07 with zero and default amplitude, exercises invalid
S05 sources, checks the [initial accelerations](motion-startproof.md) and covers
[continuation and rollback](seeded-replay.md). The multi-seed study and the
larger pair counts remain manual.

The [startup measurements](motion-startproof.md#motion-on-the-physical-mesh)
give time and memory on the same grids, including the unmixed control.

## Checks on committed matter

- [Inventory](../@engine/test/seeded-planet/Inventory.cpp) adds the two component
  stocks and internal energy separately using 100 decimal digits in
  [Boost.Multiprecision](credits.md#initial-mixing). Compare totals within 16 binary64
  epsilons relative to each S07 amount to allow point projection and rounding.
  Every momentum is zero. Every corner, total point mass, shell assignment
  and density must be unchanged. Amplitude zero must reproduce S07 point data.
- Recover S04 directly from every final point in reverse order. Compare
  pressure, temperature, entropy, phase masses and volumes and both specific
  energies to the reported state. For the two immiscible equilibrium
  constituents, multiply each specific energy by its mass and add the joules
  ([Benjelloun, equation 23](credits.md#equilibrium-of-condensed-mixtures)).
  This tests additivity at one state. Carrying each source energy in an
  exchange is a scenario choice. Use the [S04 budgets](mixture.md) of 2
  epsilons for phase masses, 32 for volume and 256 for internal energy,
  allowing two more for the independent volume and energy sums.
- [Rebuild the index](../@engine/test/seeded-planet/Order.cpp) at half the cell
  width, walk its entries backwards and query every centroid. Store S01 points
  and S04 states together in traversal order. Check each tetrahedron against
  the corners of its original S01 point. Compare the ordered source pairs and
  requested kilograms with production proposals on the original storage.
  Reverse the permuted requests before settlement and map each result back
  to its original point. Both component masses and energy must agree exactly.
  The default requests fit both original stocks. Independently sum
  both legs using [237-bit binary arithmetic](credits.md#initial-mixing)
  and source S07 component energies. Allow four epsilons of point mass for
  rounding both stocks to the fixed S01 total. Require the same rounded
  energy. Production S04 also runs with one worker, ordinary parallel batches
  and deliberately serialized reverse delivery through the same work queue.
- [Gravity](../@engine/test/seeded-planet/Gravity.cpp) checks potential and
  acceleration at the centre, an outer centroid and twice its radius. For
  seed 42, independently assemble a new field from the exact published S08
  fields with `evaluateMotionGravity`. Check the owner and compare all binary64
  bits of each mass, centroid, mean acceleration, force, torque, self energy
  and the total binding energy. Compare static `gravityMechanics` separately
  with [numerical bounds for its quadrature](motion-startproof.md#gravity-and-rejection-at-publication).

## Rejected exchange

With three shells, seed 8, amplitude 1 and L = 3000 km, the first unsupported point moved from
2 to 4 in shell 0. The [rollback check](../@engine/test/seeded-replay/Continuation.cpp) repeats
the exchange outside the engine graph and recovers S04 in ascending order. Require the concurrent
run to report the same first failing point, volume, component masses and energy. Point 4 had
1.533912658039119 × 10¹⁸ m³ and 6.727432554888750 × 10²⁸ J. S04 found no occupied solution
in [10.4 Pa, 170 GPa]. The Day Time sample at revision 3 survived.

## Composition on 200 points

These measurements use `b3591be5`, version 1, four shells, refinement zero,
two workers and amplitude 0.01 at 3,000,000 m unless otherwise indicated.
Every seed and the zero control retain 1.52290335 × 10²⁴ kg Fe and
3.55344115 × 10²⁴ kg Mg₂SiO₄, internal energy 1.8368193996 × 10³¹ J,
gravitational energy −1.6794207456 × 10³² J and zero momentum in kg m/s.
Seed 42 gave the same inventory with one worker, reverse delivery and
199 reversed requests. The index grew from 813 to 1,825 references.

For each S07 layer, centre outward, the [variance](../@engine/test/seeded-planet/Variation.cpp)
of the Fe mass fraction x is Σm(x − μ)² / Σm with μ = Σmx / Σm. The outer
points are coarse occupied volumes. Their pressure represents the material
in the volume, while the free face carries zero load.

| Seed | Fe fraction range | Layer 0 variance | Layer 1 | Layer 2 | Layer 3 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0 | 0.299168–0.300915 | 5.357 × 10⁻⁸ | 1.755 × 10⁻⁷ | 1.036 × 10⁻⁷ | 2.047 × 10⁻⁸ |
| 42 | 0.299173–0.300892 | 5.004 × 10⁻⁸ | 1.434 × 10⁻⁷ | 1.240 × 10⁻⁷ | 2.098 × 10⁻⁸ |
| 43 | 0.298438–0.301152 | 6.567 × 10⁻⁸ | 3.900 × 10⁻⁷ | 2.391 × 10⁻⁷ | 2.613 × 10⁻⁸ |

For independent mass-weighted draws the mean squared difference is twice
the whole-body variance. The study groups every unordered pair of distinct
centroids by distance into 16 bins across the mesh diameter. It weights both
distance and squared difference by the product of the two masses. Divide each
mean squared difference by twice the variance. A value of one matches
independent draws. The first crossing of 0.5 between populated bin means
is a descriptive scale of the committed field. This choice of statistic,
binning and interpolation carries no experimental calibration.

| Seed 42 input length (km) | Amplitude | Whole-body variance | Contrast at mean 781 km | First crossing (km) |
| ---: | ---: | ---: | ---: | --- |
| 1,500 | 0.01 | 3.137 × 10⁻⁸ | 1.505 | Unresolved in first occupied bin |
| 3,000 | 0.01 | 6.696 × 10⁻⁸ | 0.221 | 1,667–2,507, interpolated 1,707 |
| 3,000 | 0.005 | 1.674 × 10⁻⁸ | 0.221 | 1,667–2,507, interpolated 1,707 |
| 6,000 | 0.01 | 1.890 × 10⁻⁸ | 0.140 | 2,507–3,361, interpolated 2,545 |

The bins are 951 km wide. At 1,500 km input length the first sampled
contrast already exceeds half, so there is no measured lower bracket.
Seed 42 passed replay, fresh S10 integration and the static S05 comparison.

## Equal-depth observations

The [queries](../@engine/test/seeded-planet/Response.cpp) follow the line through
the measured center of mass in direction (1, 1/3, 1/7) and its opposite.
Each side uses its own last occupied radius and subtracts the same depth.
On 80 relaxed points the radii from the origin differed by 1.295 μm. The
gap was still 75.4 nm from the mass center, above the old 10.6 nm allowance.
Independent vertex relaxation imposes no exact antipodal symmetry.
The [run control](planet-delivery.md) also uses the historical position
(1947391.275, 649130.425, 278198.754) m of buried point 307 from the
800-point mesh on `d9fb4ded`. That position is independent of the current ray probes.

Bisect each ray to consecutive binary64 radii on either side of the
boundary. Require the surface ray to exit the same point exactly once
and agree with the occupied radius within 8 epsilons times that radius.
Check the radial depth at each probe within 32 epsilons times the radius,
allowing for normalization and subtraction of the surface and probe distances.
Check each radius by intersecting the ray with the four planes of the final
occupied element and taking its first exit. Allow 32 binary64 epsilons
times the radius for normal construction, dot products and division on
these non-grazing probes. The locations below use the unmixed run.

| Point | Layer | Position (m) | Depth (m) |
| ---: | ---: | --- | ---: |
| 196 | 3 | (5639288.737, 1879762.912, 805612.677) | 1.000 |
| 151 | 3 | (-5639288.737, -1879762.912, -805612.677) | 1.000 |
| 76 | 1 | (1879763.226, 626587.742, 268537.604) | 3999117.117 |
| 31 | 1 | (-1879763.226, -626587.742, -268537.604) | 3999117.117 |

| Seed | Fe fraction at 196 | Fe fraction at 151 | Fe fraction at 76 | Fe fraction at 31 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.300001895 | 0.300013636 | 0.300187469 | 0.300047769 |
| 42 | 0.299960154 | 0.299926118 | 0.300794073 | 0.299486759 |
| 43 | 0.300020740 | 0.300061355 | 0.299588675 | 0.300168109 |

At seed 42 and 3,000 km the opposite buried samples change in different directions.
Each Fe gain displaces the same mass of silicate. S04 recovers the new
state using the exchanged energy and unchanged occupied volume.

| Point | Amplitude | Fe (10²¹ kg) | Internal (10²⁸ J) | Pressure (GPa) | Temperature (K) | Liquid share of silicate |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 76 | 0 | 4.75506057 | 9.16484463 | 120.95284 | 4586.372 | 0.813915 |
| 76 | 0.005 | 4.76135368 | 9.16305397 | 120.82896 | 4587.799 | 0.814374 |
| 76 | 0.01 | 4.76764680 | 9.16126330 | 120.70520 | 4589.224 | 0.814835 |
| 31 | 0 | 4.75506057 | 9.16484463 | 120.95284 | 4586.372 | 0.813915 |
| 31 | 0.005 | 4.75099308 | 9.16582238 | 121.03199 | 4585.377 | 0.813607 |
| 31 | 0.01 | 4.74692560 | 9.16680013 | 121.11118 | 4584.381 | 0.813300 |

At point 196 the same full amplitude changes Fe by −2.389 × 10¹⁸ kg,
internal energy by −2.094 × 10²³ J and pressure by +1.99770 MPa.
At all four probes, halving the amplitude halves the local composition
and energy changes within rounding. Each pair of settings resolves a
pressure or temperature change above 0.1 Pa or 2 × 10⁻⁶ K, twice the S04
regression allowances. Fe fraction differences must exceed 16 binary64
epsilons, twice the S07 point allowance. These numerical bounds establish
distinguishability within the model. They do not measure material-law uncertainty.
