# Measuring a seeded planet at time zero

The [engine study](../@engine/test/seeded-planet/CheckSeededPlanet.cpp) starts each
planet in an empty store using [S07](initial-graph.md) defaults, zero extra
margin and the force budget for the selected grid. Each successful run commits
revision 1 at k = 0 of 14,415,511,680,000,000 Deep Time steps. Reads during
the two S04 batches must still see an empty store.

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

## Composition on 800 points

These measurements use `73be47d6`, version 1, four shells, refinement one,
two workers and amplitude 0.01 at 3,000,000 m unless otherwise indicated.
Every seed and the zero control retain 1.52290335 × 10²⁴ kg Fe and
3.55344115 × 10²⁴ kg Mg₂SiO₄, internal energy 1.8424920185 × 10³¹ J,
gravitational energy −1.6863127458 × 10³² J and zero momentum in kg m/s.
Seed 42 gave the same inventory with one worker, reverse delivery and
799 reversed requests. The index grew from 2,637 to 6,221 references.

For each S07 layer, centre outward, the [variance](../@engine/test/seeded-planet/Variation.cpp)
of the Fe mass fraction x is Σm(x − μ)² / Σm with μ = Σmx / Σm. The outer
points are coarse occupied volumes. Their pressure represents the material
in the volume, while the free face carries zero load.

| Seed | Fe fraction range | Layer 0 variance | Layer 1 | Layer 2 | Layer 3 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0 | 0.299040–0.300980 | 4.489 × 10⁻⁸ | 1.605 × 10⁻⁷ | 1.390 × 10⁻⁷ | 2.396 × 10⁻⁸ |
| 42 | 0.299167–0.301071 | 6.457 × 10⁻⁸ | 1.386 × 10⁻⁷ | 1.566 × 10⁻⁷ | 2.717 × 10⁻⁸ |
| 43 | 0.298113–0.301447 | 2.248 × 10⁻⁷ | 5.564 × 10⁻⁷ | 3.333 × 10⁻⁷ | 3.584 × 10⁻⁸ |

For independent mass-weighted draws the mean squared difference is twice
the whole-body variance. The study groups every unordered pair of distinct
centroids by distance into 16 bins across the mesh diameter. It weights both
distance and squared difference by the product of the two masses. Divide each
mean squared difference by twice the variance. A value of one matches
independent draws. The first crossing of 0.5 between populated bin means
is a descriptive scale of the committed field. This choice of statistic,
binning and interpolation carries no experimental calibration.

| Seed 42 input length (km) | Amplitude | Whole-body variance | Contrast at mean 686 km | First crossing (km) |
| ---: | ---: | ---: | ---: | --- |
| 1,500 | 0.01 | 6.013 × 10⁻⁸ | 0.774 | Unresolved in first occupied bin |
| 3,000 | 0.01 | 7.925 × 10⁻⁸ | 0.178 | 1,332–2,123, interpolated 1,570 |
| 3,000 | 0.005 | 1.981 × 10⁻⁸ | 0.178 | 1,332–2,123, interpolated 1,570 |
| 6,000 | 0.01 | 1.937 × 10⁻⁸ | 0.052 | 2,123–2,927, interpolated 2,783 |

The bins are 825 km wide. At 1,500 km input length the first sampled
contrast already exceeds half, so there is no measured lower bracket.
On the separate 200-point grid, all three seeds passed inventory and
variability checks against the local S07 reference with gravitational energy
−1.6798331474 × 10³² J. Seed 42 also passed replay, fresh S10 integration
and the static S05 comparison. Whole-body variances for seeds 0, 42 and
43 were 6.048 × 10⁻⁸, 6.106 × 10⁻⁸ and 1.366 × 10⁻⁷.

## Equal-depth observations

The [queries](../@engine/test/seeded-planet/Response.cpp) locate both faces on
the line through (1, 1/3, 1/7) and the centre before examining composition.
Each side uses its own last occupied radius and subtracts the same depth.
This keeps the face query inside even if the two radii round differently.
Check each radius by intersecting the ray with the four planes of the final
occupied element and taking its first exit. Allow 32 binary64 epsilons
times the radius for normal construction, dot products and division on
these non-grazing probes. The locations below use the unmixed run.

| Point | Layer | Position (m) | Depth (m) |
| ---: | ---: | --- | ---: |
| 787 | 3 | (5852861.981, 1950953.994, 836123.140) | 1.000 |
| 607 | 3 | (-5852861.981, -1950953.994, -836123.140) | 1.000 |
| 307 | 1 | (1950954.307, 650318.102, 278707.758) | 4150573.144 |
| 127 | 1 | (-1950954.307, -650318.102, -278707.758) | 4150573.144 |

| Seed | Fe fraction at 787 | Fe fraction at 607 | Fe fraction at 307 | Fe fraction at 127 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.299860057 | 0.300066883 | 0.300207784 | 0.300152785 |
| 42 | 0.299980828 | 0.300010971 | 0.300549311 | 0.299442925 |
| 43 | 0.299982798 | 0.300092045 | 0.299721943 | 0.300394713 |

At seed 42 and 3,000 km the opposite buried samples change in different directions.
Each Fe gain displaces the same mass of silicate. S04 recovers the new
state using the exchanged energy and unchanged occupied volume.

| Point | Amplitude | Fe (10²¹ kg) | Internal (10²⁸ J) | Pressure (GPa) | Temperature (K) | Liquid share of silicate |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 307 | 0 | 1.33871742 | 2.61979675 | 123.81745 | 4615.047 | 0.813577 |
| 307 | 0.005 | 1.33994304 | 2.61945202 | 123.73014 | 4616.080 | 0.813901 |
| 307 | 0.01 | 1.34116866 | 2.61910728 | 123.64289 | 4617.113 | 0.814225 |
| 127 | 0 | 1.33871742 | 2.61979675 | 123.81745 | 4615.047 | 0.813577 |
| 127 | 0.005 | 1.33747447 | 2.62008997 | 123.90495 | 4613.918 | 0.813238 |
| 127 | 0.01 | 1.33623153 | 2.62038319 | 123.99251 | 4612.788 | 0.812898 |

At point 787 the same full amplitude changes Fe by −3.237 × 10¹⁷ kg,
internal energy by −3.402 × 10²² J and pressure by +0.96968 MPa.
At all four probes, halving the amplitude halves the local composition
and energy changes within rounding. Each pair of settings resolves a
pressure or temperature change above 0.1 Pa or 2 × 10⁻⁶ K, twice the S04
regression allowances. Fe fraction differences must exceed 16 binary64
epsilons, twice the S07 point allowance. These numerical bounds establish
distinguishability within the model. They do not measure material-law uncertainty.
