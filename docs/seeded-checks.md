# Measuring a seeded planet at time zero

The [engine study](../@engine/test/seeded-planet/CheckSeededPlanet.cpp) starts each
planet in an empty store using [S07](initial-graph.md) defaults, one Deep Time
interval, zero extra margin and the S06 force budget for its selected grid. Each
successful run commits revision 1 at the start of that interval. Reads during
the two S04 batches must still see an empty store.

```sh
mise run test-engine
.out/engine/derivean-engine-tests --seeded-planet 4 1 4
.out/engine/derivean-engine-tests --seeded-planet 4 0 4
/usr/bin/time -l .out/engine/derivean-engine-tests --seeded-reference 4 1 4 42
.out/engine/derivean-engine-tests --seeded-gravity 4 1 4 42
```

The first three numbers are the radial shell count, surface refinement level
and worker count including the caller. The study requires two or more workers
and also runs a single-worker control. Each resolution gets a fresh S07 and
its own acceptance checks. The two single-run commands take a fourth argument
for the unsigned 64-bit seed, then optional amplitude and length in metres.
The reference prints the time spent in the S08 initializer alone. Peak resident
memory from macOS `time -l` includes the whole process, including subsequent
inventory checks. Gravity mode also times an independent S05 integration.

The automatic test uses two shells and refinement zero (80 points). It checks
seed 42 against S07, exercises invalid S05 sources, then covers
[continuation and rollback](seeded-replay.md). The multi-seed study and the
larger pair counts remain manual.

The timing and physical readings below use the macOS arm64 release build at `b38be854`.
On an M3 Max, one run of the reference command above took 4.107 s in
initialization and peaked at 8,781,824 bytes for the process. Before reuse
of S05 mechanics, the same command at `2b83af35` took 6.203 s and peaked at
8,814,592 bytes. Concurrent work and a change to the test accumulators
limit the comparison. The memory figures include those accumulators.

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
  fields and call `gravityMechanics`. Check the owner and compare all binary64
  bits of each mass, centroid, mean acceleration, force, torque, self energy
  and the total binding energy. This exercises the full public calculation
  even if initialization reuses S07 mechanics.

## Composition on 800 points

These measurements use version 1, four shells, refinement one, four workers
and amplitude 0.01 at 3,000,000 m. Every seed and the zero control retain
1.52290335 × 10²⁴ kg Fe and 3.55344115 × 10²⁴ kg Mg₂SiO₄, internal energy
1.8086372763 × 10³¹ J, gravitational energy −1.6790443382 × 10³² J and
zero momentum in kg m/s. Seed 42 gave the same inventory with one worker,
reverse delivery and 799 reversed requests. The index grew from 2,637 to
6,221 references. The storage permutation check passed with production
revision `18a5e48f` on 80, 200 and 800 points. On 80 points the index
visited point 70 first. Writing each point back to its original slot
failed the first geometry check before proposing on the rebuilt fields.

For each S07 layer, centre outward, the [variance](../@engine/test/seeded-planet/Variation.cpp)
of the Fe mass fraction x is Σm(x − μ)² / Σm with μ = Σmx / Σm. The outer
points are coarse occupied volumes. Their pressure represents the material
in the volume, while the free face carries zero load.

| Seed | Fe fraction range | Layer 0 variance | Layer 1 | Layer 2 | Layer 3 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0 | 0.299041–0.300979 | 4.512 × 10⁻⁸ | 1.600 × 10⁻⁷ | 1.381 × 10⁻⁷ | 2.203 × 10⁻⁸ |
| 42 | 0.299169–0.301069 | 6.477 × 10⁻⁸ | 1.385 × 10⁻⁷ | 1.556 × 10⁻⁷ | 2.473 × 10⁻⁸ |
| 43 | 0.298113–0.301443 | 2.262 × 10⁻⁷ | 5.543 × 10⁻⁷ | 3.283 × 10⁻⁷ | 3.250 × 10⁻⁸ |

For independent mass-weighted draws the mean squared difference is twice
the whole-body variance. The study groups every unordered pair of distinct
centroids by distance into 16 bins across the mesh diameter. It weights both
distance and squared difference by the product of the two masses. Divide each
mean squared difference by twice the variance. A value of one matches
independent draws. The first crossing of 0.5 between populated bin means
is a descriptive scale of the committed field. This choice of statistic,
binning and interpolation carries no experimental calibration.

| Seed 42 input length (km) | Amplitude | Whole-body variance | Contrast at mean 685 km | First crossing (km) |
| ---: | ---: | ---: | ---: | --- |
| 1,500 | 0.01 | 5.952 × 10⁻⁸ | 0.769 | Unresolved in first occupied bin |
| 3,000 | 0.01 | 7.752 × 10⁻⁸ | 0.181 | 1,333–2,120, interpolated 1,559 |
| 3,000 | 0.005 | 1.938 × 10⁻⁸ | 0.181 | 1,333–2,120, interpolated 1,559 |
| 6,000 | 0.01 | 1.893 × 10⁻⁸ | 0.052 | 2,120–2,921, interpolated 2,739 |

The bins are 823 km wide. At 1,500 km input length the first sampled
contrast already exceeds half, so there is no measured lower bracket.
The same effect limits some measurements on coarser grids. On the separate
200-point grid, all three seeds passed inventory and variability checks
against the local S07 reference with gravitational energy −1.6728431029 × 10³² J.
Seed 42 also passed replay and fresh S05 integration. Whole-body variances for
seeds 0, 42 and 43 were 5.875 × 10⁻⁸, 5.990 × 10⁻⁸ and 1.339 × 10⁻⁷.

## Equal-depth observations

The [queries](../@engine/test/seeded-planet/Response.cpp) locate both faces on
the line through (1, 1/3, 1/7) and the centre before examining composition.
Each side uses its own last occupied radius and subtracts the same depth.
This keeps the face query inside even if the two radii round differently.
Point 787 at (5,842,172.885, 1,947,390.962, 834,596.126) m lies one metre
inside the near face. Point 607 is its antipode. Each is in the same
tetrahedron as the corresponding exposed face. The buried points 307 and
127 lie at ±(1,947,391.275, 649,130.425, 278,198.754) m, both at depth
4,142,992.944 m. No view is needed to initialize or query them.

| Seed | Fe fraction at 787 | At 607 | At 307 | At 127 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.299861064 | 0.300066611 | 0.300205381 | 0.300152769 |
| 42 | 0.299980937 | 0.300011088 | 0.300543514 | 0.299443315 |
| 43 | 0.299982863 | 0.300091415 | 0.299723910 | 0.300398150 |

An extra reading of the same four points at seed 42 gave these changes in
Fe fraction relative to the 3,000 km run at amplitude 0.01. The study checks
the spatial contrast of the whole field for these length changes.

| Input length (km) | Change at 787 | At 607 | At 307 | At 127 |
| ---: | ---: | ---: | ---: | ---: |
| 1,500 | +0.000019063 | −0.000011088 | +0.000363861 | −0.000359564 |
| 6,000 | +0.000035215 | −0.000072177 | −0.000291753 | +0.000278794 |

At seed 42 and 3,000 km the opposite buried samples change in different directions.
Each Fe gain displaces the same mass of silicate. S04 recovers the new
state using the exchanged energy and unchanged occupied volume.

| Point | Amplitude | Fe (10²¹ kg) | Internal (10²⁸ J) | Pressure (GPa) | Temperature (K) | Liquid share of silicate |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 307 and 127 | 0 | 1.34760142 | 2.66453720 | 125.78696 | 4634.520 | 0.813369 |
| 307 | 0.005 | 1.34882215 | 2.66413753 | 125.69836 | 4635.492 | 0.813682 |
| 307 | 0.01 | 1.35004289 | 2.66373785 | 125.60981 | 4636.462 | 0.813995 |
| 127 | 0.005 | 1.34635110 | 2.66483553 | 125.87563 | 4633.369 | 0.813027 |
| 127 | 0.01 | 1.34510079 | 2.66513386 | 125.96435 | 4632.216 | 0.812686 |

At 787 the same full amplitude removes 3.538 × 10¹⁷ kg Fe, adds
1.294 × 10²³ J and raises pressure by 1.296 MPa. At all four probes,
halving the amplitude halves the local composition and energy changes
within rounding. Each pair of settings resolves a pressure or temperature
change above 0.1 Pa or 2 × 10⁻⁶ K, twice the S04 regression allowances.
Fe fraction differences must exceed 16 binary64 epsilons, twice the S07
point allowance. These numerical bounds establish distinguishability
within the model. They do not measure material-law uncertainty.
