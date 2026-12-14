# Repeated near interactions

[RepeatedInteraction](../@simulation/src/gravity-near/fn/RepeatedInteraction.cpp) shares the integral for an ordered pair of uniform tetrahedra within one automatic traversal. The caller still accounts for every distinct pair once, retaining its two actual masses and centroids. Self energy and pairs beyond the sum of the enclosing radii go straight to [bodyInteraction](../@simulation/src/gravity-interaction/fn/BodyInteraction.cpp). No table survives the traversal. Direct evaluation remains available as a control.

## Exact translation

For every corner **x** of the first tetrahedron, require the stored arm **a** to equal **x** − **c**₁ exactly. Apply the same rule to the arms **b** of the second tetrahedron and to **d** = **c**₂ − **c**₁. Each of these 27 scalar subtractions must have a zero [TwoSum residual](credits.md#exact-geometry-of-repeated-gravity-pairs) and agree with the stored value. This assumes ordinary binary64 round-to-nearest arithmetic with gradual underflow. Any loss takes the direct path.

Compare all ordered arms, both radii and **d** for equality. The original world corners are **c**₁ + **a** and **c**₁ + **d** + **b** in exact arithmetic. Thus every pair of slots has the same world equality relation in two matching entries. The preferred shared vertex and any transposed alternative follow from precisely those equalities. There is no need to reconstruct rounded world positions or duplicate the shared-vertex selection. A translation that preserves a rounded arm but breaks an exact contact fails the residual check. Rotations, permutations and changes of scale receive no symmetry reduction.

## Mass and range

The [isolated potential](credits.md#isolated-gravitational-field) is linear in source density. For fixed shapes each element of mass is its body's mass times its volume fraction. In the [pair integrals](gravity-interaction.md#resultants-for-mechanics), each contribution to energy (J), force (N) and both intrinsic torques (N·m) therefore scales by the same positive factor (m₁ / 1 kg)(m₂ / 1 kg). Moment arms in metres stay fixed. The same factor cancels from each [relative integration indicator](gravity.md#adaptive-interaction-error) in exact arithmetic. Neither the Newtonian constant nor the quadrature changes.

Use a 1 kg copy of each body on a miss. Apply the actual mass factor once to all ten components on both a miss and a hit. This gives the same arithmetic for a given input regardless of insertion order, collision or eviction. Direct integration with the original masses can round differently and a borderline adaptive decision can change. If the unit calculation fails or the result falls outside the range below, repeat the direct calculation with the original bodies and return its result or its error.

Sharing has a deliberately limited numerical domain.

- Each mass is between 2⁻¹²⁸ and 2¹²⁸ kg. Their product in these units is normal between 2⁻²⁵⁶ and 2²⁵⁶. Require a negative unit energy, nonzero force and magnitude between 2⁻⁵¹² and 2⁵¹² for every nonzero unit component. Scaled nonzero components then have magnitudes between 2⁻⁷⁶⁸ and 2⁷⁶⁸, well inside the normal binary64 range. No unguarded product is formed for extreme masses.
- Each radius R lies between 2⁻⁶⁴ and 2⁶⁴ m. The radii differ by at most a factor of two. Require 6V ≥ R³/8 for each tetrahedron of volume V. Since an edge is at most 2R, this excludes altitudes below R/32. A point on the target is at most five source radii from the source centre, so the [single-source kernel](gravity-kernel.md) uses the nearby length scale. Its Gm/R and Gm/R² scales remain far inside the normal range (roughly 2⁻²⁹⁰ to 2²²³ in the corresponding SI units). These margins restrict reuse only. Thin or extreme cases retain the direct solver's own domain and rejection behavior.

## Storage

The hash folds ordered binary64 coordinates with a multiplier of 31, mapping both signed zeros to zero. It selects one of 257 buckets. Only the full comparison can produce a hit. Each bucket holds eight entries and replaces its last entry on overflow. A radius of zero denotes an unused entry. Allocate on the first successful insertion into each bucket. If the allocation fails, return the computed result without retaining it.

`reusedInteractions` counts hits. `peakBytes` counts allocated bucket payload. On macOS arm64 an entry takes 312 bytes, one bucket 2,496 bytes, all buckets together at most 641,472 bytes. The local state itself takes 2,072 bytes. Allocator metadata and the integrator's own temporary storage are separate. One comparison examines at most eight entries even if every geometry differs.

## Accuracy and rejected inputs

[GravityNearTests](../@simulation/test/gravity-near/GravityNearTests.cpp) translates two copies of the [skew tetrahedron](gravity-interaction.md#independent-checks) with masses 20,000 and 50,000 kg. The first pair has no shared vertex. The second has a common apex. Compare against the independent separation-density integral at 32 divisions after checking its change from 16 divisions. The measured absolute errors include the reference error. Vector errors are Euclidean lengths.

| Displacement (m) | Reference force change (N) | Energy (J) | Force (N) | First couple (N·m) | Second couple (N·m) | Total moment (N·m) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (1, 0.875, 0.125) | 1.12×10⁻⁷ | 2.12×10⁻⁸ | 1.83×10⁻⁷ | 2.22×10⁻⁷ | 7.45×10⁻⁸ | 7.51×10⁻¹⁹ |
| (1.5, 0.25, −0.5) | 5.19×10⁻⁸ | 4.54×10⁻⁹ | 7.76×10⁻⁹ | 1.46×10⁻⁸ | 7.63×10⁻⁹ | 1.94×10⁻¹⁸ |

Use the [pair check](gravity-interaction.md#independent-checks) scales |U|, |**F**| and |**F**| × 1 m. Allow 10⁻⁴ of each scale for quadrature, one tenth of that for reference changes and 10⁻¹³ for exchange and moment balance with rounded vector arithmetic. At 12 to 24 divisions the first reference force changed by 3.53×10⁻⁷ N, above the 3.30×10⁻⁷ N allowance. The finer comparison keeps the same allowance. Reversing the bodies gave zero force sum and exchanged both couples exactly in both cases.

[Identity checks](../@simulation/test/gravity-near/NearIdentity.cpp) include a 2⁻⁶⁰ m gap lost when centring, a 2⁻⁵⁴ m shift lost in a 1.25 m centroid difference, transposed apex slots, a local deformation and a forced collision of nine displacements in one bucket. The tests compare the bits of all ten components on reuse, after eviction and with a fresh table. Masses of 2⁻³⁰⁰ or 2³⁰⁰ kg retain the direct result. Equal masses of 2⁻⁶⁰⁰ or 2⁶⁰⁰ kg and opposite exponents ±1010 retain the direct errors, even with an existing entry for the same shapes.

## Cost on the stored geometry

On macOS arm64, Apple M3 Max, release, the direct control at `ec8d7a93` took 0.801 s and 3.078 s of elapsed time for the near pairs of the 384- and 1,296-volume cubes respectively. The larger cube spent 2.088 s on shared vertices and 0.990 s on the other near pairs. Run the following comparison on the integrated solver at `ce79810e` to separate reuse from changes in the kernels and the [tree](gravity-tree.md).

1. Build the [scaling inventory](../@simulation/test/gravity-scaling/ScalingBody.hpp) with the indicated cells per axis and its varying density. Keep masses and vertex slots fixed through transformations. For the turn use rows (1,2,2), (2,1,−2), (−2,2,−1) times 1/3. For the local change move every occurrence of the origin along X by 1/64 of a cell. For the full deformation add (5×10⁻⁸ m⁻¹)(yz + 0.1x²) to every x. The [radial controls](../@simulation/test/gravity-spheres/SphereGeometry.hpp) use 841,945.15 m, 4,000 kg/m³, solid refinement 2 and shell refinement 1.
2. Centre each body once as in [IntegrateGravity](../@simulation/src/gravity-interaction/fn/IntegrateGravity.cpp). Select i < j in ascending index order with centroid distance at most the sum of radii. Use the same pairs for both functions. Alternate direct and repeated passes, creating one empty table per repeated pass. Time the calls, writing the ten outputs per pair and summing the energies on one CPU thread. Exclude input preparation, array allocation for test results and subsequent error comparisons. Bucket allocations are included.
3. Take the median of three process CPU times per function. Other builds ran on the machine. Small time differences are inconclusive. The memory column counts the additional table payload over direct evaluation.

| Geometry | Volumes | Near pairs | Hits | Direct (ms) | Repeated (ms) | Payload (bytes) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cube 4 | 384 | 18,780 | 18,252 | 848.34 | 20.09 | 546,624 |
| Cube 4, fully deformed | 384 | 18,470 | 0 | 730.05 | 729.92 | 641,472 |
| Cube 4, turned | 384 | 18,780 | 18,252 | 860.22 | 20.48 | 556,608 |
| Cube 6 | 1,296 | 78,354 | 77,826 | 3,254.48 | 23.67 | 561,600 |
| Cube 6, local change | 1,296 | 78,288 | 73,865 | 3,264.18 | 125.59 | 641,472 |
| Stepped sphere 6 | 816 | 47,478 | 46,950 | 2,373.11 | 24.07 | 561,600 |
| Stepped sphere 7 | 1,074 | 64,895 | 394 | 3,191.02 | 3,148.70 | 641,472 |
| Radial solid | 320 | 51,040 | 0 | 595.45 | 603.29 | 641,472 |
| Radial shell | 240 | 9,870 | 0 | 634.21 | 598.07 | 641,472 |

Across these nine cases the largest pair differences from direct evaluation were 1.03×10⁻¹⁵ for energy, 7.80×10⁻¹⁶ for force, 1.32×10⁻¹⁶ for the first couple and 1.30×10⁻¹⁶ for the second. Divide energy and force differences by the direct magnitudes and each couple difference by the direct force magnitude times that body's radius. The largest total moment divided by the direct force magnitude times the sum of radii was 3.18×10⁻¹⁶. These are differences between numerical paths on the same volumes. The independent quadrature errors above are larger.

The 6 × 6 × 6 cube needed 528 evaluations. The stepped sphere with the same width also used 528. Dividing 1,728,000 m by seven instead gives a width that binary64 cannot represent exactly. Rounded cell boundaries, centroids and displacements break exact equivalence even away from the boundary. The hit fraction fell from 98.9% to 0.61% in those two stepped spheres. For [S06](https://github.com/marek-hanzal/derivean/issues/470), plan for zero reuse on a radial tessellation or general clipped cells. Regular interior cells can benefit only to the extent that their stored shapes and separations repeat exactly. A first visit to a region of unique boundary cells can precede many equal interior pairs. The table therefore remains available throughout the traversal.

## Integrated control

At `ce79810e`, pass the same 6 × 6 × 6 cube through `makeMatterView` with `scalingLayout(6)`, assemble the field and call `integrateGravityTree` in both modes. The automatic traversal covered 588,528 pairs through tree interactions and 250,632 individually, including 77,826 hits. It also evaluated 1,296 self terms. The two modes took 7.84 s direct and 0.831 s automatic in a single elapsed-time comparison under concurrent load. Peak resident size for the entire process including both controls and a replay was 7,880,704 bytes. This includes the hierarchy, which accounts for part of the speedup and introduces a separate truncation error.

Relative to direct evaluation the largest per-volume force difference was 2.13×10⁻⁸ and the largest intrinsic torque difference was 1.17×10⁻⁷ in units of direct force times tetrahedron radius. The total energy differed by 1.39×10⁻¹⁰ relative. Summing forces and moments about the origin in point order gave residuals of 7.24×10⁶ N and 4.11×10¹¹ N·m. These are 2.86×10⁻¹⁶ of the sum of direct force magnitudes and 1.45×10⁻¹⁷ of the sum of those magnitudes times centroid distance plus radius for each volume. The public `gravityMechanics` replay reproduced every automatic volume result and the energy bitwise. This also held for the local change, the stepped sphere and the 4 × 4 × 4 cube in its original, turned and locally deformed configurations. No interactive frame budget follows from these static checks.
