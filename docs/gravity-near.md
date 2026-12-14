# Repeated near interactions

[RepeatedInteraction](../@simulation/src/gravity-near/fn/RepeatedInteraction.cpp) shares the integral for an ordered pair of uniform tetrahedra within one automatic traversal. The caller still accounts for every distinct pair once, retaining its two actual masses and centroids. Self energy and pairs beyond the sum of the enclosing radii go straight to [bodyInteraction](../@simulation/src/gravity-interaction/fn/BodyInteraction.cpp). No table survives the traversal. Direct evaluation remains available as a control.

## Exact translation

For every corner **x** of the first tetrahedron, require the stored arm **a** to equal **x** − **c**₁ exactly. Apply the same rule to the arms **b** of the second tetrahedron and to **d** = **c**₂ − **c**₁. Each of these 27 scalar subtractions must have a zero [TwoSum residual](credits.md#exact-geometry-of-repeated-gravity-pairs) and agree with the stored value. This assumes ordinary binary64 round-to-nearest arithmetic with gradual underflow. Any loss takes the direct path.

Compare all ordered arms, both radii and **d** for equality. The original world corners are then **c**₁ + **a** and **c**₁ + **d** + **b** in exact arithmetic. Thus every pair of slots has the same world equality relation in two matching entries. The preferred shared vertex and any transposed alternative follow from precisely those equalities. There is no need to reconstruct rounded world positions or duplicate the shared-vertex selection. A translation that preserves a rounded arm but breaks an exact contact fails the residual check. Rotations, permutations and changes of scale receive no symmetry reduction.

## Mass and range

The [isolated potential](credits.md#isolated-gravitational-field) is linear in source density. For fixed shapes each element of mass is its body's mass times its volume fraction. In the [pair integrals](gravity-interaction.md#resultants-for-mechanics), each contribution to energy (J), force (N) and both intrinsic torques (N·m) therefore scales by the same positive factor (m₁ / 1 kg)(m₂ / 1 kg). Moment arms in metres stay fixed. The same factor cancels from each [relative integration indicator](gravity.md#adaptive-interaction-error) in exact arithmetic. Neither the Newtonian constant nor the quadrature changes.

Use a 1 kg copy of each body on a miss. Apply the actual mass factor once to all ten components on both a miss and a hit. This gives the same arithmetic for a given input regardless of insertion order, collision or eviction. Direct integration with the original masses can round differently and a borderline adaptive decision can change. If the unit calculation fails or the result falls outside the range below, repeat the direct calculation with the original bodies and return its result or its error.

Sharing has a deliberately limited numerical domain.

- Each mass is between 2⁻¹²⁸ and 2¹²⁸ kg. Their product in these units is normal between 2⁻²⁵⁶ and 2²⁵⁶. Require a negative unit energy, nonzero force and magnitude between 2⁻⁵¹² and 2⁵¹² for every nonzero unit component. Scaled nonzero components then have magnitudes between 2⁻⁷⁶⁸ and 2⁷⁶⁸, well inside the normal binary64 range. No unguarded product is formed for extreme masses.
- Each radius R lies between 2⁻⁶⁴ and 2⁶⁴ m. The radii differ by at most a factor of two. Require 6V ≥ R³/8 for each tetrahedron of volume V. Since an edge is at most 2R, this excludes altitudes below R/32. A point on the target is at most five source radii from the source centre, so the [single-source kernel](gravity-kernel.md) uses the nearby length scale. Its Gm/R and Gm/R² scales remain far inside the normal range (roughly 2⁻²⁹⁰ to 2²²³ in the corresponding SI units). These margins restrict reuse only. Thin or extreme cases retain the direct solver's own domain and rejection behavior.

## Storage

The hash folds ordered binary64 coordinates with a multiplier of 31, mapping both signed zeros to zero. It selects one of 257 buckets. Only the full comparison can produce a hit. Each bucket holds eight entries and replaces its last entry on overflow. A radius of zero denotes an unused entry. Allocate on the first successful insertion into each bucket. If the allocation fails, return the computed result without retaining it.

`reusedInteractions` counts hits. `peakBytes` counts allocated bucket payload. On macOS arm64 an entry takes 312 bytes, one bucket 2,496 bytes, all buckets together at most 641,472 bytes. The local state itself takes 2,072 bytes. Allocator metadata and the integrator's own temporary storage are separate. One comparison examines at most eight entries even if every geometry differs.
