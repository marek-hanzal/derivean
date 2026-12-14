# Gravity between finite material volumes

## Resultants for mechanics

[Mechanical fields](gravity.md#mechanical-results) refer to the same immutable S01 inventory as the point query. [Integration](../@simulation/src/gravity-interaction/fn/IntegrateGravity.cpp) counts each unordered interaction once. The direct method resolves each pair individually. Automatic evaluation uses the [mutual tree](gravity-tree.md) from 65 volumes, retaining the same direct calculation for unresolved neighbours. See [repeated geometry](gravity-near.md) and [accuracy and scaling measurements](gravity-scaling.md). Work in metres relative to each S01 centroid, keep the centroid in the planet frame, and accumulate the signed vector components and joules with [compensated sums](credits.md#geometry-and-numerical-methods).

For mass elements at **x** in A and **y** in B, put **d** = **y** − **x** and r = |**d**|. The [isolated Newtonian law](credits.md#isolated-gravitational-field) gives

- dU = −G dmₐ dmᵦ / r in J.
- d**F**ₐ = G **d** dmₐ dmᵦ / r³ in N and d**F**ᵦ = −d**F**ₐ.
- d**τ**ₐ = (**x** − **c**ₐ) × d**F**ₐ and d**τ**ᵦ = (**y** − **c**ᵦ) × d**F**ᵦ in N·m.

For a fixed **x**, every infinitesimal reaction in B passes through **x** because **d** × d**F**ₐ = 0. Thus the exact reaction about **c**ᵦ is (**x** − **c**ᵦ) × (−dmₐ **g**ᵦ(**x**)). This eliminates the inner integral using the [single tetrahedron field](../@simulation/src/gravity/fn/TetrahedronGravity.hpp). Each outer sample delivers both moments and one force with opposite signs. The system never subtracts a residual force or torque. [Marcello, equations 12–13 and figure 1a](credits.md#gravity-of-pairs-of-finite-volumes), motivates checking both balances.

For S10, apply **F**ᵢ at **c**ᵢ and retain **τ**ᵢ about that point. About any origin **o**, the contribution is (**c**ᵢ − **o**) × **F**ᵢ + **τ**ᵢ. The mass-weighted acceleration is **F**ᵢ / mᵢ in m/s². Dropping the couple loses angular information. A future momentum transfer or deformation rule must account for it. No spin state, work update or motion is implied here. The gravitational energy is separate from thermal energy. Between two configurations the change in gravitational energy includes any change of self energy.

## Self energy of a uniform tetrahedron

For two independent uniform positions in the same tetrahedron, the binding energy is −Gm²/2 times the mean inverse separation. [Beck, equation 1.186](credits.md#independent-volume-integration), applied at degree −1 gives a prefactor 12/(5·4·3·2 V) = 1/(10 V). Each vertex and opposite face contributes area times altitude, 3V. Each pair of opposite edges contributes the magnitude of the scalar triple product of the two edges and their connecting vector, 6V. The four vertex-to-face means therefore have weight 3/10 each and the three edge-to-edge means 6/10 each.

The difference of uniform points on two opposite edges is uniform over the parallelogram of their four endpoint differences. Split each parallelogram along one diagonal. This gives ten triangle means, all with weight 3/10. For each triangle of separation vectors form the tetrahedron with apex at the origin. Its uniform radial density 3t² on [0,1] contributes a factor ∫₀¹ 3t dt = 3/2 to its mean inverse distance. With mass m assigned to each integration domain, its apex potential Φ equals −3Gm/2 times the triangle mean. Including the original factor ½, the self energy is **(m/10) Σ Φ** in joules.

[The implementation](../@simulation/src/gravity-interaction/fn/BodyInteraction.cpp) evaluates the four vertex potentials on the original S01 corners. The other six use differences of original endpoints, avoiding an extra rounding through the centroid. These domains are quadrature geometry only. All ten calls use the [analytic surface integral](gravity-kernel.md) at a vertex. There is no preferred apex or adaptive stopping error for self energy. Rounding in endpoint differences can still affect very thin shapes. An unresolved domain or an unrepresentable result fails the calculation. Self force and torque vanish by exchange symmetry, even when the centroid probe reads a nonzero acceleration.

## Exact radial integral at a shared vertex

Suppose both tetrahedra have vertex **p**. A uniform draw in A can be written **p** + t(**x** − **p**) with **x** uniform on the opposite face and radial probability 3t² dt on [0,1]. Split the double volume integral according to which radial parameter is larger. In the half where A has the larger parameter t, B occupies a copy of itself scaled by t about **p**, with mass fraction t³. Represent B by its full original volume in the inner integral. The joint weight becomes 3t⁵ dt. The other half exchanges A and B. Equality has zero measure.

The potential kernel scales as 1/t and the force kernel as 1/t². For each face point with normalized weight w, the integrals of 3t⁴ and 3t³ give

- energy (3/5) mₐ w Φᵦ(**x**),
- force (3/4) mₐ w **g**ᵦ(**x**),
- a common application point **p** + (4/5)(**x** − **p**) for the two opposite forces. The radial first moment divided by the radial force weight is (3/5)/(3/4).

The [two face integrals](../@simulation/src/gravity-interaction/fn/BodyInteraction.cpp) add. The integrable singularity needs no smoothing or artificial separation. This reduction applies equally to vertex, edge and face contacts.

## Quadrature and rejection

The [Witherden–Vincent rules](credits.md#gravity-of-pairs-of-finite-volumes) have positive interior nodes. Convert each published coordinate s to (s+1)/2, recover the remaining barycentric coordinate from the sum of one, and divide weights by the reference area 2 or volume 4/3. [The stored generators](../@simulation/src/gravity-interaction/constant/GravityQuadrature.hpp) expand into unique permutations. On a d-simplex the mean of a barycentric monomial with exponents kᵢ is d! ∏ kᵢ! / (d + Σ kᵢ)!, by repeated integration. The tests verify all 183 monomials at the stated degrees within 10⁻¹⁴ relative, allowing rounding in the tables, powers and sums. Products of lower degree follow by multiplying by powers of the coordinate sum.

1. For two distinct volumes with a common vertex, compare face means at degrees 4 and 6 (6 and 12 nodes). Use the lowest pair of S01 corner slots ordered by larger then smaller index. If two vertices have these indices transposed, evaluate both choices.
2. Otherwise use the maximum corner distance from each centroid as an enclosing radius R. When the centroid separation exceeds Rₐ + Rᵦ the singularity is outside both enclosing balls. Try the full product rules of degrees 5 and 6 (14² and 24² sample pairs). Each pair acts along its actual line of centres. Accept the finer result only if the two rules agree. Separation alone supplies no accuracy guarantee.
3. For close [crossing slender volumes](gravity-slender.md), integrate along the long axes. For [similarly oriented thin volumes](gravity-contact.md), resolve the thickness and the projected edges explicitly. Each method reports an uncovered geometry, a resolved result or an error. Only uncovered geometry passes to the next method.
4. For the remaining pairs, integrate the continuous source field over the body of smaller radius with 14 and 24 volume samples. Tied radii use both directions. For equivalent choices in steps 1 and 4, require the two independent values to differ by at most twice the tolerance relative to their mean, then use that mean. This preserves symmetry under exchanging sources.

In the product rules the coefficient of **d** contains r⁻³. A normal final force can hide severe rounding of this coefficient in the subnormal range. Write each mass as fᵢ 2ᵉⁱ kg with ½ ≤ fᵢ < 1 and take k = floor(log₂(distance between centroids in metres)). Evaluate the rules with G fₐ fᵦ 2²ᵏ, then multiply all accumulated components by 2 raised to eₐ + eᵦ − 2k before comparing the rules. The common binary rescaling leaves the relative weights and moment arms unchanged.

For the [adaptive face and volume rules](../@simulation/src/gravity-interaction/fn/IntegrateRegion.hpp), rebuild totals from all live regions after each longest-edge bisection. Recompute the weighted changes against the **current** finer energy and force, including every untouched region. Each child has half the parent weight. Choose the largest contribution by scanning the current partition. The [adaptive error contract](gravity.md#adaptive-interaction-error) defines the normalizations and stopping test. The two radial contributions have separate scales. Length-squared and radius comparisons retain earlier choices within 64 binary64 epsilons. This allows for rounding in rotation, centring and dot products. The 10⁻⁴ threshold measures observed change. It cannot bound a feature missed by both rules or relative error after cancellation.

A limit of 512 live regions per integral bounds work and memory. Each split replaces one region by two, hence at most 1,023 evaluations of both rules per integral. A remaining excess, unresolved field, conflicting estimates, or unrepresentable scale rejects the entire result with the pair indices. The caller must pass the error to [sample rejection](architecture.md#requests-and-publication). Extremely thin elements can trigger expensive wider arithmetic in the single-source solver. The method assumes representable positive normal scales. Quantization of the original corners, poorly conditioned geometry and power-of-two exponent limits remain numerical constraints.

## Independent checks

Run `mise run test-core --only gravityInteraction` and `.out/simulation/simulation-tests --only gravityInteraction --verbose`. The [translated-pair check](../@simulation/test/gravity-interaction/TranslatedPair.cpp) integrates the exact distribution of separations for two translated copies of a skew tetrahedron, without the field kernel or the production rules. The two masses are 20,000 and 50,000 kg. In metres the corners are (0,0,0), (1.5,0.25,−0.5), (−0.25,1,0.125), (0.5,−0.25,1). Use the same nominal [G](credits.md#physical-constants-and-blackbody-color) in each calculation.

For uniform independent barycentric vectors a and b let q = b − a. Its four entries sum to zero. Write q = t(v − u) with t the sum of positive entries, v and u nonnegative vectors of unit sum supported on the positive and negative slots respectively. For fixed q the possible a form tu + (1−t) times the unit simplex, of coordinate volume (1−t)³/6. Each original density is 6, so the density of q is 6(1−t)³. Conditional average arms relative to the centroids are t times the positions given by u and v in the centred tetrahedron. Forces depend only on q, so these mean arms give exact conditional torques.

Integrate the 14 sign partitions. The two free coordinates in u and v give the Jacobian t², over a triangle or a product of two intervals. For a triangle the linear interpolation of a segment towards the third corner adds a factor 1 minus the interpolation parameter. For self energy, radial integration including ½ gives 3∫₀¹ t(1−t)³ dt = 3/20. On each remaining unit interval use equal subintervals with two equal weights about the midpoint at distances width/√12, matching the variance and all moments through degree three.

The following are Euclidean errors against 24 subintervals per axis. The first column after displacement gives the change in reference force from 12 to 24. The test checks individual components, including both torques before summation. Its absolute moment scale uses a 1 m arm.

| Displacement (m) | Reference change (N) | Force (N) | First couple (N·m) | Second couple (N·m) | Mutual energy (J) | System moment (N·m) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (1, 0.875, 0.125) | 3.53×10⁻⁷ | 1.92×10⁻⁷ | 2.23×10⁻⁷ | 7.47×10⁻⁸ | 4.00×10⁻⁸ | 1.30×10⁻¹⁸ |
| (1.5, 0.25, −0.5) | 1.67×10⁻⁷ | 1.19×10⁻⁸ | 1.26×10⁻⁸ | 8.49×10⁻⁹ | 1.75×10⁻⁸ | 4.85×10⁻¹⁸ |
| (8, 7, 1) | 4.43×10⁻⁹ | 2.95×10⁻¹⁰ | 8.09×10⁻¹² | 7.36×10⁻¹² | 3.14×10⁻⁹ | 2.79×10⁻¹⁸ |

For the first displacement, increasing reference resolution from 32 to 64 changes force by 6.97×10⁻⁹ N. The estimated production error includes reference error. Omitting both intrinsic couples leaves 0.004659 N·m in this case. Opposite forces sum to zero directly. The roundoff checks allow 10⁻¹⁵ times the force scale in N and 10⁻¹³ times that scale with a 1 m arm in N·m for the reductions and cross products. Exchanging the source order, rotating an edge with transposed slots and rescaling both masses by 2⁻³⁰⁰, 2⁻²⁶³ and 2³⁰⁰ check the computation independently of the shape approximation.

For a uniform 1 m cube of 60,000 kg split into six tetrahedra, [Seidov and Skvirsky, equation 32](credits.md#gravity-of-pairs-of-finite-volumes), gives −0.226136147084 J. Integration gives −0.226136157108 J. Bisecting the skew tetrahedron along edge 1–2 changes the total energy by 3.10×10⁻¹⁰ J including the children's mutual interaction. These are Newtonian numerical checks. They supply no laboratory validation of the material representation.

[Range checks](../@simulation/test/gravity-interaction/GravityRangeTests.cpp) use two translated unit simplexes at distances of 2⁴¹ through 2⁴³ m. The displacement about the centroid separation has zero mean, so the first shape correction to Gm²/distance² is quadratic in the size ratio, below 10⁻²³ relative. The 10⁻¹² relative allowance covers rounding in up to 576 node pairs. At 2⁴² m and 1.1540759194961918×10⁻¹³⁶ kg each, the reference force is 4.595733604240948×10⁻³⁰⁸ N. The unscaled coefficient caused a 1.371% excess despite agreement between rules. With scaling the relative difference is 6.66×10⁻¹⁶ on macOS arm64.

### Self energy checks

The direct difference distribution above gives −0.03269952489134, −0.03269952678970, −0.03269952690927 and −0.03269952691676 J for the 20,000 kg skew volume at 12, 24, 48 and 96 divisions. The analytic value is −0.03269952691726 J. The test allows 3×10⁻⁹ J at 24 divisions, covering the observed 12-to-24 change. This integral and the cube check do not use Beck's formula.

For a separate 1,000 kg tetrahedron with corners (0,0,0), (1,0,0), (0,1,0), (−2,−1.875,h) in metres, all 24 permutations give −6.55733395556372×10⁻⁵ J at h = 1.5 m, spanning 4.1×10⁻²⁰ J. Raising h from 1.51505 to 1.51506 m increases the energy by 7.223171×10⁻¹¹ J. A single opposite-face integration at h = 1.5 m had underestimated the magnitude by 0.1995% despite agreement between face rules within 8.21×10⁻⁶ relative. It also gave a change of −1.28816×10⁻⁷ J across the two nearby heights. The stored comparison uses [direct quadrature](../@simulation/test/gravity-reference/DirectGravity.cpp) of the four face and three edge products at order 512. This check shares the reduction with production and uses a separate integration method. Repeating at 64, 128 and 256 changed the values by less than 1.4×10⁻¹⁷ J. Allow 10⁻¹⁶ J per energy and twice that for the change.

The thin-limit check starts from the 1 kg wedge 0 ≤ z ≤ h y, 0 ≤ y ≤ x ≤ 1 in metre coordinates, h = 2⁻⁴⁰. Its projected probability density is 6y. For planar displacement (s,t) put D = max(|s|, |t|, |s−t|). The overlap of the two projected triangles is a translated copy of scale 1−D when D ≤ 1. Integrating 36y(y+t) over it gives displacement density 6|t|(1−D)³ + 3(1−D)⁴. By symmetry take s ≥ 0 and double. Write (s,t) = D(a,b), using (1−u,−u), (1,u), (u,1) for the three sectors with 0 ≤ u ≤ 1. The Jacobian D cancels the inverse-distance radial factor. Integrating over D leaves 0.3(2+|b|)/√(a²+b²). Integrating over u gives planar energy −0.15 G [2(√2−1) + (10+5√2) asinh(1)] = −1.58925916019727×10⁻¹⁰ J in these units.

The planar displacement density is bounded by 6 and the omitted vertical displacement by h. Integrating 1/r − 1/√(r²+h²) over the plane gives 2πh, bounding the energy change by 6πGh. Add 10⁻¹³ G for rounding. The measured difference was 1.14×10⁻²² J, below the 1.15×10⁻²¹ J allowance. After the oblique rotation below and a threefold enlargement at the same mass, both the limit and the bound scale by 1/3. These checks cover a representable thin wedge, with no guarantee for thickness lost on input.

### Sensitivity

Change only `integrationTolerance`, rebuild, and repeat the partition and cube fixtures in isolation. For thresholds 10⁻³, 10⁻⁴ and 10⁻⁵ the errors in the cube energy are 4.12×10⁻⁷, 1.00×10⁻⁸ and 2.56×10⁻¹⁰ J. At 10⁻⁶ the partition check exhausts the fixed budget. The analytic self energy stays identical at all four thresholds. Individual force components need not improve monotonically.

For corners (0,0,0), (1,0,0), (0,1,0), (0.2,0.3,h) in metres and a translated copy at −1.01h along Z, the [projected slices](gravity-contact.md) resolve both h = 10 mm and h = 1 mm. At 20,000 and 50,000 kg, the first volume receives −1.17916786 N and −1.24979580 N along Z respectively. Increasing the projected orders to 40 and depth order to 12 gave −1.17916785 N and −1.24979587 N. This is a refinement check. The independent column calculation covers the separate 0.2 mm gap.

## Cost and reproducibility

The direct reference visits n(n−1)/2 distinct pairs and n self terms on one CPU thread. It retains O(n) output, centred geometry and compensated reductions, plus the bounded workspace of one integral. See [tree traversal](gravity-tree.md) and [scaling](gravity-scaling.md) for automatic evaluation.

At `d0f0ac73` using forced direct evaluation, rotate both iron spheres through a quarter-turn about Z or the orthogonal matrix with rows (1,2,2), (2,1,−2), (−2,2,−1) divided by 3. Keep each corner slot and mass fixed. The relative change of total energy was zero at 20 points per sphere and at most 2.23×10⁻¹⁶ at 80. The largest per-volume force difference divided by force magnitude was 5.29×10⁻¹⁵. The corresponding couple difference divided by force magnitude times 500,000 m was at most 3.35×10⁻¹⁵. Rounded geometry can still change a refinement decision.

### Historical direct timings

The following measurements concern the listed revisions, before the current adaptive normalization and automatic tree traversal.

On an Apple M3 Max, macOS arm64, release, the timing control uses [ironSpheres](../@simulation/test/gravity-spheres/GravitySpheres.hpp) along X with refinement zero. Assemble a field for each half of the 40 points and a third field for the whole inventory. Time each `gravityMechanics` call separately with a monotonic clock. For the split measurement centre the bodies once, then time [bodyInteraction](../@simulation/src/gravity-interaction/fn/BodyInteraction.cpp) over the three disjoint sets below. Accumulate their energies, which reproduced the whole within 2.3×10⁻¹⁶ relative. Assembly and preparation lie outside the timers. The medians of nine interleaved runs after one warm-up per revision use separate timings, so the columns need not sum exactly.

| Revision | Negative sphere (ms) | Positive sphere (ms) | Both (ms) | 40 self terms (ms) | 380 pairs within spheres (ms) | 400 pairs across spheres (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `1af606ff` | 20.45 | 20.16 | 41.83 | 0.93 | 39.23 | 1.18 |
| `5d6e99b9` | 23.91 | 23.70 | 48.60 | 0.90 | 46.41 | 1.11 |

A separate comparison of `16eddf2e` against `7c20b393` on the same 40 points used 11 interleaved release runs after warm-up. The median for all 40 self terms fell from 0.834 to 0.037 ms with the ten analytic potentials (ten repetitions per timed batch). The whole call took 50.02 and 48.46 ms respectively, with run-to-run variation larger than that difference. All 240 force and intrinsic torque components matched at 17 significant digits. The total energy changed from −2.531917022089041×10²⁷ to −2.531921521158456×10²⁷ J.

A separate three-run median at `5d6e99b9` gave 209 ms and 1,310 ms for two iron spheres of 80 and 320 points each. With [sphereVolumes](../@simulation/test/gravity-spheres/SphereGeometry.hpp), radius 841,945.15 m and density 4,000 kg/m³, a 320-point solid took 519 ms and a 240-point shell 611 ms. The largest measured process peak resident size was 3.02 MB, including the test inventory, executable and allocator. Concurrent builds increased the 40-point median to 89.6 ms in a separate run. These figures describe static evaluation. They establish no frame-time or whole-planet budget.
