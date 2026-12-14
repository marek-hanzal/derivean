# Gravity between finite material volumes

## Resultants for mechanics

[Mechanical fields](gravity.md#mechanical-results) refer to the same immutable S01 inventory as the point query. [Integration](../@simulation/src/gravity-interaction/fn/IntegrateGravity.cpp) visits every unordered pair once. Work in metres relative to each S01 centroid, keep the centroid in the planet frame, and accumulate the signed vector components and joules with [compensated sums](credits.md#geometry-and-numerical-methods).

For mass elements at **x** in A and **y** in B, put **d** = **y** − **x** and r = |**d**|. The [isolated Newtonian law](credits.md#isolated-gravitational-field) gives

- dU = −G dmₐ dmᵦ / r in J.
- d**F**ₐ = G **d** dmₐ dmᵦ / r³ in N and d**F**ᵦ = −d**F**ₐ.
- d**τ**ₐ = (**x** − **c**ₐ) × d**F**ₐ and d**τ**ᵦ = (**y** − **c**ᵦ) × d**F**ᵦ in N·m.

For a fixed **x**, every infinitesimal reaction in B passes through **x** because **d** × d**F**ₐ = 0. Thus the exact reaction about **c**ᵦ is (**x** − **c**ᵦ) × (−dmₐ **g**ᵦ(**x**)). This eliminates the inner integral using the [single tetrahedron field](../@simulation/src/gravity/fn/TetrahedronGravity.hpp). Each outer sample delivers both moments and one force with opposite signs. The system never subtracts a residual force or torque. [Marcello, equations 12–13 and figure 1a](credits.md#gravity-of-pairs-of-finite-volumes), motivates checking both balances.

For S10, apply **F**ᵢ at **c**ᵢ and retain **τ**ᵢ about that point. About any origin **o**, the contribution is (**c**ᵢ − **o**) × **F**ᵢ + **τ**ᵢ. The mass-weighted acceleration is **F**ᵢ / mᵢ in m/s². Dropping the couple loses angular information. A future momentum transfer or deformation rule must account for it. No spin state, work update or motion is implied here. The gravitational energy is separate from thermal energy. Between two configurations the change in gravitational energy includes any change of self energy.

## Exact radial integral at a shared vertex

Suppose both tetrahedra have vertex **p**. A uniform draw in A can be written **p** + t(**x** − **p**) with **x** uniform on the opposite face and radial probability 3t² dt on [0,1]. Split the double volume integral according to which radial parameter is larger. In the half where A has the larger parameter t, B occupies a copy of itself scaled by t about **p**, with mass fraction t³. Represent B by its full original volume in the inner integral. The joint weight becomes 3t⁵ dt. The other half exchanges A and B. Equality has zero measure.

The potential kernel scales as 1/t and the force kernel as 1/t². For each face point with normalized weight w, the integrals of 3t⁴ and 3t³ give

- energy (3/5) mₐ w Φᵦ(**x**),
- force (3/4) mₐ w **g**ᵦ(**x**),
- a common application point **p** + (4/5)(**x** − **p**) for the two opposite forces. The radial first moment divided by the radial force weight is (3/5)/(3/4).

The [two face integrals](../@simulation/src/gravity-interaction/fn/BodyInteraction.cpp) add. For self energy they are identical. The factor ½ in the system energy leaves precisely one of them. Self force and self torque vanish by pairwise antisymmetry, even though a probe at the centroid can read nonzero acceleration. The integrable singularity needs no smoothing or artificial separation. This reduction applies equally to vertex, edge and face contacts.

## Quadrature and rejection

The [Witherden–Vincent rules](credits.md#gravity-of-pairs-of-finite-volumes) have positive interior nodes. Convert each published coordinate s to (s+1)/2, recover the remaining barycentric coordinate from the sum of one, and divide weights by the reference area 2 or volume 4/3. [The stored generators](../@simulation/src/gravity-interaction/constant/GravityQuadrature.hpp) expand into unique permutations. On a d-simplex the mean of a barycentric monomial with exponents kᵢ is d! ∏ kᵢ! / (d + Σ kᵢ)!, by repeated integration. The tests verify all 183 monomials at the stated degrees within 10⁻¹⁴ relative, allowing rounding in the tables, powers and sums. Products of lower degree follow by multiplying by powers of the coordinate sum.

1. For a common vertex, compare face means at degrees 4 and 6 (6 and 12 nodes). Use the lowest pair of S01 corner slots ordered by larger then smaller index. If two vertices have these indices transposed, evaluate both choices.
2. Otherwise use the maximum corner distance from each centroid as an enclosing radius R. When the centroid separation exceeds Rₐ + Rᵦ the singularity is outside both enclosing balls. Try the full product rules of degrees 5 and 6 (14² and 24² sample pairs). Each pair acts along its actual line of centres. Accept the finer result only if the two rules agree. Separation alone supplies no accuracy guarantee.
3. For the remaining pairs, integrate the continuous source field over the body of smaller radius with 14 and 24 volume samples. Tied radii use both directions. For equivalent choices in steps 1 and 3, require the two independent values to differ by at most twice the tolerance relative to their mean, then use that mean. This preserves symmetry under exchanging sources.

In the product rules the coefficient of **d** contains r⁻³. A normal final force can hide severe rounding of this coefficient in the subnormal range. Write each mass as fᵢ 2ᵉⁱ kg with ½ ≤ fᵢ < 1 and take k = floor(log₂(distance between centroids in metres)). Evaluate the rules with G fₐ fᵦ 2²ᵏ, then multiply all accumulated components by 2 raised to eₐ + eᵦ − 2k before comparing the rules. The common binary rescaling leaves the relative weights and moment arms unchanged.

The error indicator is the maximum of |ΔU| / |U|, |Δ**F**| / |**F**| and |Δ**τ**ᵢ| / (Rᵢ |**F**|) for each body. Use the initial finer estimate as scale for each integral. Self energy needs only the energy test. Torque uses an absolute allowance even when its true value vanishes. Vector lengths use scaled arithmetic to avoid squaring away a small residual. The threshold 10⁻⁴ is a numerical choice per integral over the stored shape. It constrains observed quadrature changes. It provides no rigorous bound on the error of either rule, especially for narrow features missed by both. Cancellation can amplify relative error in a sum. The two radial contributions have separate scales. Near-zero system balances need absolute checks.

[Adaptive integration](../@simulation/src/gravity-interaction/fn/IntegrateRegion.hpp) sums the positive, area- or volume-weighted indicators across the current partition. While above threshold, split the largest contributor by bisecting its longest edge. Both children have half the parent's weight. Keep the first edge at length-squared ties within 64 binary64 epsilons. The radius comparison uses the same relative allowance. This covers ordinary rounding in rotation, centring, subtraction and three-term dot products. The heap orders changes in steps of 2⁻²⁰ times the tolerance. Even at 512 leaves a largest unresolved change exceeds one such step by at least 2¹¹. This prevents rounding of symmetric ties from directing refinement. Acceptance always uses the unrounded changes.

A limit of 512 live regions per integral bounds work and memory. Each split replaces one region by two, hence at most 1,023 evaluations of both rules per integral. A remaining excess, unresolved field, conflicting estimates, or unrepresentable scale rejects the entire result with the pair indices. The caller must pass the error to [sample rejection](architecture.md#requests-and-publication). Extremely thin elements can trigger expensive wider arithmetic in the single-source solver. The method assumes representable positive normal scales. Quantization of the original corners, poorly conditioned geometry and power-of-two exponent limits remain numerical constraints.

## Independent checks

Run `mise run test-core --only gravityInteraction` and `.out/simulation/simulation-tests --only gravityInteraction --verbose`. The [translated-pair check](../@simulation/test/gravity-interaction/TranslatedPair.cpp) integrates the exact distribution of separations for two translated copies of a skew tetrahedron, without the field kernel or the production rules. The two masses are 20,000 and 50,000 kg. In metres the corners are (0,0,0), (1.5,0.25,−0.5), (−0.25,1,0.125), (0.5,−0.25,1). Use the same nominal [G](credits.md#physical-constants-and-blackbody-color) in each calculation.

For uniform independent barycentric vectors a and b let q = b − a. Its four entries sum to zero. Write q = t(v − u) with t the sum of positive entries, v and u nonnegative vectors of unit sum supported on the positive and negative slots respectively. For fixed q the possible a form tu + (1−t) times the unit simplex, of coordinate volume (1−t)³/6. Each original density is 6, so the density of q is 6(1−t)³. Conditional average arms relative to the centroids are t times the positions given by u and v in the centred tetrahedron. Forces depend only on q, so these mean arms give exact conditional torques.

Integrate the 14 sign partitions. The two free coordinates in u and v give the Jacobian t², over a triangle or a product of two intervals. For a triangle the linear interpolation of a segment towards the third corner adds a factor 1 minus the interpolation parameter. For self energy, radial integration including ½ gives 3∫₀¹ t(1−t)³ dt = 3/20. On each remaining unit interval use equal subintervals with two equal weights about the midpoint at distances width/√12, matching the variance and all moments through degree three.

The following are Euclidean errors against 24 subintervals per axis. The first column after displacement gives the change in reference force from 12 to 24. The test checks individual components, including both torques before summation. Its absolute moment scale uses a 1 m arm.

| Displacement (m) | Reference change (N) | Force (N) | First couple (N·m) | Second couple (N·m) | Mutual energy (J) | System moment (N·m) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (1, 0.875, 0.125) | 3.53×10⁻⁷ | 1.92×10⁻⁷ | 2.23×10⁻⁷ | 7.47×10⁻⁸ | 4.00×10⁻⁸ | 3.78×10⁻¹⁸ |
| (1.5, 0.25, −0.5) | 1.67×10⁻⁷ | 1.19×10⁻⁸ | 1.26×10⁻⁸ | 8.49×10⁻⁹ | 1.75×10⁻⁸ | 3.16×10⁻¹⁸ |
| (8, 7, 1) | 4.43×10⁻⁹ | 2.95×10⁻¹⁰ | 8.09×10⁻¹² | 7.36×10⁻¹² | 3.14×10⁻⁹ | 2.79×10⁻¹⁸ |

For the first displacement, increasing reference resolution from 32 to 64 changes force by 6.97×10⁻⁹ N. The estimated production error includes reference error. Omitting both intrinsic couples leaves 0.004659 N·m in this case. Opposite forces sum to zero directly. The roundoff checks allow 10⁻¹⁵ times the force scale in N and 10⁻¹³ times that scale with a 1 m arm in N·m for the reductions and cross products. Exchanging the source order, rotating an edge with transposed slots and rescaling both masses by 2⁻³⁰⁰, 2⁻²⁶³ and 2³⁰⁰ check the computation independently of the shape approximation.

For a uniform 1 m cube of 60,000 kg split into six tetrahedra, [Seidov and Skvirsky, equation 32](credits.md#gravity-of-pairs-of-finite-volumes), gives −0.226136147084 J. Integration gives −0.226135886707 J. Bisecting the skew tetrahedron along edge 1–2 changes the total energy by 6.25×10⁻⁸ J including the children's mutual interaction. These are Newtonian numerical checks. They supply no laboratory validation of the material representation.

[Range checks](../@simulation/test/gravity-interaction/GravityRangeTests.cpp) use two translated unit simplexes at distances of 2⁴¹ through 2⁴³ m. The displacement about the centroid separation has zero mean, so the first shape correction to Gm²/distance² is quadratic in the size ratio, below 10⁻²³ relative. The 10⁻¹² relative allowance covers rounding in up to 576 node pairs. At 2⁴² m and 1.1540759194961918×10⁻¹³⁶ kg each, the reference force is 4.595733604240948×10⁻³⁰⁸ N. The unscaled coefficient caused a 1.371% excess despite agreement between rules. With scaling the relative difference is 6.66×10⁻¹⁶ on macOS arm64.

### Sensitivity

Change only `integrationTolerance`, rebuild, and repeat the same fixtures. The 20,000 kg skew volume has a reference self energy of −0.032699526790 J at 24 divisions. For thresholds 10⁻³, 10⁻⁴, 10⁻⁵ and 10⁻⁶ the absolute errors are 3.34×10⁻⁶, 4.50×10⁻⁷, 6.36×10⁻⁸ and 9.60×10⁻⁹ J. The loosest misses the 10⁻⁴ relative self-energy target. The tightest exhausts the fixed budget on the partition check. Individual force components need not improve monotonically.

For corners (0,0,0), (1,0,0), (0,1,0), (0.2,0.3,h) in metres and a translated copy at −1.01h along Z, h = 0.01 m converges at the chosen tolerance and exceeds the budget at 10⁻⁵. At h = 0.001 m the production threshold rejects pair 0,1. These cases distinguish a legal narrow gap from a converged integral. No fixed physical gap separates success from rejection.

## Cost and reproducibility

One call visits n(n−1)/2 distinct pairs and n self terms on a single CPU thread. It retains O(n) output, centred geometry and compensated reductions, plus the bounded heap of one active integral. It never materializes a matrix of pairs. Split the work at the graph level only when the caller can preserve the same ordering of reductions. The routine carries no cache or mutable state across calls.

On an Apple M3 Max, macOS arm64, release, the timing control uses [ironSpheres](../@simulation/test/gravity-spheres/GravitySpheres.hpp) along X with refinement zero. Assemble a field for each half of the 40 points and a third field for the whole inventory. Time each `gravityMechanics` call separately with a monotonic clock. For the split measurement centre the bodies once, then time [bodyInteraction](../@simulation/src/gravity-interaction/fn/BodyInteraction.cpp) over the three disjoint sets below. Accumulate their energies, which reproduced the whole within 2.3×10⁻¹⁶ relative. Assembly and preparation lie outside the timers. The medians of nine interleaved runs after one warm-up per revision use separate timings, so the columns need not sum exactly.

| Revision | Negative sphere (ms) | Positive sphere (ms) | Both (ms) | 40 self terms (ms) | 380 pairs within spheres (ms) | 400 pairs across spheres (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `1af606ff` | 20.45 | 20.16 | 41.83 | 0.93 | 39.23 | 1.18 |
| `5d6e99b9` | 23.91 | 23.70 | 48.60 | 0.90 | 46.41 | 1.11 |

The additional near-field work keeps equivalent orientations consistent. In the first revision the quarter-turn changed total energy by 1.00×10⁻⁸ relative. With the slot and refinement rules above, both a quarter-turn about Z and the orthogonal matrix with rows (1,2,2), (2,1,−2), (−2,2,−1) divided by 3 preserve the total energy bit for bit at 20 and 80 points per sphere. Turn the original corners while keeping each mass and slot fixed. The maximum difference between rotated and recomputed per-volume force divided by its magnitude was 5.45×10⁻¹⁵. The corresponding couple difference divided by force magnitude times 500,000 m was at most 3.34×10⁻¹⁵. These measurements do not guarantee identical refinement for every rounded geometry.

A separate three-run median at `5d6e99b9` gave 209 ms and 1,310 ms for two iron spheres of 80 and 320 points each. With [sphereVolumes](../@simulation/test/gravity-spheres/SphereGeometry.hpp), radius 841,945.15 m and density 4,000 kg/m³, a 320-point solid took 519 ms and a 240-point shell 611 ms. The largest measured process peak resident size was 3.02 MB, including the test inventory, executable and allocator. Concurrent builds increased the 40-point median to 89.6 ms in a separate run. These figures describe static evaluation. They establish no frame-time or whole-planet budget.
