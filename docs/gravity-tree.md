# Mutual gravity between groups of material volumes

The automatic [mechanical integral](gravity.md#mechanical-results) keeps the
[direct calculation](gravity-interaction.md) through 64 volumes, for self energy
and whenever a spatial pair cannot meet the error bound below. A binary
[dual tree walk](credits.md#mutual-gravity-of-spatial-groups) opens an unprepared
internal node first, otherwise the larger available sphere. Ties favor the left node.
A self visit descends into the two self visits and one cross visit. Each
unordered pair occurs exactly once. The point query is unchanged.

The [internal solver](../@simulation/src/gravity-tree/fn/IntegrateGravityTree.hpp)
exposes Direct for the all-pairs baseline. Automatic uses one
[near geometry table](gravity-near.md) per tree walk. It never shares
a result across inventories. `directPairs` counts unaggregated distinct
pairs, including `reusedInteractions`. Add `representedPairs` to get
N(N−1)/2. Each `mutualInteractions` increment represents one accepted
node pair, covering the product of their member counts. Count self
energy separately. A failure propagates through the original solver
result and no partial field is published.

The [partition](../@simulation/src/gravity-tree/fn/Traversal.cpp) uses
the midpoint of each tetrahedron's longest edge as a key. This keeps
many volumes sharing a diagonal together. Split along the widest axis
at a median, retaining equal keys on one side if each part has more
than one quarter of the members. Otherwise split ties in S01 order.
Use at most eight members per leaf. Neither this key nor the partition
sets a mass position. Compute moments from all members of each node
and apply accumulated fields directly to those members. This costs
O(N log N) member projections and O(N) space at fixed degree. Per
accepted node pair the two convolutions cost O(p⁴), independent of
population. Well-spaced, compact volumes allow many-to-many visits.
Long tetrahedra meeting at a common center can still require quadratic
work. No tree, moment or transfer is retained for the next call.

## Finite moments

Let A and B have mass centers separated by **D** from A to B. For local
positions **x**, **y** the mutual energy is the integral of
−G / |**D** − **x** + **y**| against both mass elements. In
[Dehnen's equations 46–48](credits.md#mutual-gravity-of-spatial-groups)
truncate by total degree p = 14. The regular harmonic of degree n and mode m
is the coefficient of tᵐ in P(**x**)ⁿ/n!, where
P(**x**) = z + (x+iy)t/2 − (x−iy)/(2t). By the
[simplex moment identity](gravity-interaction.md#quadrature-and-rejection),
its integral over a tetrahedron of mass M is the same coefficient in
6M/(n+3)! times the complete homogeneous polynomial of degree n in the
four corner projections. The convolution sums these exact volume moments
against conjugate irregular harmonics of **D**, with sign (−1)ᵏ for
degree k of B. Project both local fields onto every original volume. The
half sum of the two projections gives the energy in joules.

For a translation derivative along **v**, multiply the previous regular row by P(**v**).
For infinitesimal rotations of a regular row U about the three axes,
let L = (n−m+1)Uₘ₋₁ and H = (n+m+1)Uₘ₊₁, with absent modes zero.
Substituting the changes **e** × **x** in P and collecting powers of
t gives −i(L+H)/2, (L−H)/2 and imUₘ. These are derivatives of the
integrated rows too, by linearity.

Translation and rotation derivatives give force in N and moment in N·m.
The latter uses the node origin, then removes the centroid arm to give
the intrinsic couple. The expansion centers also move. Their derivative
cancels the offset derivative order by order except at total degree p.
Differentiate that shell in **D** and apply the opposite forces to A and B
in proportion to member masses. This is a uniform acceleration in each
node, as in [Marcello, equations 15–17](credits.md#gravity-of-pairs-of-finite-volumes).
Specifically write Kₙ for the degree n kernel in **u** = **x** − **y**.
Differentiating the series for 1/|**D** − **u**| gives
∇ᴅKₙ = −∇ᵤKₙ₊₁. Thus the fixed-center force includes ∇ᵤK₁ through
∇ᵤKₚ. The two center derivatives supply the mass average of ∇ᵤKₚ₊₁
with opposite signs. The [shell contraction](../@simulation/src/gravity-tree/fn/MutualField.cpp)
sums all products of moment rows of total degree p for that term.
The truncated scalar is invariant under common translation and rotation
at each degree. Thus its derivatives conserve total force and total moment
including all intrinsic couples, without balancing the final sum.

## Admissibility

Require q = (Rₐ + Rᵦ)/D < 1 where D = |**D**| and each radius encloses
all corners. For every member pair bound E[(|**x**|+|**y**|)ᵖ] by H,
the binomial sum of the two nodes' largest single-member mean powers.
The [46-site rule](credits.md#gravity-of-one-uniform-tetrahedron) integrates
even powers through eight. Extend with the squared radius of that member
about the node center per two orders. Cauchy–Schwarz bounds odd powers by
the geometric mean of neighboring even powers.

For a direct proof of the force bound, take **e** uniform on the
unit circle perpendicular to **D** and let
w(**v**) = (**D**/D + i**e**) · **v**. The circular average of
1/(1−w(**u**/D)) equals D/|**D**−**u**|. Indeed, put a = 1 minus
the parallel component of **u**/D and b = the transverse length.
The imaginary part cancels. Integrating a/(a²+b² cos²φ) on a quadrant
by substituting tan φ gives the mean 1/√(a²+b²). Expand the geometric
series since |w(**v**)| ≤ |**v**|. Differentiating the term of degree
n+1 along any unit direction brings down n+1 and a factor of norm at
most one.

In units Gmₐmᵦ/D² the force term of degree n is bounded by (n+1)
times (|**x**−**y**|/D)ⁿ. Sum from p and allow one more degree-p term
for the center derivative. The inward force is at least 1/(1+q)² in
these units. At offset length s ≤ q the inward component is
(1+s c)/(1+2s c+s²)³ᐟ² with c the cosine relative to **D** of the
offset added to **D**. Its derivative in c has sign s²−2−s c ≤ 0,
so its minimum is at c = 1. Require

    (1+q)² [(1+p(1−q))/(1−q)² + p+1] H/Dᵖ < 10⁻⁴.

The center derivative acts uniformly, so its contribution to any
member's force scales with that member's mass. H covers every source
and receiver combination, hence also the mass average. For a member
against a node, sum the above error bounds and use the same lower
bound on the sum of inward projections. The intrinsic torque error
has at most one extra member radius from its lever. The energy tail
relative to the mutual binding is at most (1+q)q H/((1−q)Dᵖ), below
the same limit. Cancellation can magnify relative
errors of total force and of near-zero couples. This is a truncation bound
in exact arithmetic. Neither input quantization nor rounding is included.

## Numerical domain

All expansions use SI units with the [existing nominal G](gravity.md#point-query).
The same weak-field, isolated, static model applies. The tree introduces
no measured constants. Its cutoffs control numerical work only.

- The center is a member centroid plus a compensated mass-weighted
  offset. Keep the two terms separate when differencing centers and
  computing all local arms. A common shift of 2⁴⁴ m along each axis in
  the dyadic 3.125 m control changed force by 3.43 × 10⁻¹¹ N when the
  absolute center was rounded. Keeping the offset separate preserved
  all tested components and the energy exactly.
- Open a node if a mass is outside [2⁻¹⁰⁰, 2¹⁰⁰] kg, a member radius
  is outside [2⁻³², 2³²] m or a centroid is farther than 2³² m from
  its anchor. Require positive separation at most 2³⁴ m for a mutual
  expansion. Then local radii are below 2³⁴ m, so neighboring powers
  in the degree-13 radial bound have product below 2⁸⁸⁴ in SI units.
  The reciprocal kernel uses at most 16 inverse distance factors,
  with the disjoint spheres keeping D above 2⁻³² m. These margins
  leave exponent space for factorials, masses and reductions. Tiny
  individual components can still lose relative accuracy.
- Open if the orbital arm exceeds 2²² member radii. Subtracting the
  orbital moment amplifies rounding by this ratio. Budgeting 4,096
  binary64 epsilons for the 225-mode projection gives about 3.82 ×
  10⁻⁶ at this cutoff, below one sixteenth of the integration criterion.
  This is a conditioning estimate. In the mixed-scale regression the
  1 μm wedge centered at (1,1,1) m against megametre volumes previously
  returned 1.55 × 10⁻⁴ in units of force times radius. Its true tidal
  couple is tiny. Across a member of radius r the acceleration from mass
  M at minimum gap h changes by at most 2GMr/h³ from its center value
  by differentiating the inverse square field. The constant part exerts
  no intrinsic torque. Here r < 10⁻⁶ m and h > 2 × 10⁶ m.
- Openings, leaf capacity and the small-system crossover can change
  arithmetic between nearby inputs. Differentiation assumes fixed
  membership and admissibility. The method gives an instantaneous
  energy and consistent forces within each fixed expansion. It makes
  no guarantee of long-term energy conservation across a changing
  partition or a future time integrator.

## Verification

Run the `gravityTree` CPU suite in the integrated test target.
[Three wedges](../@simulation/test/gravity-tree/MutualChecks.cpp) use
100,000, 200,000 and 300,000 kg. The first two interact as a group
with the third. The third placement at 3 m opens and 3.1 m accepts.
Independently integrate each cross pair with the
[second Fejér rule](credits.md#independent-volume-integration), using
the face Jacobian 2s and radial density 3t². Direct mass-site lever
arms give both intrinsic couples. The following absolute differences
are maxima over the three volumes for vector norms.

| Comparison at 3.1 m | Energy (J) | Force (N) | Intrinsic moment (N·m) |
| --- | ---: | ---: | ---: |
| Reference order 10 to 12 | 7.49 × 10⁻¹² | 5.94 × 10⁻¹¹ | 1.51 × 10⁻¹⁰ |
| Degree 14 vs order 12 | 1.48 × 10⁻⁹ | 1.77 × 10⁻⁸ | 9.62 × 10⁻⁹ |

The reference regression limit 5 × 10⁻¹⁰ in each column allows three
times the largest observed refinement change. The expansion test uses
3 × 10⁻⁸, rounding up the observed errors at this geometry. The actual
net force and moment norms were 1.58 × 10⁻¹⁵ N and 8.02 × 10⁻¹⁶ N·m.
The 10⁻¹⁴ N and 10⁻¹³ N·m limits allow projection and cancellation
roundoff at order 1 N and several metres. Removing intrinsic couples
invalidates the moment balance.

For a separate work check move the first wedge along Y or turn it about
its centroid Z axis. For displacement h = 2⁻¹⁰ m or angle h = 2⁻¹⁰ rad,
let Δ(h) = U(h) − U(−h). Then [Δ(2h) − 8Δ(h)]/(12h) estimates the
negative derivative with the cubic term canceled. It gives 0.0704088246135 N
and 0.00283442468431 N·m. The differences from production were below
8 × 10⁻¹³ in the respective units. Allow 5 × 10⁻¹¹ for the fourth-order
difference and for rounding when differencing roughly 2 J.

[The end-to-end control](../@simulation/test/gravity-tree/GravityTreeTests.cpp)
uses twelve 1 m cells on a 4 m pitch, each filled by six tetrahedra.
It checks exact replay, retained inventory, pair coverage, reuse,
small-system fallback and rejection on underflow. The 10⁻¹⁰ absolute
checks on forces, couples and energy allow the observed 2.95 × 10⁻¹² N,
8.10 × 10⁻¹² N·m and 1.66 × 10⁻¹¹ J differences from Direct.

## Cost on filled bodies

Use the [paired release measurements](gravity-scaling.md#paired-release-reference)
for the integrated solver at `4a7a4be24e95ca81b782b76d116874f5854f993c`.
The reference reports elapsed and process CPU times from the same
`compare` invocation, with one validated S01 field for both methods.
It also records the pair counts, process peak and errors against Direct.
The deformed run exercises the tree with zero translated-pair hits.
The accompanying [near-field control](gravity-scaling.md#cost-of-repeated-local-geometry)
measures the cost of reuse separately.

### Earlier tree controls

After the mixed-scale check at `e22a608c`, a separate single-threaded
release driver on macOS arm64 (Apple M3 Max) used the
[cube inventory](../@simulation/test/gravity-scaling/ScalingBody.hpp)
at its original nonuniform density. It called `assembleMaterialFields`
at revision 0 and `assembleGravityField` once. For 384 and 1,296 volumes
it alternated Automatic and Direct in three fresh processes per method.
Only `integrateGravityTree` was timed with a monotonic clock.
The independent elapsed medians below have no paired CPU timing.
Peak bytes are maxima from `/usr/bin/time -lp`, including inputs and executable.
These separate peaks describe individual methods. The shared reference
measures the process holding both results.

| Volumes | Direct seconds | Automatic seconds | Direct bytes | Automatic bytes |
| ---: | ---: | ---: | ---: | ---: |
| 384 | 1.0152 | 0.1299 | 2,588,672 | 4,161,536 |
| 1,296 | 5.5419 | 0.6964 | 3,244,032 | 7,143,424 |

The same driver also measured **per-member** relative errors on the
1,296-volume cube. Divide each force difference by that member's Direct
force magnitude and its intrinsic couple difference by that magnitude
times cell width, then take maxima. The shared reference instead uses
one peak force across the body. These normalizations differ when a
member feels a small resultant.

| Input at e22a608c | Max force difference | Max scaled couple difference | Relative total energy difference |
| --- | ---: | ---: | ---: |
| Original | 2.13 × 10⁻⁸ | 1.10 × 10⁻⁷ | 1.39 × 10⁻¹⁰ |
| Oblique | 2.10 × 10⁻⁸ | 1.10 × 10⁻⁷ | 1.39 × 10⁻¹⁰ |
| Last mass × 1.2 | 2.10 × 10⁻⁸ | 1.10 × 10⁻⁷ | 1.37 × 10⁻¹⁰ |

The oblique control uses the [same rotation](gravity-scaling.md#geometry-and-changes)
with masses and corner slots fixed. The prescribed mass increase kept
all shapes and required a new field. It reduced the represented count
from 588,528 to 588,348. The scaling study's local exchange conserves
mass and has its own [response check](gravity-scaling.md#changes-on-the-same-inventory).
