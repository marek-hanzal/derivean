# Moving tetrahedra and normal impact

`firstMotionContact` reads one disjoint S01 view and four proposed end positions per owner.
In planet XYZ metres each corner follows its chord
`x(s) = (1−s) x₀ + s x₁`, with dimensionless `s ∈ [0,1]` over this drift.
The caller computes those endpoints from the time integral of corner velocities.
A change of trajectory requires a fresh check. No result extrapolates the
acceleration, curvature or contact history between different drifts.

## Topology

The conforming solve identifies a shared node by an equal vertex on a shared
whole triangle with a continuous motion trace. An edge, a point, membership
of one component and proximity in the spatial index confer no such relation.
A split through an edge has to insert exactly the same vertex into every
incident tetrahedron. S01 accepts a rounded interior point if it lies exactly
on that edge, so its parameter can differ from ½. A hanging vertex against an
unsplit face would need the same affine interpolation *and* exact coplanarity
after rounding. The conforming split removes that constraint. The new vertex
then has its own motion shared by its incident owners. The geometric reader
still handles partial area contacts between independently moving surfaces.

## Continuous separation

For linear segments `a,b,d` the signed projected distance
`D = (a × b) · d` has units m³. Use a face's two edges or one edge from
each volume as `a,b`. Use all cross-volume vertex differences as `d`.
The two endpoints of a generating edge project identically. There are
eight face axes and 36 edge pairs. At each instant a nonzero axis separates
interiors when all distances have the same weak sign. A strict sign separates
the closed volumes. This is the convex separation test in
[Eberly, §4, Listing 2](https://www.geometrictools.com/Documentation/MethodOfSeparatingAxes.pdf#page=5)
applied with the instantaneous moving axes.

Writing `Dᵢⱼₖ = (aᵢ × bⱼ) · dₖ` for start or end indices 0 and 1 gives
three times the cubic Bernstein ordinates

```
3D₀₀₀, D₁₀₀ + D₀₁₀ + D₀₀₁, D₀₁₁ + D₁₀₁ + D₁₁₀, 3D₁₁₁.
```

All four basis functions are positive inside the interval. The S01 sign
predicate on all eight products can certify a separation outright. Otherwise
use exact scaled integers from the binary64 inputs and bisect the ordinates
at ½ by de Casteljau, clearing the common denominator eight.
[Min Tang, Ruofeng Tong, Zhendong Wang and Dinesh Manocha (2014), ACM Transactions on Graphics 33(6), article 186, §3.4, Eq. 11 and supplementary coplanarity proof](https://wangzhendong619.github.io/papers/BSC.pdf#page=3)
give the moving face polynomial. The triple product expansion also covers
edge axes. Midpoint subdivision avoids the inflection formula issue in
[Wang et al. (2021)](credits.md#moving-contact),
[Appendix C](https://continuous-collision-detection.github.io/tight_inclusion/CCD-benchmark-paper-350ppi.pdf#page=16).
The solver uses neither a minimum distance in metres nor a coplanarity tolerance.

Use the same cubic for a tetrahedron's determinant, requiring the original
nonzero sign even at both endpoints. A singular path or unresolved sign
after 53 bisections rejects the drift. The 53 levels cover one binary64
significand of normalized time. The pair search visits the earliest half first,
discards only intervals with a separating axis and rejects an unresolved
ordering within one representable spacing. See [early crossings](motion-boost.md).
[Competing roots](motion-crossing.md) determine the support within that spacing.
For an unrepresentable sample the sweep returns the lower fraction as its time bound.
If both adjacent binary64 times are separated, a rational grazing instant
may still exist between them. Accept that instant only when the two feature
locations coincide, no axis strictly separates at the instant and an axis
certifies strict separation on the preceding open interval. Restrict its
cubic to the prefix ending at the candidate by de Casteljau. For sign
changes try the rational secant. A repeated root need not change sign.
Eliminating powers between `a t³ + b t² + c t + d` and its derivative
gives the candidate `(9ad−bc)/(2(b²−3ac))`, also valid for a quadratic.
For a triple root try `−b/(3a)`. Require an exact zero at the candidate.
An unresolved bracket fails the trial.

A persistent edge or vertex can close into a face at the very end. For
initially touching trajectories with weak separation throughout, inspect
the first nonzero term of each cubic at `1+h` for positive infinitesimal
`h`. Its sign is that of the last nonzero ordinate multiplied by `(−1)ᵏ`
for distance `k` from the last ordinate. Loss of every separating axis
there requires a closing constraint at 1. This computes a one-sided sign
at the endpoint without advancing the simulation beyond it.

### Whole mesh certificate

The normal of a moving triangle can rotate. Checking only endpoint
determinants, or even preserving the orientation of every tetrahedron
throughout, cannot exclude self-intersection.
[Yaron Lipman (2014), SIAM Journal on Imaging Sciences, Proposition 1, Figure 1 and Theorem 4](https://doi.org/10.1137/130939754)
relates oriented boundary degree to preimage multiplicity. The following
sufficient condition uses that counting argument on this partition.

1. Validate all volume orientations. For one component require every copy
   of a corner to have identical start and end coordinates. Cancel pairs of
   identical faces. The initial interiors are disjoint, so the two induced
   orientations are opposite and stay opposite under the common motion.
2. Join the initial and final bounding box centres by a straight segment.
   For every unpaired face prove that this witness stays strictly on its
   inward side throughout the drift. Replace the opposite corner by the
   witness and check the same cubic sign, including at the start.
3. The number of covering interiors at a generic position equals the signed
   outward crossings along a ray to infinity. This follows by adding the
   indicator of each positive tetrahedron along the ray. Paired faces cancel.
   The degree near the witness stays constant since no boundary triangle
   crosses it. At the start the degree is at most one by S01. At any later
   instant a generic ray from the witness can only exit through unpaired faces
   because of the strict inward-side condition. Its multiplicity can therefore
   only decrease. Positive-volume overlap would contain an open set with
   multiplicity at least two, a contradiction.

This proof makes no assumption that the moving planet is convex or spherical.
The witness has no force or motion role. When certification fails, sort the
swept closed boxes by their lower X bound and check overlapping candidates,
including pairs with the same component index. The endpoint still goes through
S01 inventory and index validation before S03 can commit it.

## Contact response

At impact, read the exact common polygon and centroid using the
[S09i material contact](spatial-interaction.md) of the validated view.
A zero-area encounter can constrain penetration through a point or edge.
It has no pressure area. A gap alone supplies no impulse. The interface has no
friction, tension or retained bonds. At a contact position `r` with unit
normal `n` from the first side, let `J` have entries `−Nᵢ(r)n` on the
first side and `+Nᵢ(r)n` on the second, where `Nᵢ` are the dimensionless
tetrahedral barycentric weights. Compute the weights before rounding the
contact position, using signed volume ratios. Then `u = Jv` is the normal
opening speed in m/s. Only `u < 0` activates an impulse.

Use the mechanical consistent mass matrix `M` in kg. Solve `z=M⁻¹Jᵀ` with
the same node constraints and inertia as the force step. At fixed geometry
a normal impulse `p` in N·s changes kinetic energy by
`p u + p² Jz / 2` in joules. The nonzero reversible solution is
`p = −2u/(Jz)` and `v⁺ = v + p z`. It reverses the normal velocity.
Each side's weights sum to one and reproduce the same position, giving
opposite linear impulses and cancelling angular impulses about any origin.
Each owner's receipt records its actual integrated change in momentum.
The instantaneous event has no gravitational work or volume work.

This uses the conservative impact conditions of
[R. C. Fetecau, J. E. Marsden, M. Ortiz and M. West (2003), SIAM Journal on Applied Dynamical Systems 2(3), p. 386, Eqs. 1a–b](https://www.cds.caltech.edu/~marsden/bib/2003/10-FeMaOrWe2003/FeMaOrWe2003.pdf#page=6).
An elastic frictionless impulse is an idealization of an unresolved encounter.
There is no independent measurement of restitution for the simulated mixture.
The approximation omits shock heating, plasticity and finite contact duration.
It makes no prediction of those effects.

Try the centroid first. For affine velocities the opening speed is affine
on the polygon, so a nonnegative value at every extreme point proves
nonpenetration to first order. Recheck all constraints after each reflection.
The deterministic order picks one continuation in a nonsmooth impact.
Reject if still unresolved after 64 passes. Each reflection checks kinetic
change with the P1 mass form before another can cancel it. The roundoff
allowance is 4096 binary64 epsilons times the sum of absolute product bounds
in the polarized quadratic form. This allows eight times the mass solve's
512-epsilon row residual for the two traces, velocity update and reduction.
The interval's independent balances still apply. See also
[simultaneous events and resting reactions](motion-contact-reaction.md).

### Impact at the resolution of the input positions

Positive impact times normally require a cut and a fresh drift. Recomputing
the forces for a shorter interval changes its endpoint. Even adjacent
binary64 durations can give a gap on one side and penetration on the other.
For a collision already at spatial resolution, use its material sites on
the current geometry. This approximation moves the impulse within that
resolution. No corner is snapped and no pressure patch is added.

1. Recompute the swept pair from the complete predictor. Require the same
   impact fraction, normal and position. A stationary or opening gap fails
   this check irrespective of its width.
2. At the rational sample interpolate each corner exactly. Use each
   side's actual support to obtain the barycentric weights. Transport the
   weights back to the initial positions to get material sites `a,b`. Keep
   the residual vector between the two supports at that sample.
3. For each site set `w(a) = Σⱼ |nⱼ| ulp(aⱼ)` in metres. Use the spacing
   above the absolute rounded coordinate, or the inward spacing at the
   largest finite value. Rounding to nearest on each side contributes
   half a spacing to the projected position. Require `|(b−a)·n|`,
   `‖(b−a)×n‖` and the support residual norm each to be at most
   `(w(a)+w(b))/2`. Compare as rationals at the centroid and every
   extreme point. Otherwise require a shorter drift.

A common velocity preserves the relative lever arm in exact arithmetic.
The independent tangential bound limits an impulse `p` to at
most `|p| (w(a)+w(b))/2` angular impulse error in kg·m²/s from this
placement. Independent energy, momentum and angular momentum checks still
apply. This criterion supplies neither a distance for adhesion nor a
time tolerance. Any failure leaves the prior state unchanged.

## Reproduction and limits

The following focused checks used the release CPU libraries on macOS arm64.
Times are local measurements. The two kinematic checks isolate collision
geometry from force integration.

* For translation, independently intersect the time intervals of overlap
  of the two projected segments on every fixed axis. Draw 5,000 pairs
  with `std::mt19937(474)`. For each coordinate use the next output modulo
  `2r+1` minus `r`. Draw four vertices per owner with `r=5`, adding
  `(16,0,0)` m to owner two. Skip a pair with a zero volume. Add a common
  displacement with `r=8` and a relative displacement with `r=14` plus
  `(−32,0,0)` m on owner two. All 4,869 regular pairs agreed, including
  2,272 contacts and 14 isolated grazes. Every sampled support residual
  was exactly zero. The time bound differed by at most one binary64
  epsilon in normalized time, allowing for the lower bracket and rounding
  the independent quotient. The first non-dyadic graze was at `2/5`.
* Tilt the triangle with XY vertices (−2,−2), (6,−2), (−2,6) m from
  Z = 0 to `Z = −9 X`, keeping its opposite vertex at (0,0,−1) m.
  Move the other owner's lowest corner along `(s,0,1−6s)` m. Give its
  remaining corners fixed offsets (1,0,2), (0,1,2), (0,0,3) m.
  The vertical gap `(1−3s)²` vanishes only at ⅓. Increasing the initial
  height by one spacing gave no contact. Decreasing it by one spacing
  with the same final height gave an earlier crossing. Starting at 2 m
  instead, with a 9 m drop, gave the first of the two roots ⅓ and ⅔.
  Doubling the triangle's final Y coordinates multiplies the determinant
  by `1+s`. This cubic gave the same results in all four cases.
* Build four equal shells with `buildHydrostaticGeometry`, each of volume
  2×10²⁰ m³, component 1 mass 10²⁴ kg and energy 10³⁰ J, angular refinement
  1 and margin 10⁵ m. For each vertex in metres propose
  `x₁ = x₀ (1.00001 + 10⁻⁶ sin(10⁻⁵ x + 10⁻⁵ y)) + (0.01,0.03,−0.05)`,
  where `x,y` are initial coordinates and the sine argument is in radians.
  Time five calls to `firstMotionContact` for these 800 owners in one
  component. The pair search alone and the whole mesh certificate both
  returned no contact. Median time fell from 5.763 s to 0.292 ms.
  Whole-process maximum resident memory including the harness was
  5,521,408 and 5,488,640 bytes respectively. Non-star-shaped boundaries
  can still require the full pair search.
* At a whole triangular face let the two isolated owners each have
  mass 750 kg, with uniform normal velocities +2 and −2 m/s.
  The inverse of a single element's consistent mass is
  `(20/m)(I−11ᵀ/5)`. For the centroid weights `(⅓,⅓,⅓,0)` the combined
  inverse effective mass is `16/(3m)`, predicting 1,125 N·s. The result
  was 1,125.0000000000005 N·s, with 3,000 J of kinetic energy before
  and after. Reversing the initial velocities gave zero impulse.
* Use a unit right triangle at Z = 1 m and its copy one binary64 spacing
  above. Put the opposite vertices on the Z axis at 0 and 2 m. At 1 kg
  and 1 J per tetrahedron and vertical velocities +2 and −2 m/s, a free
  drift reaches contact after 2⁻⁵⁴ s. With `recoverReferenceGas` and
  `advanceMotion` for 1/8192 s the gap at the first corner reopened to
  0.000488082365617593 m. Adding ±4 m/s to both changed the measured gap
  by at most 1.12×10⁻¹⁶ m from the unboosted case. The largest absolute
  energy residual was 6.52×10⁻¹⁶ J or less. Static and receding predictors
  across one spacing at both 1 and 6,371,000.5 m gave no event.
* For the S01 `separatedLayers()` fixture move each layer toward the
  other by `(0.5−1/1024)/2` m. Reverse the initial velocities, exchange
  the two component masses on the upper side and divide each energy by
  1,024. Advance the reference gas by 1/8192, 1/4096 and 1/8192 s.
  For each opposing pair take the largest positive projected gap over
  the unit separation axes, then the minimum over the 36 pairs. This
  lower bound on distance was 0.487315, 0.130339 and 0.256751 mm.
  Intersect the actual tetrahedra with the vertical line through
  X = Y = 0.5 m to measure local reopening from 0.145684 to 0.288270 mm.
  Global extrema of Z can occur at different horizontal positions and
  give overlapping projections even when all pairs are strictly separated.
