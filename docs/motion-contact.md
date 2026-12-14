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
[Bolun Wang, Zachary Ferguson, Teseo Schneider, Xin Jiang, Marco Attene and Daniele Panozzo (2021), ACM Transactions on Graphics 40(5), article 188, Appendix C](https://continuous-collision-detection.github.io/tight_inclusion/CCD-benchmark-paper-350ppi.pdf#page=16).
The solver uses neither a minimum distance in metres nor a coplanarity tolerance.

Use the same cubic for a tetrahedron's determinant, requiring the original
nonzero sign even at both endpoints. A singular path or unresolved sign
after 53 bisections rejects the drift. The 53 levels cover one binary64
significand of normalized time. The pair search visits the earliest half first,
discards only intervals with a separating axis and rejects an unresolved
ordering within one representable spacing or beyond 128 bisections.
At a bracketed encounter the secant gives the feature location, exact for
relative translation. The lower time bounds an unrepresentable collision.
The contact impulse requires its own check of the actual impact geometry.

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
It has no pressure area. A gap yields no constraint. The interface has no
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
The interval's independent balances still apply.
