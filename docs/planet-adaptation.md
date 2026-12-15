# Spatial resolution of normal motion at contact

[PlanetDerivation](../@engine/src/planet-run/fn/PlanetDerivation.cpp) supplies
[motionAccuracy](../@simulation/src/motion-accuracy/fn/MotionAccuracy.cpp)
to S09e. At each interval start, including a retry, it reads the current
private material view. A single contact patch can be opening at one end and
closing at the other. Its mean normal speed can then be zero. The request
locates this loss of detail before integrating motion. Composition, shell
labels, seed, display and clock mode do not select a site.

## Error on one occupied patch

Unilateral contact constrains the gap at each point. With initial gap
`g` and relative normal displacement `uₙ` toward the other body, the remaining
gap `g − uₙ` in metres must stay nonnegative. At zero gap a closing velocity
needs a response, while an opening velocity permits separation. This uses
the geometric condition of [Sinou, Chiello and Charroyer (2019), §2.1,
Eq. (1) and Fig. 1a](https://doi.org/10.3390/lubricants7070059). Their
brake model supplies no friction, stiffness or impact parameters here.

[Inspect the actual S09d polygon](../@simulation/src/motion-accuracy-contact/fn/MixedContacts.cpp)
between owners A and B. Use the same [canonical corner velocities](../@simulation/src/planet-motion-mesh/fn/ConnectMotion.cpp)
as the drift. A joined triangle shares all three velocities and has zero
relative motion. For other faces, an index query and exact sidedness exclude
owners without an opposing coplanar triangle. The contact read determines
positive area, including the clipped area of a partial contact. Empty
space, isolated edges and individual vertices contribute no area.

For outward unit normal `n` from A, the unconstrained closing speed in m/s
is `w = (v_A − v_B) · n`. Uniform positive density and affine momentum
density give an affine velocity. A component mass gradient lies outside
this contract and rejects the attempt. The extrema of the affine normal
speed lie at vertices of the convex contact polygon. On any triangulation
using its vertices, the speed on each triangle is a weighted mean of
its vertex speeds with nonnegative weights summing to one. [Shewchuk (2002), §2.4, pp. 18–19, Eq. (5) and the
interpolation formula](https://people.eecs.berkeley.edu/~jrs/papers/elemj.pdf#page=22)

Define the two speeds in m/s and the dimensionless error by

```text
C = max(0, max w)       O = max(0, −min w)
δ = min(C, O)
e = δ / (C + O)         if δ > 0, otherwise 0
```

A nonnegative approximation must change the most negative value by at
least `O`. Adding `O` everywhere attains that maximum error. The corresponding
bound for a nonpositive approximation is `C`. Thus `δ` is the minimum
maximum error of representing the whole patch with either sign. No velocity
is changed by this estimate. In the mixed case `C + O` is the full relative
normal speed range. A common translation cancels and large tangential slip
cannot dilute the measure.

Interpolation at clipped vertices and projection onto twice the oriented
area vector use exact fractions of the represented inputs. The vector
length cancels in `e`. Round its upper bound outward to binary64 and
request a mandatory subdivision when it exceeds `motion::accuracy::maximumRelativeOpposingSpeed`
(0.001), independent of the [integration and balance limits](motion-precision.md#independent-limits).
The diagnostic converts `δ` back to m/s. An unrepresentable diagnostic
rejects the attempt. The tolerance allows loss of at most one
thousandth of the normal range in this classification. It is an assumed
numerical resolution policy. It gives no bound on pressure, gravity,
impulse, geometric error later in a substep or global integration error.
The contact solver still has to resolve approach and prevent penetration,
including first contact during the interval.

## Subdivision and publication

[One mandatory request](../@simulation/src/motion-accuracy-edge/fn/ContactRefinements.cpp)
selects the closed point at the S09e split. In the Euclidean metric,
[bisectMaterialVolume](../@world/src/material-bisection/fn/BisectMaterialVolume.cpp)
takes the longest eligible edge. The rounded binary64 midpoint must lie
exactly on its interior, possibly at a parameter other than ½. Exact
intersection with the closed point selects every incident owner, including
on an index boundary. Both contact owners and all other selected owners
must admit the same two endpoints and the same new vertex. Repeated
requests at that vertex retain the largest error. The read footprint
covers the inventory inspected.

An interior subdivision leaves the contact face intact. Incompatible
edge choices, absent support on either side or insufficient point capacity
therefore reject the attempt. Each selected parent adds one owner and
requests work for one restriction and two child checks. S09e accounts for
the actual selection, remap, retained storage and index. The planet limits
the total to four times the original inventory. Every repair re-evaluates
the remaining error at the same physical time. A split need not resolve
the sign change in one pass. Unmet mandatory accuracy, cancellation or an
exhausted budget leaves the previous sample available.

The [conservative remap](material-refinement.md) verifies support, component
masses, internal energy, linear and angular momentum, resolved kinetic
energy and the gravitational source. The first child keeps the parent's
slot. The second is appended in parent order. Both inherit the layer.
All incident tetrahedra use the same subdivision, so later shared node
motion preserves matching triangles even if the inserted vertex moves
off the original line. Distinct velocity traces can still separate.
[Restoration](planet-archive.md) must use the committed geometry, ordering
and affine fields. The current count already includes consumed capacity.

[PlanetBindings](../@engine/src/planet-run/fn/PlanetBindings.cpp) compares
S05 binding energy before and after the remap, prior to counting drift work.
The [allowance in J](../@engine/src/planet-run/fn/GravitationalRemapAllowance.hpp)
is `|E_before| (2 × 10⁻⁴ + 10⁻¹⁰ + 1024 ε)`, with binary64 epsilon `ε`.
This covers two S05 integration tolerances, the S09e bound on the source
and reduction rounding. If earlier substeps of the same sample already
have integrated work by owner, a new partition would leave that assignment
undefined. The graph rejects that entire sample. It publishes only a fully
covered interval with a consistent owner inventory.

## Reproduction and limits of the check

Run `mise run test-engine`. The [short S03 control](../@engine/test/motion-accuracy/CheckMotionAccuracy.cpp)
isolates the repair and mechanical field transfer. It prescribes no pressure
or gravity evolution. The [fixture](../@engine/test/motion-accuracy/ContactFixture.hpp)
has two pairs of tetrahedra. For each centre `a = −3, 3` m the shared
triangle has vertices `(a−1,0,0), (a+1,0,0), (a,1,0)` in metres and the
opposite vertices are `(a,0,±0.75)`. Each owner has 0.25 m³, 1000 kg
and 3 × 10⁹ J internal energy. The iron fractions at −3 m are 0.1 and
0.9. Both at +3 m are 0.3. The remaining mass is forsterite.

Only the lower owner at +3 m has a momentum density derivative,
`∂(ρ v_z)/∂x = 8000 kg/(m³ s)`. Integrated momentum is zero. At
4000 kg/m³ this gives `w = 2(x−3)` m/s for coordinates in metres, hence
`C = O = 2` m/s and `e = 0.5`. For a common layer label and ten available slots,
the earlier rule at `c6c27ce5` selected both supports within
`x ∈ [−3.075, −2.925]` m. With a six-owner limit the mechanical
request selects `(3,0,0)` m. Four owners become six and the
next evaluation needs no repair. One and two workers give identical
fields, time and revision 7 → 8 for one Deep Time interval from step
zero with `N = 1 441 551 168 000 000`.

Each half triangle has area ½ m² and mean speed ±2/3 m/s. After
`transferMotion` the two signed integrals must separately give ±1/3 m³/s.
Displacing the common vertex by 1/16 m along Z tilts the triangles while
preserving projected area `n_z dA` and both results. This is a prescribed
geometry test. Independently, the moving tetrahedron has cross section
`3(1−|s|)²/8` m² at `s = x−3` in metres. Integrating `s²` against it
gives mean square displacement 0.1 m². Thus the original motion carries
200 J kinetic energy and −200 kg·m²/s angular momentum about Y. The test
allows 10⁻¹⁴ m³/s and 10⁻¹¹ in the two integral units, about 135 and
225 binary64 epsilons of their respective scales for interpolation,
products and reductions. The dyadic parent totals are checked exactly.

- A third owner sharing the edge gives two mixed patches, one request and
  three parent splits. Perturbing the left endpoint at 2 m by one binary64
  increment gives an exact midpoint of `3 + 2⁻⁵²` m. Both sides select 3 m.
  The outward bound of `(1−3·2⁻⁵³)/(2−4·2⁻⁵³)` is the predecessor of 0.5.
- At derivative 2 × 10⁶ kg/(m³ s) and total Z momentum 499000 kg·m/s the
  extremes are −1 and 999 m/s. A decrease of 1 kg·m/s requires a split,
  equality and an increase of 1 kg·m/s pass.
- A 0.125 m gap, exposed half face, tangential motion or uniform approach
  produces no mixed patch. A boost, unrelated tangential slip and reversed
  owner order preserve the site. Incompatible splits and short work or
  point budgets fail. An offset of 1000 kg·m/s in the original fixture
  moves the zero to 2.5 m. With six slots, one private Day Time repair
  succeeds and the next fails, leaving the published sample unchanged.

## Cost of finding requests

Release xmake build, Apple M3 Max, macOS arm64, Apple Clang 21.0.0.
Form 100 pairs from the same fixture translated to `(3i,2j,0)` m for
`i,j = 0…9`. Give all 200 owners 300 kg iron and the same 8000 kg/(m³ s)
derivative. Use revision 7, coverage `[−2,−2,−2]…[30,21,2]` m, 2 m index
cells and 20000 references. On one thread time seven successive calls
to `motionAccuracy(201, {})` with area 1, root interval 7, physical start
0 s, duration 1 s and accuracy level zero. Exclude fixture assembly.
Each call returns no requests. Record median wall time including the first
call and process peak resident bytes from `/usr/bin/time -l`.

| Revision | Contact search | Median ms | Peak resident bytes |
| --- | --- | ---: | ---: |
| `3eb9211d` | Read S09d for every moving affine owner | 7.9610 | 2,899,968 |
| `87386ab3` | Exclude joined faces and impossible plane matches first | 0.2612 | 2,801,664 |

This measures the search on a conforming inventory. It excludes S04,
S05, remapping and the cost of a physical planet interval.
