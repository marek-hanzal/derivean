# Contact time near the start of a drift

For two [moving tetrahedra](motion-contact.md#continuous-separation), a change of
inertial frame adds the same displacement and the same velocity times time to
every corner. These terms cancel from every edge and cross-owner offset before
taking the scalar triple product. The separating axes and their cubic signs are
therefore invariant for exact input paths. Rounding the displaced endpoints to
binary64 can perturb them independently. A small positive root must still be
searched at the precision of its own exponent.

[The separating axis test](credits.md#geometry-and-numerical-methods) uses
Eberly §4, Listing 2 at each instant. [Tang et al.](credits.md#moving-contact)
§§3.3–3.4, Eqs. 6–11 give the moving face determinant in m³ on a
dimensionless unit interval. The same trilinear expansion applies to moving
edge pairs. The exact midpoint subdivision avoids the inflection formula
and rounding problems illustrated by Wang et al., Appendix C. These are
geometric predicates for linear trajectories. They supply neither a
restitution law nor a physical duration.

## Search and certificates

[Search](../@world/src/moving-contact/fn/SweptContact.cpp) visits earlier
halves first. Store a later half only if the midpoint is still separated.
If the closed volumes have already met there, their first contact cannot be
later. For surfaces already touching throughout the start of the drift,
the analogous condition is intersection of interiors. The search for those
surfaces uses weak separation, preserving existing common edges and vertices.

Dyadic endpoints starting at 0 and 1 admit an exact midpoint until the two
endpoints are adjacent binary64 numbers. The exponent can consume far more
subdivisions than the significand. With precision 53 and minimum normal
exponent −1022, the finest spacing is 2⁻¹⁰⁷⁴
([IEEE 754-2019](credits.md#geometry-and-numerical-methods), §3.3 and
Table 3.5). Thus 1,074 bisections bound a path. Pending intervals use heap
storage. A positive root strictly below this spacing has no positive lower
bound in binary64. Reject the trial in that case, since a zero time would
request a constraint on the initial geometry.

A double root between adjacent times can preserve weak separation. Check
the rational candidate strictly inside the bracket and require exact zero.
Restrict all cubics of a separating axis to the prefix. For the suffix,
reverse their ordinates and restrict to the complementary fraction. The
Bernstein basis is strictly positive in each open piece. Consistent weak
signs and at least one nonzero ordinate on each piece, together with a
nonzero separating axis at the split, certify disjoint interiors. Continue
the search for later crossings. A formerly disjoint pair still reports a
certified isolated graze. An unresolved ordering rejects the trial.

## Independent geometry checks

The `simulation-motion-reference` executable runs the layer checks first.
[BoostContact.cpp](../@simulation/test/motion-reference-layers/BoostContact.cpp)
checks the following time and location controls before integrating motion.

* Opposing unit right triangles start at Z = 0 and Z = h metres. Keep the
  lower one fixed and move the upper one to −1 m. The exact first fraction
  is h/(1+h). For h = 2⁻⁷⁵, 2⁻⁷⁶ and 2⁻¹⁰⁷³ m the lower bound is the
  predecessor of h, since h²/(1+h) is strictly less than that spacing.
  Require the exact rational fraction and zero spatial residual. The
  2⁻¹⁰⁷⁴ m case must reject.
* Both owners retain the origin. A moving face through (4,0,−20s) and
  (0,1+s,0) m has height −5sx. The other owner's mobile vertex at
  (5s,¼,4−20s) m has vertical gap (5s−2)² m. Its signed triple product
  is 4(1+s)(5s−2)² m³. At s = 2/5 the vertex lies inside the face and
  immediately recedes. Increasing the initial height by one spacing
  leaves only the shared vertex. Decreasing it by one spacing adds
  −2⁻⁵¹(1−s) m to the gap. Check opposite signs of this independent
  quadratic at the returned lower fraction and its successor. Both
  component assignments give the same result. Finally give another vertex
  a gap 1.5−2s m. The search must pass the harmless graze and report the
  newly closing edge at ¾, with midpoint (1/16, 1/2, −15/64) m.

On `73be47d6` the first failing gap in descending order was 2⁻⁷⁶ m.
The unperturbed shared-vertex case also rejected the drift. Both controls
now pass. A separate frame check applied all 48 signed permutations of XYZ
before adding (2,2,−2) + s(128,−96,64) m to every path. With or without
the crossing at ¾, for both owner orders and both component assignments,
all 384 cases returned the expected event or its absence. The event
fraction and transformed midpoint matched exactly.

For 21 consecutive searches at each height in a single release process,
median times at 2⁻¹⁰ and 2⁻⁷⁵ m changed from 1.917 and 4.484 ms to 1.792
and 3.601 ms. At 2⁻⁷⁶ and 2⁻⁸⁷ m the earlier searches rejected after
3.861 and 4.045 ms. The resolved searches took 4.203 and 4.786 ms.
Peak resident memory for this four-height process changed from 9,027,584
to 3,522,560 bytes. These local timings exclude physics and broad phase.

## Which normal a point impact can use

A vertex opposite a vertex may admit several supporting normals. A tiny
tangential difference in the two input corners can select just one of the
adjacent faces. On a subsequent rebound the different tangential impulse
can affect which end of a closing edge appears first.

The [corner query](../@world/src/moving-contact/fn/CornerContactCandidate.cpp)
takes an already witnessed moving point hit. Keep its exact sample fraction,
interpolate the eight corners at that fraction and find each corner nearest
to its owner's contact site. Require at least one of these corners to be
an actual site or prove incidence with two crossing edges. For the latter
case use the edge e from each corner and the site's displacement r from
that corner. Test r × e = 0 and 0 < r·e < e·e on both sides. Require the
two edges to be nonparallel. These tests are exact, including the two
sites on their respective planes when they differ by a secant residual.
For corners a and b, require each site displacement to be no greater than
‖b−a‖. Return the full vector b−a as the residual.

For the two corners let D = Δa − Δb in metres, using their exact
displacements over the full drift. Choose the largest absolute component
of D, breaking ties in X, Y, Z order. Start with the first owner if that
component is positive and the second otherwise. Enumerate its faces,
then the opposite faces, then edge pairs in the same owner order.
Exchanging the owners negates D and preserves the physical axis order.

Orient each candidate axis n so that n·D > 0. This is strict approach
since the derivative of (b−a)·n with respect to the drift fraction at
fixed n is −D·n. Discard any axis with n·D = 0. At the sample fraction
test (x−a)·n ≤ 0 for every first corner x and (y−b)·n ≥ 0 for every
second corner y. These exact inequalities prove that n supports both
tetrahedra at their respective tips. Use the first such axis. Selection
takes place after the collision search and cannot advance the impact.

[Fetecau et al.](credits.md#moving-contact), p. 386, Eqs. 1a–b require
a normal impulse and energy conservation. Their law does not select a
unique normal at a nonsmooth feature. Axis order is a numerical
convention. Rotating the geometry, perturbing tied components of D or
changing the local corner order can affect this convention.

This candidate alone never authorizes an impulse. The original contact
must be accepted first. Check the candidate's approach, gap, lever arm
and residual independently in [the impulse solver](motion-contact.md).
In particular, the norm of the retained vector bounds both site changes
and must fit within the projected spatial resolution. No input coordinate
or event time is replaced.

For the opposing tips at height 1.5 m, the bottom face has slopes −¼ in X
and Y. The top tip starts at (±d,±d,1.5) m and drops ¼ m. Equal signs
select one of the two faces, opposite signs select two crossing edges.
The first admissible corner normal is (1,1,4)/√18 for all four choices.
For |d| = 2⁻⁶⁶ m both tips pass the resolution check. At |d| = 1.5 × 2⁻⁵² m the first contact still passes,
but the tip separation in XY alone exceeds two spacings in Z, requiring
rejection of the corner candidate. Exchange the two owners in each case.
Require exactly exchanged sites and exactly opposite normals. On
`7b912916` the X and Y components kept their signs upon exchange. The
same defect occurred for all 288 combinations of d = ±2⁻⁶⁶ m, the 48
signed permutations of XYZ and uniform scales ½, 1 and 2. All 288 now
preserve the physical normal under exchange.

For an exact tip encounter the incident face itself can change upon
owner exchange. Put the lower tip at the origin with neighbours at
(1,0,−k), (0,1,−k) and (0,0,−1) m. Reflect the tetrahedron in Z and lift
it by (1/8 − s/4) m. The two bodies lie in opposite open half-spaces
until s = ½, when only the tips meet. The lower face supplies the normal
(k,k,1)/√(1+2k²). At k = ⅞ the earlier incident-face convention in
`a656d6f4` gave X = +0.12309149098 instead of −0.54997194092 after
exchange. Relative travel gives the opposite normal exactly under
exchange. Test k = ⅞ and 2. Halting the approach with 1/16 m still
between the tips must produce no event.

A separate check varied the two slopes independently over ¼, ⅞, 1, 1⅛
and 2. Add (½−s)u to the upper X coordinates with u = −¼, −1/16, 0,
1/16 or ¼ m. In both orders, require opposite normals with positive
approach. Failures dropped from 94 of 250 evaluations to zero.

## Two impacts under a change of frame

Use opposite faces of unit right tetrahedra at Z = 1.5 ± h m, each
approaching at 2 m/s. For step duration T, set h = 2T + 10pT²/(6m) in
metres with the factors of unit leg length implicit. The pressure force
at the tip is p times 1/6 m² in Z. Applying the isolated tetrahedron's
[consistent inertia](motion-law.md#material-coordinates-and-inertia)
to the zero-sum pressure load gives acceleration 20p/(6m) for those
legs. This sets the initial gap close to the first step's displacement.
The production calculation also includes self-gravity.

* Gas control with T = 1/8192 s, m = 1 kg, U = 1 J, p = 4 Pa. Shift both
  owners by (2,2,0) m. On `aaca96eb` the unshifted second step failed at
  the subdivision limit. The full half-step predictor now finds a positive
  fraction 1.07618196994616 × 10⁻²⁶ within the spatial resolution. The
  same predictor shortened by 4096 gives 4.40804133796354 × 10⁻²³.
* S04 control with T = 1 µs, m = 722.96618139221391 kg,
  U = 2127681698.9937918 J, iron and forsterite mass fractions 0.3 and
  0.7, nominal p = 27.246 GPa. These fixed inputs reproduce the original
  collision. On `aaca96eb` the lower owner's corner 1 reached
  −16.4549356867 m/s in Z after 2 µs. A common (2,2,0) m/s gave
  −98.7366379224 m/s and (128,128,0) m/s failed the barycentric check.
  Repeat with each boost, (64,64,0) m/s and a (2,2,0) m shift. At 64 m/s
  the incident sites can lie inside the two edges. In the first predictor
  used at the impact on `0828c134` the squared site displacements were
  1.615 × 10⁻⁴⁰ and 2.197 × 10⁻⁴⁰ m², each below the squared tip
  separation 3.812 × 10⁻⁴⁰ m². Requiring a vertex at one site missed
  this pair. The two vertical edge velocities were −65.801988143 and
  −65.801982283 m/s. Proving both edge incidences gave −65.8019807023
  m/s at both corners, as without the boost. On `7b912916`, owner exchange
  changed the X velocity after removing drift from 250.80398272558 to
  250.77897969581 m/s. Both orders now gave 250.80398272558 m/s at
  0 and 2 m/s common drift per horizontal component.

An impact can fall on either side of a step boundary. Check balances per step.
In `checkBoostContact` compare the combined pressure impulse, final corner velocities,
positions and internal energies after subtracting common motion. Apply the [layer checks](motion-layers.md#error-budgets-and-limits)
allowance 512ε to 4 m, initial energy per owner and 8 or 512 m/s for gas or S04.
The speed scales include drift. Multiply the speed allowance by owner mass for impulse.
XY symmetry requires equal Z velocities at corners 1 and 2. These fixed steps test frame
sensitivity and cannot establish a restitution coefficient for a real mixture.

## Curvature at the gas step boundary

The pre-impact reference omits gravity and assumes equal legs L = 1 m throughout the initial pair.
For the [ideal gas](credits.md#motion-controls) with γ = 5/3, pV = (γ−1)U and dU = −p dV
give U/U₀ = (V/V₀)^(−2/3). Use the [pressure load and inertia](motion-law.md#pressure-and-body-forces)
of [Dobrev et al., Eqs. 3.6–3.12 and Powell and Abel, Eq. 3.3](credits.md#planetary-motion). On a zero-sum pressure
load the inverse mass is 20/m. Subtract the tip acceleration from each other corner.
In the initial orthogonal leg frame the matrix A of relative edges obeys
A″ = C (det A)^(−2/3) A⁻ᵀ (I + J), with J all ones and C = 20(γ−1)U₀/(mL²) = 40/3 s⁻².
Permutation symmetry leaves one stretch a along (1,1,1) and a repeated transverse stretch b.
Both start at one with zero derivative. Thus a″ = 4C a^(−5/3)b^(−4/3), b″ = C a^(−2/3)b^(−7/3).
The half gap from uniform center translation and the relative tip position is
h₀ − (2 m/s)t − L(a−1)/4, where h₀ uses the stored initial tip height.

With u = Ct², positivity first bounds a by 1 and 1+2u, b by 1 and 1+u/2.
Tangent lower bounds on the convex acceleration factors are 1−4u and 1−5u/2.
Integrating twice yields a ≥ 1+2u−4u²/3 and b ≥ 1+u/2−5u²/24.
Then 4u−6u² ≤ z = (5 log a + 4 log b)/3 ≤ 4u by x−x²/2 ≤ log(1+x) ≤ x for x ≥ 0.
Using exp(−z) ≤ 1−z+z²/2 and integrating gives a ≤ 1+2u−4u²/3+28u³/15.
The full gap at T lies in [2.6464420, 2.6464428] × 10⁻¹⁴ m. Bisecting the two
polynomial bounds puts first contact 6.61072 to 6.61073 fs after T. This bounds
the reference only. In storage the upper Z leg is (1 + 2⁻⁵²) m, and collision detection sees linear chords.

On macOS arm64 at `6b6ccc93`, use roots T+δ and T−δ and cap substeps at each
root's duration divided by N = 1, 2, 4 or 8. At δ = 0 the coarse run stored both
tip heights at 1.5 m. After translation the tips coincided and the first impulse
fell at T. Without translation a positive gap remained. The tip Z speeds at T
were −2.001628 and +2.001628 m/s, respectively. Both gave −1.997830 m/s at 2T.
For N = 2, 4 and 8 the full gaps at T were 1.954, 2.487 and 2.576 × 10⁻¹⁴ m
in both frames, including gravity. With δ = ±2⁻⁴⁰ s all first roots approached
for negative δ and rebounded for positive δ. Continuing from negative δ or
from refined δ = 0 rejected 14 of 24 trials on pressure work. At N = 4, δ = 0,
`3b637b4d` gave ΔV = +1.02013 × 10⁻¹⁷ m³ from the exact unrounded motion of
owner zero and −1.51033 × 10⁻¹⁷ m³ from the stored corners. The discrepancy
arises during storage. On `2484e620` all 14 rejected drifts expanded before rounding, with
|Wₚ + pΔV| below 7 × 10⁻³² J. Eight stored volumes shrank without contact. Six shapes
translated exactly, three retaining a gap and three first touching at the endpoint.
All 14 reported a coordinate limit. No case justifies an earlier impulse.

For δ = ±2⁻²⁸ s all 16 continuations passed their balances on both revisions below.
At 2T the (2,2,0) m shift changed corner 1 Z velocity most at N = 8, δ > 0, by
2.636 × 10⁻⁶ m/s on `3b637b4d` and 2.635 × 10⁻⁶ m/s on `7f71274c`. On `7f71274c` the
N = 4, δ < 0 case gave 8.63 × 10⁻⁷ m/s, above the fixed-step gas allowance of 9.095 × 10⁻¹³ m/s.
In both unshifted cases on `7f71274c` the edges formed a slightly acute angle (cosine 1.987 × 10⁻⁷).
One squared site displacement reached 1.0000000000000295 times ‖b−a‖², excluding the corner candidate.
