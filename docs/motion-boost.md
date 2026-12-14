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
uses two deterministic controls without time integration.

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
  component assignments give the same result.

On `73be47d6` the earliest failing height above was 2⁻⁷⁶ m and the
unperturbed shared-vertex case rejected the drift. Both controls now pass.
For 21 consecutive searches at each height in a single release process,
median times at 2⁻¹⁰ and 2⁻⁷⁵ m changed from 1.917 and 4.484 ms to 1.792
and 3.601 ms. At 2⁻⁷⁶ and 2⁻⁸⁷ m the earlier searches rejected after
3.861 and 4.045 ms. The resolved searches took 4.203 and 4.786 ms.
Peak resident memory for this four-height process changed from 9,027,584
to 3,522,560 bytes. These local timings exclude physics and broad phase.
