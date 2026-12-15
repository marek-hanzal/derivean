# Sliding contact on a straight step

Two pressure-loaded tetrahedra can have matching normal velocities and
distinct tangential velocities. Connecting their nodes would suppress slip.
Dropping the common pressure would let the surfaces cross. A normal
reaction at the beginning alone can still leave a gap if the surfaces turn
as material slides across them. Here the contact acts on the [actual
overlap](motion-contact-reaction.md#resting-pressure) of the moving triangles.

## Scope

The [surface selection](../@simulation/src/motion-contact/fn/SlidingSurfaces.cpp)
requires an exact closed polygon or the [supported edge](#a-face-opening-along-an-edge)
of a separating triangle. Both owners must have private nodes and a
single contact each. No link crosses a gap, edge or point. A resolved
normal speed takes precedence over sliding at that site. On the active
part the absolute relative normal speed must lie within the sum of the two
[velocity reconstruction bounds](../@simulation/src/planet-motion-mesh/fn/ConnectMotion.cpp)
projected on the normal. At least one site must have resolved slip, and
some free normal acceleration must close the support.

These are restrictions of a local approximation for a single step.
The patch can translate, [tilt about the slip axis](#turning-about-the-slip-axis),
[spin while tilting](motion-contact-turning.md) or lose area as a face
opens. The [transport of an initial reaction](motion-contact-turning.md#oblique-slip)
covers a normal gradient along the slip. Only a compressive force can
maintain contact. Solve again from the physical fields at each step.
All cases require a continuous collision check followed by the S01
geometry and motion balances.

## Position and impulse

[Hesch and Betsch (2009), eq. 13, p. 1471 and eqs. 19–22, p. 1472](credits.md#moving-contact)
pair a normal traction with the difference of the two virtual displacements
and use the consistent mass in the kinetic energy. Their method concerns
planar contact. The following three-dimensional projection is specific to
the straight trajectories and constant P1 mass matrices used here.

For a tetrahedron of mass `m` kg, `M=m(I+11ᵀ)/20` acts on each component
of the four corner velocities in m/s. Let `n` be the unit normal from the
first owner toward the second. For each side let `s` be the sum of the
three face speeds along `n`. The least change in the mass norm subject to
a common normal face speed `q` changes the opposite speed by `(s−3q)/2`.
This follows by setting the opposite row of the mass-weighted change to
zero. Stationarity in `q` gives `q=Σ(ms)/(3Σm)`. The predictor applies
this calculation to a copy of the velocities. The momenta remain intact.

For a duration `h` s let `v₀` be the starting velocity, `I` the integral
of the unconstrained forces evaluated at the predictor midpoint, and
`vᶠ = v₀ + M⁻¹I`. For a candidate position rate `d` intersect the actual
triangles at `x₀+h d/2` and at `x₀+h d`. Both polygons must have positive
area on the same pair of faces, or both must contain a supported
segment or point for an opening face. A scalar compressive
impulse in N s at a midpoint site acts along the actual midpoint normal
toward the second owner and oppositely on the first. Distribute it with
each side's own barycentric weights. The two lines of action coincide.
The velocity response per unit impulse follows
from `M⁻¹ = (20/m)(I−11ᵀ/5)`.

Start with the fastest closing extreme site on the end polygon. For each
site use the midpoint column with the greatest positive relative opening
response. Give each end site its own nonnegative impulse even if two sites
use the same midpoint column. This allows one row to open freely while
the other loads the same material point. The
[solver](../@simulation/src/motion-contact/fn/SlidingImpulse.cpp) requires
an outward speed between `b` and `2b` at a loaded site, targeting
the middle of the band. A faster opening is allowed only at zero
impulse. Here `b = 4 ε max |n₁·vᶠ|` uses the actual end normal `n₁`
over both elements and `ε` is binary64 epsilon. This uses the four-operation allowance for
storing and recovering the mean speed. It directs rounding outward when
the rate would otherwise be indistinguishable from rest. There is no
positive pressure impulse when all sites already open freely. The solver
rejects the trial if the impulses fail to converge in 128 sweeps. No tensile
or tangential impulse is available.

An empty overlap at either sample means missing support. A spinning or
coupled section then requires a shorter trial. With valid support and
all terminal rates nonnegative the solver instead returns zero impulse.
[ConstrainMotionKick](../@simulation/src/motion-contact/fn/ConstrainMotionKick.cpp)
restores both owners' free velocities and drifts and clears the earlier
normal reaction. Their private nodes give zero net pressure load, while
the internal pressure still does work. A continuous search checks the
[released trajectories](motion-contact-resolution.md#unilateral-release)
before acceptance.

## Work and angular momentum

Let `v₁` include the contact impulse, `v̄=(v₀+v₁)/2`, `δ=d−v̄`, and `r`
be the predictor rate. The change in angular momentum of a tetrahedron
is the moment of the impulses about the actual halfway positions plus
`h Σ δ × Mv̄`. The free forces act at different positions `x₀+h r/2`.
[ProjectSlidingDrift](../@simulation/src/motion-contact/fn/ProjectSlidingDrift.cpp)
therefore imposes the following equations **separately on each owner**.

```
Σ δ = 0
Σ δ × Mv̄ + ½ Σ (d−r) × I = 0
Σ δ · M(v₁−v₀) = 0
```

The sums run over corners. The first equation fixes the centre displacement
to the mean velocity rule for equal mass rows. Multiplying the second by
`h` gives the correction to the angular balance in kg m²/s. The last row
in joules makes work computed on the displacement agree with the kinetic
change. For a translating face the two normal impulses contribute
zero net work at the common speed `q`. No correction changes a velocity or applies a force outside
this pair.

For a translating face, minimize the mass norm of `δ` with these
constraints and common normal face motion. Start from the projected mean velocity and restore each
element's mean by varying its free opposite corner. Allowed variations
have zero mean on both sides. Their three face speeds share a single
normal component and the opposite corner carries minus three times that
component. In this subspace `M` acts as `mI/20`. Project each moment and
work row into the subspace, then remove previous directions twice in the
mass inner product following [Giraud, Langou and Rozložník (2005), §2,
Table 2, right column, p. 1071](credits.md#moving-contact).
At zero slip this solve is inactive. A dependent row with unresolved
nonzero demand rejects the attempt.

A projected row contains 24 scalars. Two passes over up to seven previous
rows use at most fourteen successive mass products. The `512 ε` threshold
allows a factor of 32 per product and update chain with room for
normalization. A row is dependent relative to its original projected norm.
The same relative bound on the largest corner speed stops the position
iteration. Recompute the impulse on the new overlap up to sixteen times.
The accepted geometry is always the one that supplied the impulse. These
are iteration guards. Independent pressure, kinetic, gravity and momentum
checks can still reject the complete step.

## Turning about the slip axis

A common normal speed is insufficient for a turning plane. Let `u`
be the unit direction of tangential slip and `t = n × u`. In the section
perpendicular to `u`, let `η` run from 0 to 1 across the material
corners. [SlidingTurn](../@simulation/src/motion-contact/fn/SlidingTurn.cpp)
tests the normal velocity profile across both triangles. It takes the
axis from the largest actual tangential slip on the contact rows or
from a compatible material section. The projected drift takes the form

```
dᵢ = λᵢ u + (a + b ηᵢ) t + (q + ω ηᵢ) n.
```

All five coefficients have units m/s. The `λᵢ` are independent. The
normal speed difference `ω` across the section comes from the starting
velocity field. At any fraction of the step, transverse and normal
positions remain affine in the same `η`. They trace a straight line in
the section, so the common plane can turn while material slips along
it. Fix `q` by projecting the mean normal speeds after subtracting
`ω ηᵢ`. The angular and work variations keep the slope
fixed but allow `q` to change. Fixing both would remove a degree of
freedom needed for unequal pressures.

After deformation, [RuledContact](../@simulation/src/motion-contact/fn/RuledContact.cpp)
tests candidate lines joining one corner of each face. An exact cross
product supplies the transverse coordinate. Its three values must match
as multisets on the two faces, allowing two or three parallel lines.
Resolve the perpendicular width into the two edges of the first triangle
and interpolate their normal speed differences. Require a consistent
normal trace and tangential slip along the candidate. At unmatched
vertices the allowed variation uses the sum of each face's maximum
tangential speed change to the nearest opposite vertex in its own P1
field. This estimates the error from sampling an affine field at different
locations. A large normal pressure acceleration cannot justify transverse
slip. [Other rotations](motion-contact-turning.md) need different tests.

For the transverse fit let `B` have rows `(1,ηᵢ)` at the three face
corners. Each change of their velocity sum is offset at the free apex.
Minimizing the mass norm then gives a two-column Gram matrix
`Σ m Bᵀ(I+11ᵀ)B` with right side `Σ m Bᵀ(I+11ᵀ)vₜ`, where `vₜ`
contains the three unprojected transverse speeds. The same projection
maps the zero-mean variations for the moment and work solve. This
constrains transverse shape changes during a straight step. It does
not transmit a tangential impulse. In particular, pressure can create
shear along the edge. The end velocities retain that shear. On the next
step the [trace check](motion-contact-turning.md#choosing-the-section)
rules out any section which would erase it. The reconstruction has no general
accuracy guarantee for large deformation, oblique rotations or loss of
the two parallel lines. A representable common patch must still exist
at the halfway and final positions before the projected drift is used.

## A face opening along an edge

On an affine face the normal speed difference vanishes along an edge
if it has the form `g = α Nⱼ`, with shape function `Nⱼ` of the departing
corner. [OpeningFace](../@simulation/src/motion-contact/fn/OpeningFace.cpp)
checks at least two active extreme sites with zero weight on that corner
and verifies the positive ratio `α = g/Nⱼ` at the remaining sites. Two
departing corners can instead leave just one active point. Solve for two
positive coefficients in the corresponding pair of shape functions and
check the reconstruction at every site. Carry the signed offsets during
the normal drift. The predictor restores the original rate of volume
change by correcting the unloaded opposite corner along its volume
gradient. The two intersections must be segments or points as appropriate,
with zero load on departing corners. No new area or material link appears.

At a later step the input may already be a segment or point. A supporting
triangle supplies two independent tangents. For crossing edges take one
from each owner. All inactive corners must be strictly on their own side
and the farthest corner on each side must be unique. For a departing
corner subtract the affine normal speed at its perpendicular foot from
its own normal speed. Require opening. Extrapolation here estimates a
derivative only. All loads use nonnegative barycentric coordinates on
the actual intersection. Recompute the support at every new state.

## Reproduction on macOS arm64

Use the [sliding fixture](../@simulation/test/motion-reference-layers/SlidingContact.cpp)
with its unit right tetrahedra and velocities `(∓2,0,0)` m/s. The gas
has 1 kg and 1 J per tetrahedron. The S04 mixture has mass fractions 0.3
iron and 0.7 forsterite at 27.246 GPa and 3500 K. For a sensitivity check
repeat with the maximum substep set to the duration divided by 32 and 64.
Reverse the owners and repeat. The detector and independent balance checks
run on every accepted cut.

| Case | Steps | Lower pressure (Pa) | Lower normal impulse (N s) | Absolute angular residual (kg m²/s) |
| --- | ---: | ---: | ---: | ---: |
| Gas, 1/8192 s | 1 | 3.99999701974 | −0.00020345042989 | 6.37×10⁻¹⁷ |
| Mixture, 1 µs | 16 | 27208569782.7 | −11348.26807639 | 1.12×10⁻¹¹ |
| Mixture, limit 1 µs / 32 | 33 | 27208569819.3 | −11348.25327923 | 1.23×10⁻¹¹ |
| Mixture, limit 1 µs / 64 | 65 | 27208569828.0 | −11348.25038458 | 1.55×10⁻¹¹ |

Without either moment row the mixture residual was 1.59×10⁻⁶ kg m²/s
at 16 steps. Enforcing only the velocity term left 1.95×10⁻⁷ kg m²/s.
Both terms and the work rows preserved a tangential centre speed of
−2 m/s to within 5×10⁻¹⁴ m/s in these runs. Reversing the owner order
gave the same readings. Translating both bodies by (2,2,2) m previously
stalled the independent predictor after 0.321 µs. With the common
predictor projection it completed all 16 steps. Shifting only the upper
body 0.125 m in X changes the overlap. At 1 µs the lower normal impulse
then measured −10720.28629812 N s. An initial gap of 0.5 mm gave zero
contact impulse, as did initial outward normal speeds of 1 m/s per side
over 10 ns. With the latter velocities, extending the step to 1 µs
brought the faces back into contact. In 148 accepted substeps the lower
impulse reached −11024.34664 N s. These checks cover discrete conservation and sensitivity.
Experimental validation of a sustained three-dimensional sliding contact
with this mixture remains open.

[Turning contact](motion-contact-resolution.md)
reports the velocity and position tests with rotation and slip.

With the gas and an initial 0.5 m shift of just the upper face in X,
repeat four steps of 1/16384 s. At the end of the first, the three
extreme speeds were 9.22×10⁻¹⁹, 7.05×10⁻¹⁹ and 2.65×10⁻⁴ m/s. Before
the edge treatment the next step failed at time zero. With it the
departing corner was 3.24×10⁻⁸ m above the support after step two. Both
owner orders agreed on the four lower normal impulses of −56.75315,
−56.70567, −56.65822 and −56.61079 µN s. Absolute angular residuals
were below 10⁻¹⁶ kg m²/s per step.
