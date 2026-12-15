# Multiple impacts and resting contact

The [moving support](motion-contact.md) supplies a position, a normal and
a time on the same straight corner paths used by the pressure step.
The two sides retain their own materials, energies and corner velocities.
A point or edge can block penetration without adding area or joining nodes.

## One instant, several constraints

Collect every owner pair with the earliest rational sample fraction.
The representable lower time alone cannot identify simultaneous hits.
At a validated endpoint, for a contact at the start, or when an impulse
activates a neighbour, include every exact closed support outside shared
mesh faces. Sort supports by the ordered corner positions of the two
volumes. A connected conforming mesh can omit this search only with the
[whole mesh certificate](motion-contact.md#whole-mesh-certificate)
and identical node indices at every coincident corner.

An incoming speed on one arbitrary plane through a shared vertex can be
misleading. Check whether **all** separating planes disappear immediately.
For vertices `x` with rates `v`, the paths `(1−s)x + s v` are a positive
common scaling of `x + t v` with `t=s/(1−s)`. The first nonzero Bernstein
ordinate of each projected separation fixes its right-hand sign at zero.
This also works for accelerations by treating `t` as a positive parameter
in s². No displacement tolerance or trial time is needed.

An [unresolved displacement](motion-contact.md#impact-at-the-resolution-of-the-input-positions)
requires a matching collision on the supplied path. Recompute it with
the same component membership. Keep the primary site's resolution checks
even when another site is available. Additional sites on a tilted edge
come from intersections of the projected facing triangles. Lift both
positions back to their own faces and check each pair independently.
For each nonzero load, its corner must be within its own projected binary64
spacing of its supporting plane. Otherwise clipping near an isolated tip
could include distant edges with arbitrarily small weights. Require a
strictly closing displacement on the path for each additional site.

For two such sites the mean row is the load at the midpoint of the
unresolved segment. For more sites use the uniform convex combination
of distinct admissible rows. This assumes no resolved variation of the
reaction over those sites. Keep the extremes for the opening checks.
For a point with no resolved segment, use a paired material corner only
when the original feature and the candidate both close, both pass the same
gap, lever and residual bounds and the corners share a support normal.
The conservative reflection still uses the actual incoming **velocity**
at each iteration. A later reflection can activate an earlier support.
The result is a reproducible frictionless continuation. Multiple impacts
need not have a unique continuation under this idealization. [Smith et al.,
§3.2 and Figure 3](credits.md#moving-contact) show how the order of pairwise
impulses can break the symmetry of an impact.

## Resting pressure

Use the zero-gap, zero-normal-speed conditions in
[Baraff (1994), §3, p. 24, Eqs. 1–4](https://www.cs.cmu.edu/~baraff/papers/sig94.pdf#page=2).
For the current support row `J`, `a = J ẍ` is the instantaneous projected
acceleration in m/s². With compressive reaction `f` in N the requirements
are `a ≥ 0`, `f ≥ 0` and `af = 0`. Use the deformable P1 inertia of
[the motion law](motion-law.md). The response per newton is
`z = M⁻¹Jᵀ` and the scalar inverse mass `Jz` is positive. Holding the
other rows fixed gives the projected Gauss–Seidel update
([Silcowitz, Niebe and Erleben, §3, equations 16–17](credits.md#moving-contact))
with a zero lower bound on each reaction.

```
Δf = max(−f, −a/(Jz))
ẍ ← ẍ + z Δf
f ← f + Δf
```

Evaluate at the extreme sites. Affine interpolation covers their convex
hull. On an area support the resolution of the initial normal velocity
is the sum of the two reconstructed velocity bounds weighted by the
absolute components of the load row. This is the triangle inequality for
the P1 interpolation of the two traces. A resolved normal velocity leaves
this solve to free opening or impact. A point or edge requires exact normal rest.
Tangential velocity is unconstrained. On a sliding polygon, check the
original material sites as well as the midpoint polygon.
[Planar sliding](motion-contact-sliding.md) couples the predictor,
position update and impulse for an isolated pair under compression.
Discard reactions after each trial. The pressure receipt includes
the change of the four-corner mean acceleration, integrated with the mass
and duration. A unilateral reaction at zero normal speed has zero power.

A negative rate always requires correction. An active reaction allows a
remaining positive rate up to `512 ε f Jz` from the row residual of the
inertia solve, with binary64 epsilon `ε`. An increasing reaction must
advance by at least one representable force spacing. If the stored corner
accelerations still produce the same inward rate, use one spacing of each
acceleration component weighted by its absolute load and divide their sum
by the inverse mass. Reject a stalled inward correction, a singular row
or failure to settle in 128 sweeps. This budget limits work and supplies
no relaxation of the nonpenetration test.

## Rotation during a chord

Even if the initial normal acceleration vanishes, a sliding tip can enter
a rotating face. For a resting vertex-face pair with a trial overlap,
let `e(s), b(s)` be the two edges of the incident face and `r(s)` the
offset from their shared origin to the tip. Use the actual rounded drift
endpoints, with `0 ≤ s ≤ 1`. The area vector has quadratic coefficients
`A = e₀ × b₀`, `B = e₀ × b₁ + e₁ × b₀` and `C = e₁ × b₁` in the
basis `(1−s)², s(1−s), s²`. At rest `A·r₀ = 0`. Divide the cubic
determinant by `s`. For the unit normal `n` toward the tip the three
signed distances in metres are

```
(A·r₁ + B·r₀)/(A·n),  (B·r₁ + C·r₀)/(B·n),  (C·r₁)/(C·n).
```

The denominators must have the same nonzero sign. A displacement
`s d n` adds `d` to each ratio for fixed face motion. Use twice the
negative minimum in magnitude divided by the squared step length to
correct the acceleration through the same compressive mass response.
Recompute the chord as the face itself responds. Use at least one
spacing of the larger of the following two acceleration scales over both
elements, with step duration `h` and corner index `i`.

```
|n · aᵢ|,  2 |n · (vᵢ − v₀)| / h
```

Here `v₀` is the velocity of corner zero in the same element. The factor
of two follows from the mean rate `vᵢ + h aᵢ/2`. Changing a stored
acceleration alone may leave this drift rate unchanged if the surface
turns. This minimum update only applies to an inward chord. The additional
compressive load is a finite-step approximation. The original force, work and
kinetic energy checks still bound its error. The full continuous search
remains mandatory for intermediate contacts, edge pairs and changes of
support. A failure rejects the trial without changing any owner.

## Corner displacement after the sliding solve

For [sliding with a midpoint reaction](motion-contact-sliding.md#position-and-impulse)
the [moment projection](motion-contact-sliding.md#work-and-angular-momentum)
can preserve all integrals while moving individual corners too far.
[ConstrainMotionKick](../@simulation/src/motion-contact/fn/ConstrainMotionKick.cpp)
checks all four corners of each owner before updating either one.

Over a step of duration `h` s a velocity increment at fraction `s` contributes
`1−s` of that increment to the mean rate and half to the endpoint average
`v̄=(v₀+v₁)/2`. The two coefficients differ by at most ½. Use the
[consistent mass](credits.md#moving-contact) of Hesch and Betsch (2009),
eqs. 19–20, p. 1472. For a private P1 tetrahedron of mass `m` kg the
inverse matrix has entries `16/m` and `−4/m`. Nonnegative shape weights
sum to one, so a force impulse of magnitude `J` N s distributed on the
element changes any corner velocity by at most `16 J/m` m/s. The bound
below applies that identity to a three-dimensional tetrahedron. The
paper treats planar elements.

Use the midpoint force samples and count the load magnitudes before
cancellation. With pressure `p` in Pa and face area `Aᵢ` in m² the corner
work coefficient has magnitude `p Aᵢ/3` N. Let `Gᵢ` be the gravity load
in N and `Jₙ` the magnitude of the net contact impulse in N s. The latter
is the sum of the compressive impulses on a common midpoint normal.
The resulting local speed allowance in m/s is

```
B = 8 (Jₙ + h Σᵢ (p Aᵢ + |Gᵢ|)) / m.
```

This is a necessary consistency check for the sampled loads. It assumes
their scalar impulse budget covers the step. It cannot certify unsampled
forces, sustained sliding or the separate transport of an initial reaction.
For each component add the [projection arithmetic allowance](motion-contact-sliding.md#work-and-angular-momentum)
`512 ε max(|v₀|, |v₁|)` to B. Check the moment solution against `v̄`
before placing any coupled section. Then check the displacement actually
used, including for a spinning section. Multiply the speed allowance by
`h` and add [512 ε times the local span](motion-layers.md#common-rotation-during-slip)
on that axis for placement. Test the increment before adding the origin.
Monotone rounding puts the stored endpoint between the rounded extremes.
No distant coordinate enlarges the bound on another axis. A violation
rejects the trial and requests a shorter step without clipping the motion.

In [SlidingContact](../@simulation/test/motion-reference-layers/SlidingContact.cpp)
repeat the [tilted gas pair](motion-contact-turning.md#choosing-the-section)
at 10⁶ m with apex speeds ±9/512 m/s and `h=2⁻²⁸` s. Change only the
X derivative of the normal speed from 0.0125 to 2⁻¹⁹ s⁻¹. At `beefb8cf`
the initial projection passed. Lower corner zero moved at −1.99165725 m/s
in X from −2 m/s. Upper corner two moved at 513.9758994 m/s from 514 m/s.
At `9948c4a1` the midpoint scalar load was 9.46407 N and the normal
impulse was 5.02992×10⁻⁹ N s. The lower corner's X rate differed from `v̄` by
0.00834277 m/s against B of 3.223×10⁻⁷ m/s. Both owner orders requested
half the duration. Automatic retry failed at the initial contact with
revision 474 retained on macOS arm64.

## Increments in the work projection

[TransportReaction](../@simulation/src/motion-contact/fn/TransportReaction.cpp) uses the [work equation](motion-contact-turning.md#oblique-slip)
with `Δvᵢ = h aᵢ + Δvᵢ,arm`, the constrained midpoint increment plus the correction of the normal impulse arm.
Subtracting the rounded endpoint velocities can contaminate the small work difference that drives the tangential correction.
For the [tilted gas pair](motion-layers.md#resolved-drift-and-rounded-heights) at `ce3b52fe`, corner one started at 2046 m/s.
The X increment was 4.9670221515 × 10⁻⁸ m/s. Endpoint subtraction changed it by 1.26 × 10⁻¹⁴ m/s.
The first row's lower corner zero then moved at −2.000194093 m/s in X, with zero X contact impulse.
At `ae777647` using the increments directly gave −2.000000085 m/s. The second row changed from −2.000194034
to −2.000000025 m/s. Both are within 3.067 × 10⁻⁵ m/s of −2 m/s. All four rows passed in both orders on macOS arm64.

## Reproduction on macOS arm64

[EndpointContacts](../@simulation/test/motion-reference-layers/EndpointContacts.cpp)
starts two identical pairs of 1 kg, 1 J reference gas tetrahedra at opposing
speeds of 2 m/s. At the end of 1/8192 s both pairs opened at about
4.003255 m/s with a pressure impulse of magnitude 0.25020345 N·s per
owner. Exchanging pairs gave the same result. In the three-owner fixture
the supports tilt as the corners accelerate. Each of the three pairs
admits a separating plane with positive opening speed in either order.
A single component of relative velocity on a fixed world axis does not
measure this speed.

A separate chain check uses three unit right tetrahedra of 1 kg each.
A and B have identical right triangles in XY with vertices (0,0), (1,0)
and (0,1) m. Place B at Z = 1 m with its apex 1 m above the origin of
its triangle. Put A immediately below B with its apex 1 m below its own
triangle. Add C at (0.5,0.375,1.125) m with three 1 m edges in the
positive coordinate directions. C touches B on its inclined face.
Give only A velocity (0,0,4) m/s. Resolve the incoming impulse without
a force kick. Repeat with A's upper face at the binary64 predecessor of
1 m and a linear predictor of 1/8192 s. In all six owner orders, with
and without the initial gap, C received 0.09109730848861282 N·s in each
axis and the new motion separated B from C. Before collecting resting
neighbours alongside the swept event, the second case left C stationary.

[SlidingContact](../@simulation/test/motion-reference-layers/SlidingContact.cpp)
checks coincident triangles with relative tangential speed 0 and 4 m/s,
using both the reference gas and the S04 mixture. It also checks two
resting gas contacts on a unit triangle at Z = 0 m. The lower apex is
at Z = −1 m, the upper at +1 m. Both have 1 kg and 1 J. Neglect gravity
for the following independent instantaneous estimate. The two free tips
accelerate toward one another at 40/3 m/s² each from `pV=2U/3` and the
single-element mass inverse. With only the coincident tips active the
effective inverse mass is 32/kg, giving 5/6 N. For the upper triangle of
half the side length the lower shape rows are `e₀`, `(e₀+e₁)/2` and
`(e₀+e₂)/2`, with `eᵢ` a unit corner row. The three equations reduce to

```
[32  2  2] [f₀]   [80/3]
[ 2 22 −3] [f₁] = [20/3]
[ 2 −3 22] [f₂]   [20/3]
```

The matrix has units 1/kg, the right side m/s². Forces of 4/5, 4/15
and 4/15 N give 4/3 N in total. With gravity and the rotating chord, the
lower downward impulse divided by 1/8192 s was 0.83333333849 N at the
vertex and 1.33333347278 N at the partial face. Halving the time gave
0.83333333461 and 1.33333336821 N. Both trials and six successive
halvings of the original duration passed. At full duration the absolute
energy residuals were 1.10×10⁻¹⁵ J and 6.89×10⁻¹⁵ J or less. These are
discretization checks, with no measured restitution or friction data.
