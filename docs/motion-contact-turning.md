# Slip across a turning triangle

[Sliding contact](motion-contact-sliding.md) gives the mass projection,
normal impulse and work equations used here. Both tetrahedra must have
private nodes and an actual shared support. The following kinematics
are local approximations for a short interval of duration `h` seconds.
They make no assumption about a sticking coefficient. Each new step
uses the stored points and velocities.

## Choosing the section

Use the largest tangential velocity difference evaluated on the actual
overlap. Write `n` for the unit normal toward the second owner, and
`g = ∇ₜ(n·v)` for the tangential gradient of the initial normal speed
in s⁻¹. On a closed planar patch this affine speed is common to the
two faces. The derivative of the normal follows by differentiating
its orthogonality to each of the two edge vectors. It is `−g`.

* A translation in the normal direction needs no tilt. A common rotation
  about the slip axis permits a [straight section](motion-contact-sliding.md#turning-about-the-slip-axis).
  For a direction with multiple nonzero Cartesian components,
  [RepresentSection](../@simulation/src/motion-contact/fn/RepresentSection.cpp)
  represents each rate by an independent longitudinal term and two shared
  coefficients affine across the section. A displacement increment of
  twice the largest relevant coordinate spacing keeps the half increment
  representable. The slope term gets twice this increment to accommodate
  a midpoint ordinate. The work correction can use two opposite changes
  that leave both stored samples unchanged, or move a face corner along
  the exact section axis and compensate at the apex. Its total magnitude
  is bounded by the change incurred representing the section. If neither
  option is available the unchanged work checks decide the trial.
* A common spin about the normal as well as a tilt requires a changing
  transverse speed along the slip. A single affine rate in the transverse
  coordinate alone would destroy this spin.
* If slip crosses the gradient of normal speed, a common translating or
  tilting section may be impossible even to first order. Use the actual
  initial pressure support as described under [oblique slip](#oblique-slip).

In the latter two cases the free straight predictor can already cross a
turning plane. For each of the nine pairs of face corners let `X` be the
second position minus the first and `V` the corresponding velocity difference.
With `n(t)=n−t g` the normal separation divided by time is
`n·V − g·X − t g·V`. The first two terms cancel for a common affine trace.
Bound the closing part by `h/2` times the largest positive `g·V`, plus
the two projected velocity reconstruction bounds. Distribute this relative
rate between the predictor copies in inverse proportion to the masses.
This changes no momentum. A predicted opening cannot create a pressure
reaction across a gap.

## Spin in the plane

[SpinningTurn](../@simulation/src/motion-contact/fn/SpinningTurn.cpp)
chooses the largest components of the normal and slip as local vertical
and longitudinal axes. These must be distinct. Name the coordinates in
longitudinal, transverse and vertical order `x,y,z`. Write the plane
as `z=c+p x+q y` where `p=−nₓ/n_z` and `q=−nᵧ/n_z`. The two tangents
are `a=(1,0,p)` and `b=(0,1,q)`. Let `Dₐ` and `Dᵦ` denote directional
derivatives of the P1 velocity field. Use the mean over both faces of

```
spin = (b·Dₐv − a·Dᵦv)/2
q̇ = n·Dᵦv / n_z
shear = Dₐvᵧ
```

All three have units s⁻¹. The antisymmetric derivative distinguishes
rotation from pure strain. Both the spin and the tilt over width `W`
must exceed the velocity reconstruction uncertainty `σ`. Estimate the
deformation by `E=h (max |Δv| + h max |aᵢ|)/W`, with corner rates relative
to a face corner and actual corner accelerations `aᵢ`. The transverse
slip and the normal derivative along `a` times `W` must be within
`σ+E |slip|`. Round `h q̇` to a nonzero dyadic increment with error at
most `E |h q̇| + h σ/W`. These first-order estimates restrict the choice
of section. They never qualify a physical contact.

[SpinningSection](../@simulation/src/motion-contact/fn/SpinningSection.cpp)
places the two samples at `t=h/2,h`, keeping the longitudinal motion and
using the transverse mean rate at **each** corner. With transverse shear
`s`, use the correction `2 t² s dₓ` to the transverse coordinate when
`s q̇ (slip)ₓ n_z > 0`. It accounts for the variation in the transverse
trace as a corner slides to a different longitudinal coordinate. The
factor of two supplies a full-step shear displacement at the halfway
sample. In the opposite direction the chord already opens. For two
samples of a moving plane the signed vertical deviation of a chord from
their linearly interpolated plane at fraction `r` is exactly

```
r (1−r) (q₁−q₀) (y₁−y₀).
```

The sign therefore matters even with exactly coplanar endpoints.
Round transverse positions on a common grid of four spacings at the
largest initial transverse magnitude. Shift the two sides in opposite
directions by two grid increments at halfway and six at the end, in the
opening sense of this product. These increments allow for rounding
both samples and their difference. They are numerical choices for
constructing a candidate. The resulting drift can depend on the origin
when the physical displacement approaches the coordinate spacing.
Determine the intercept from the mass-weighted plane heights, rounded to
the transverse increment times the magnitude of the slope. Compensate
all changes of the mean at the unloaded apex.

Use the actual halfway overlap for the impulse and the end overlap for
the normal velocity constraints. Reject missing support. Check both half
chords of this pair by continuous collision detection. The ordinary
whole-chord search for all pairs remains mandatory. The position update
uses the end sample only. The work row uses the longitudinal direction
and the unloaded apex. In this case the local projection does not
enforce the moment rows separately. If `dₘ` takes the initial points to
the halfway sample in `h/2`, the moment correction in the [work and
angular balance](motion-contact-sliding.md#work-and-angular-momentum)
includes the extra arm `h (d−dₘ)/2` crossed with the contact impulse.
The full check uses the actual final positions and momenta.

## Oblique slip

[TransportReaction](../@simulation/src/motion-contact/fn/TransportReaction.cpp)
integrates the changing lever of the existing reaction on the initial
overlap. Let `F` be its positive normal impulse in N s on one body of
mass `m`, and `nₛ` its signed unit direction. Private nodes and a single
support isolate this force. For the acceleration difference `Δaᵢ` between
the constrained midpoint solve and the free forces, inversion of the
P1 response gives the centre of pressure weights

```
Nᵢ = 1/5 + h m (nₛ·Δaᵢ)/(20 F).
```

Interpolate each material trace `vₛ = ΣNᵢ vᵢ(0)`. Use their arithmetic
mean `u` for the common contact velocity. This is a symmetric choice of
where the normal resultant moves during the step. The derivative of an
advected shape function at that site is `∇Nᵢ · (u−vₛ)ₜ`, where the
subscript denotes tangential projection. Integrating the linear part
over the interval gives the following changes.

```
ΔNᵢ = h ∇Nᵢ · (u−vₛ)ₜ / 2
Δvᵢ = (20 F/m) nₛ ΔNᵢ
```

The weights sum to one because the shape gradients sum to zero. The
apex has zero tangential derivative. Each adjusted label is tested in
exact arithmetic against **both original faces**. The first-order
moment arm on either side is the original pressure point plus `h u/2`
up to components parallel to the normal. Using initial material rates
here avoids counting acceleration twice. The symmetric mass matrix
gives `Σ Δvᵢ × (M Δv)ᵢ=0`. No resultant or tangential impulse is added.
This is quadrature of the initial contact reaction. It requires no
assumption that a pressure acts on a later open gap.

For the resulting trial drift repeat the nine corner-pair tests using
the mean face gradient of the new normal drift. The expression for
separation divided by time is affine, so test both ends. Compensate an
inward value and the projected reconstruction bound with equal opposite
normal changes on the two faces, preserving each mean at its free apex.
Let `Δv` now denote the full velocity change and `Δvᶠ` the free change.
The scalar work condition summed over both tetrahedra is

```
Σ d · M Δvᶠ = Σ (v₀ + Δv/2) · M Δv.
```

Project along the tangential part of `Δvᶠ` after removing each body's
mean. In this subspace `M=mI/20`. A singular direction with nonzero
residual rejects the trial. Recheck separation after projection. This
local construction leaves the original pressure work, energy and
momentum acceptance tests in force.

## Limit on continued oblique slip

A straight chord can require a real opening in the discrete geometry.
Suppose both faces begin at `z=0` and end on a common plane of slope
vector `k` in XY. At the same projected position at fraction `r`, the
end positions of the two material labels differ horizontally by
`(1−r) (Δx₂−Δx₁)`, where `Δx` denotes horizontal displacement. Their
vertical gap at that fraction would be `r (1−r) k·(Δx₂−Δx₁)`. A negative
dot product implies internal crossing even with perfect endpoint contact.
In the oblique S04 example `k/h ≈ (−0.54618,0.72691)` s⁻¹ and the
relative horizontal rate is about (4,2) m/s. A common end plane would
give a negative midpoint gap of about −7.3×10⁻¹⁷ m.

The [measured limits](motion-contact-resolution.md#continued-oblique-slip)
are a consequence of retaining separate, nonintersecting straight
trajectories. A sustained shared plane in such a case would require
different paths and a continuous separation proof for those paths.
The formulas above do not give that proof. At a positive gap all
pressure exchange stops until a new contact is actually detected.
