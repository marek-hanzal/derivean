# Slip across a turning triangle

[Sliding contact](motion-contact-sliding.md) requires private nodes and shared support. Each step uses the stored fields.

## Choosing the section

With `n` the unit normal toward the second owner, `g = ∇ₜ(n·v)` is the tangential gradient of normal speed in s⁻¹.
Both faces share this affine speed on a closed planar patch. Differentiating the normal's orthogonality to the
edge vectors gives its derivative `−g`.

For a flat section let `R` be the range of the six initial normal speeds, `σ` the summed normal reconstruction
bound and `T` the [tangential variation](motion-contact-sliding.md#turning-about-the-slip-axis) between unmatched vertices.
For each element s use the full gradient magnitude `Gₛ = |∇(vₛ·n)|` and `Vₛ = maxᵢ |vₛᵢ − vₛ,apex|` over its face corners.
Relative to the apex a P1 trace travels at most `h Vₛ` at the initial rates. Require `R ≤ σ + B` with `B = min(T, h Σₛ Gₛ Vₛ)`.

A sliding label moves in the tangent plane. Its normal speed changes at rate `gₛ·u`, independent of the derivative
through the thickness. The maximum tangential slip speed `|u|` occurs at an extreme overlap point by convexity.
Use `S = min(T, h Σₛ max(Gₛ Vₛ, |gₛ| |u|))`. Both displacement allowances shrink as `h²` for bounded gradients and speeds.

For a [ruled section](../@simulation/src/motion-contact/fn/SlidingTurn.cpp) project a copy of the initial velocities.
Test every corner including the apex, which absorbs the negative sum of the three face corrections. Use `b = B`
unless both positions at `h/2` and `h` round identically before and after projection, when `b = S`. For velocity change `δ`,
each component of `δ − n clamp(n·δ, −b, b)` must fit its [reconstruction bound](motion-contact-resolution.md#checking-the-initial-trace).

In [SlidingChords](../@simulation/test/motion-reference-layers/SlidingChords.cpp) the gas pair at Z = 10⁶ m
with apex speeds ±7/512 m/s travels 7/16 of a spacing (2⁻³³ m) over 2⁻²⁸ s. Half a spacing needs a speed change of
2⁻⁹ m/s. Averaging the endpoint speeds gives less than 2 × 10⁻⁸ m/s change. Projection would add 0.0046875 m/s.
With ±9/512 m/s or ±7/512 m/s over 2⁻³¹ s all stored samples hide the projection. Yet `S < 2 × 10⁻⁶` m/s and `T = 1024` m/s.
At `ef0874c6` using T erased the 0.0125 m/s edge difference and reversed the lower X motion from −2 to +56.1423
and +57.3732 m/s. With S at `beefb8cf` both requests failed without changing the boundary. With the work correction
in `8c1c2237` both passed the [asymmetric gas check](motion-layers.md#drift-at-asymmetric-contacts) in both owner orders.

In [SlidingContact](../@simulation/test/motion-reference-layers/SlidingContact.cpp) repeat at height H = 8 × 10⁶ m
with `h=2⁻²⁵` s, velocities `(±1000+100x, −(z−H)/8, w)` in SI, `w=0.0125(x−11/24)+y/8` on the face and ±100 m/s
at the apex. With slip 2000 m/s the sliding term is 1.498×10⁻⁵ m/s and B is 8.429×10⁻⁴ m/s. The full gradient
times slip gave 0.01192 m/s and admitted a 0.009896 m/s correction. At `beefb8cf`, `c683670f` and `8c1c2237` the
trial lost the slope but failed convergence. Both orders completed in two halves, matching the seven arrays from
explicit halves byte for byte. The final normal speed differences were 0.01249970 and 0.01250010 m/s.
At `0e3ce68a` one chord gave 0.01249980 m/s on both edges. Check the change in recovered edge rates against
`20 |Jₙ|/m + 2 × 40 h` in SI from the inverse mass row difference and two free corner increments. The 1 kg gas
starts at 4 Pa. At strains below 10⁻⁴ each free component stays below 40 m/s² even allowing twice the face areas and gravity.

The Z spacing divided by h is 0.03125 m/s. Rounding the initial Z displacements gives signed rate errors
`(11,−13,11,0)/1920` and `(5,−19,5,0)/1920` m/s. Their first moments cancel. Cross each displacement error with
its P1 momentum `(vᵢ+Σv)/20` for 1 kg. In X the momentum numerators start at −4900 and 5225 m/s and rise by
100 at corner 1. This predicts a Y angular change of `h [9(−4900−5225)−100(13+19)]/38400` or −7.321×10⁻⁸ kg m²/s.
On macOS arm64 both earlier halves and the full chord passed the local balance check with this signed storage contribution.

* A translation in the normal direction needs no tilt. A common rotation
  about the slip axis permits a [straight section](motion-contact-sliding.md#turning-about-the-slip-axis).
  For a direction with multiple nonzero Cartesian components,
  [RepresentSection](../@simulation/src/motion-contact/fn/RepresentSection.cpp)
  represents each rate by an independent longitudinal term and two shared
  coefficients affine across the section. A displacement increment of
  twice the largest relevant coordinate spacing keeps the half increment
  representable. The slope term gets twice this increment to accommodate
  a midpoint ordinate. For an axis component which is exactly a signed
  power of two times the largest component, the longitudinal grids nest.
  If that ratio has magnitude `2⁻ᵏ`, a component increment `s` corresponds
  to a major-axis increment `2ᵏ s`. Use the latter only if finite and if
  the longitudinal displacement lies within `s` of a multiple. The change
  in the halfway displacement is then at most one coordinate spacing
  from this alignment, including for nearly axial slip.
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
`s`, add `2 t² s (dₓ − uₓ)` to the transverse coordinate when
`s q̇ (slip)ₓ n_z > 0`. Here `uₓ = Σ mᵢ dᵢₓ / Σ mᵢ` over the six face
corners, each weighted by its owner's mass as in the plane intercept.
With `eᵢ = dᵢₓ − uₓ` and apex compensation `−Σᵢ eᵢ`, this mean minimizes
the [P1 mass norm](motion-contact-sliding.md#position-and-impulse)
`Σₛ mₛ [Σᵢ eᵢ² + (Σᵢ eᵢ)²]` over the two faces, up to a common factor.
Adding a common speed `U` to both bodies then leaves the shear unchanged.
Using the absolute rate would add `2 t s U` m/s at each face corner and
`−6 t s U` m/s at its owner's apex to preserve the element mean. The
factor of two supplies a full-step shear displacement at the halfway
sample. In the opposite direction the chord already opens. For two
samples of a moving plane the signed vertical deviation of a chord from
their linearly interpolated plane at fraction `r` is exactly

```
r (1−r) (q₁−q₀) (y₁−y₀).
```

The sign therefore matters even with exactly coplanar endpoints.
Take a corner of the first face as the local origin. Let `U(x)` denote
the spacing to the next larger binary64 value at a nonnegative magnitude
and `Y` the largest absolute transverse position before translation to
local coordinates. Start with `ℓ=4 U(W)`. Set `s=U(Y)/2`. When
`7.5 s ≤ 512 ε W`, use the larger of `ℓ` and `s` as the grid increment.
Otherwise retain `ℓ`. A remote origin cannot enlarge the local grid
beyond the [rounding budget](motion-layers.md#common-rotation-during-slip).

Round the transverse coordinates on this grid. Shift the two sides in
opposite directions by two increments at halfway and six at the end in
the opening sense of the chord product. Allow half an increment for grid
rounding and one for storage when the grid can resolve the stored shift.
The endpoint then costs `6+½+1` increments and the equivalent full-step
rate at halfway costs `2(2+½+1)`. Coarser storage can still lose support.

Compute the intercept from the mass-weighted plane heights in the local
frame. Round it by subtracting its remainder modulo the grid increment
times the absolute slope. When the slope reaches zero, use the initial
absolute slope for this spacing. With a zero increment leave the intercept
unchanged. This avoids division by zero and a large quotient near horizontal.
Calculate the elevation from the horizontal coordinates after rounding
the actual world-space positions. Restore the mean at the unloaded apex.

Use the actual halfway overlap for the impulse and the end overlap for
the normal velocity constraints. Reject missing support. Check both half
chords of this pair by continuous collision detection. The ordinary
whole-chord search for all pairs remains mandatory. The position update
uses the end sample only. In this case the local projection does not
enforce the moment rows separately. If `dₘ` takes the initial points to
the halfway sample in `h/2`, the moment correction in the [work and
angular balance](motion-contact-sliding.md#work-and-angular-momentum)
includes the extra arm `h (d−dₘ)/2` crossed with the contact impulse.
The full check uses the actual final positions and momenta.

## Work correction at stored samples

For both coupled and spinning sections bound an opposite pair of rate
changes by half the sum of the corner changes caused by representing
the section. Compare against the projected rates in the coupled case
and against the arithmetic mean rates before placing the spinning
samples. First seek an equal and opposite pair correction that preserves
both stored positions at both times. Otherwise choose the face corner
giving the largest absolute work derivative along the section axis and
compensate at the apex. Verify by exact cross products that any stored
face displacement change at either time is parallel to that axis. Discard
nonfinite or excessive corrections. When no such correction is available
the ordinary work and balance checks decide the trial.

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
