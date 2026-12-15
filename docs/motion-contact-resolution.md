# Contact resolution on macOS arm64

## Sliding with a common rotation

Use the [unit pair and material states](motion-contact-sliding.md#reproduction-on-macos-arm64)
from [RotatingContact](../@simulation/test/motion-reference-layers/RotatingContact.cpp).
Start with `(±2,−z,y)` m/s in SI coordinates, upper sign on the upper
tetrahedron. At (0,1,0) m read vertical displacement divided by duration
for two successive equal steps. Repeat with zero slip and reversed owners.
The initial rate is 1 m/s. A translation-only projection gave 0.33333333 m/s for gas.
The common tilt preserves the edge gradient while allowing translation.

| Material | Duration | First (m/s) | Second |
| --- | ---: | ---: | ---: |
| Gas | 2⁻¹⁹ s | 1.00000000004 | 0.99999999999 m/s |
| Mixture | 1 µs / 64 | 1.068885 | Refused at 3.907715 ns |
| Mixture | 1 µs / 128 | 1.036871 | Refused at 1.953125 ns |
| Mixture | 1 µs / 256 | 1.012280 | Refused at 0.976563 ns |
| Mixture | 1 µs / 512 | 1.003248 | Refused at 0.488281 ns |
| Mixture | 1 µs / 1024 | 1.000819 | Refused at 0.122071 ns |

At `38f03df3`, `a7a5ce8d` and `ed35b7a5` pressure work resolution
blocked the second S04 request with slip for all five durations in both
orders. Times are offsets inside the attempt. Both steps passed without slip.

### Separating the two acceptance decisions

At `a7a5ce8d` all ten first steps with slip completed on a single chord
with a triangular end contact. For the next interval repeat from that
same revision with `maximumSubsteps=1`, following each returned retry
duration until a single chord succeeds. Its duration was one quarter
of the original, except at 1 µs / 1024 where it was one eighth.
Both the original and the shorter chords preserved both orientations,
passed the balances and had no intervening hit on a fresh two-body sweep.

On each stored short chord endpoint, compute the lower face normal
`N=(x₁−x₀)×(x₂−x₀)` and the signed vertical clearance
`N·(p−x₀)/N_z` for each upper corner `p` using exact rational
coordinates. In table order the minima were 6.739×10⁻¹⁷, 8.424×10⁻¹⁸,
1.053×10⁻¹⁸, 1.317×10⁻¹⁹ and 3.894×10⁻²¹ m. Each plane strictly
separated the bodies. The initial reaction had acted during the chord.
At its end the exact overlap was empty and the lower pressure resultant
was zero. For 1 µs / 256 the shorter chord's energy residual was
−9.71×10⁻⁸ J against 0.0220 J allowed and its absolute angular residual
was 5.62×10⁻¹⁴ kg m²/s.

With default limits the full second request returned `coordinateLimit`
without a retry duration or material classification. All ten calls
retained revision 475 and all 592 bytes of its physical data on this
build. The shorter chord alone does not establish interval coverage.

### Checking the initial trace

For the mixture at 1 µs / 256, take the accepted first state and inspect
the difference of the Y velocities on lower edge 0–1. Its value is
0.49070846484 m/s. The two owners' summed Y reconstruction bound is
9.31×10⁻¹⁴ m/s. The full and half trials cannot represent the rotating
support. At one quarter of this duration, changing only
[SlidingTurn](../@simulation/src/motion-contact/fn/SlidingTurn.cpp) to
the parent of `191f88d5` made a ruled section set that initial difference
to zero. It still did so after five further halvings. The resulting
completed interval therefore lost resolved motion.

With the [three-component check](motion-contact-turning.md#choosing-the-section)
that section fails. The normal transport allowance in `ffb7d70f` cannot
cover the missing Y jump, which is tangential. The transported reaction
preserves the input trace. For 1 µs divided by 1024, 2048 and 4096,
the absolute differences between the initial and mean Y velocity jumps
were 0.06134, 0.03067 and 0.01533 m/s. The position errors relative
to initial uniform motion decrease by a factor of four per halving.
The first short trial passed. Pressure work resolution later limited
continuation.

### Combined rotation

Add `±(−y,x,0)/1024` m/s to both bodies. A single transverse section
erased the initial Y velocity difference of ±1/1024 m/s on edge 0–1.
The [per-corner bound](motion-layers.md#common-rotation-during-slip)
in `checkChord` is 6.60×10⁻⁶ m/s for gas at 2⁻²¹ s. Even twice this
bound resolves the difference. At 2⁻²⁸ s the S04 bound is 0.468 m/s,
about 479 times the difference. This check cannot establish whether
S04 preserved the Z spin. Both owner orders completed two steps for gas at
2⁻²¹, 2⁻²² and 2⁻²³ s and for S04 at 2⁻²⁸, 2⁻²⁹ and 2⁻³⁰ s. For diagonal
slip the [storage test](../@simulation/test/motion-reference-layers/RotatingContact.cpp)
checks gas energy resolution at 2⁻²³ s.

### Horizontal samples and translation

For a gas step of 2⁻²¹ s or a mixture step of 2⁻²⁸ s, use the positive
spin above. First shear the original points by `z ← z − r h y` in SI
units with tilt rate 1 s⁻¹, taking `r=0, ½, 1`. Evaluate the velocities
in these sheared local coordinates. Translate both bodies by the same Y
distance and set `maximumSubsteps=1`. The plane is horizontal at the
start, halfway or end, respectively. All samples were finite. With
translations of 0 and 10 m all twelve cases completed with three exact
end support vertices. With a 10⁶ m translation the placement increment
remained 8.882×10⁻¹⁶ m. All six trials were refused by the continuous
check between samples. A bounded local increment alone cannot guarantee
representable contact at a distant origin.

See also the [translated diagonal control](motion-layers.md#common-rotation-during-slip).
For equal X and Y slip components the 10 m X translation retained three
support vertices. The [nested grid alignment](motion-contact-turning.md#choosing-the-section)
does not ensure exact contact for every dyadic axis. For instance, for
angular velocity (1, ½, 0) rad/s and slip ±(2, 1, 0) m/s on the original
unit pair, the same gas and mixture durations both gave an unrepresentable
support on the first attempt at Y offsets 0 and 10 m.

## Unilateral release

Use the 1 kg, 1 J unit gas pair. Choose `h=2⁻¹², 2⁻¹⁶, 2⁻¹⁹` s. Before
translating the upper body set its apex to `(a,a,1)` m. With all inputs
in SI units, use the following two geometries and initial velocities.

* For diagonal slip set `a=5/8`, shift the upper body in X and Y by
  `3/8−h/4` each and use `(±2+z, ±2−z, y−x)`.
* For spin set `a=9/16`, shift the upper body in X only by `7/8−h/4`
  and use `(±2−y/1024, −z+x/1024, y)`.

Use the upper sign on the upper body, evaluate after the shift and add
`8z` to the lower Z velocity. At 2⁻¹² s each projected overlap had
three vertices at both times. The least free opening rates at the end
were 7.27×10⁻⁶ and 4.33×10⁻⁶ m/s, respectively. Before `467d2bbe` both
were classified as missing support. With [unilateral release](motion-contact-sliding.md#position-and-impulse)
each of the twelve trials including reversed owner order completed in
one step. Both pressure impulses were exactly zero. The swept trajectories
had no internal collision. The absolute residuals stayed below
1.65×10⁻¹⁵ J and 1.95×10⁻¹⁶ kg m²/s.

Remove the `8z` term for the diagonal case at 2⁻¹² s. The preliminary
lower pressure impulse is −2.11×10⁻⁸ N s. Release clears that impulse
and restores the free motion. This time the free chord closes immediately
and the sweep rejects it. Separately, moving the second side away along
the normal at 1 m/s in just one projected sample removes support. Either
a missing midpoint or a missing endpoint leaves no impulse solution.

## Shifted faces

Shift the upper body by 0.2 m in X. For the [two asymmetric velocity
fields](motion-layers.md#drift-at-asymmetric-contacts) compare actual Y
slip between the two corners numbered zero and the lower edge 0–1
difference of Z rates. Both use displacements divided by the duration.
The S04 rates previously vanished in the constrained directions. The
[three-row reference](motion-layers.md#shifted-s04-faces) predicts a
change of −0.54618 m/s on that edge at 20 ns.

| Material and motion | Duration | Y slip (m/s) | Z difference (m/s) | Lower pressure (Pa) |
| --- | ---: | ---: | ---: | ---: |
| Gas, oblique | 2⁻²¹ s | 2.000000000002 | −0.00000168017 | 3.999999999952 |
| Gas, tilted | 2⁻¹⁹ s | 2.62×10⁻¹¹ | −1.00000553 | 3.999999999118 |
| Mixture, oblique | 20 ns | 2.000000025 | −0.54617999 | 27245983928.68 |
| Mixture, tilted | 20 ns | 2.51×10⁻⁸ | −1.54617998 | 27245983928.68 |

Independently reverse the slip, rotation and order of bodies. All 32
first steps completed. Exchanging owners left the reported readings
unchanged. The largest absolute angular residual was 2.98×10⁻¹² kg m²/s
or less. At `84836f16` the endpoint, rotating, sliding and triangular
fixtures together took 2.36 s with a peak footprint of 3.34 MB, excluding build.

## Continued oblique slip

Repeat the shifted S04 cases at 20 ns using
[advanceMotion](../@simulation/src/planet-motion/fn/AdvanceMotion.cpp)
with its default provider and limits. Load the initial P1 velocities by
`storeMotion` at revision 474. Request revision 475 over 20 ns, then
revision 476 from that result over a further 20 ns. Reverse the sign
of both tangential translations for the reverse trials, keeping the
same rotation. Save all seven material arrays, revision, owner pointer
and reconstructed velocities before each call. Check the first chord
again using `firstMotionContacts` with distinct components.

All four first intervals completed in one substep with an empty sweep.
The S04 pressures were 27.24598393 and 27.24598538 GPa. At the centroid
of the initial overlap the first vertical gap measured 8.02×10⁻¹⁶ m
for forward oblique slip and 2.67×10⁻¹⁵ m for forward tilted slip.
See the [straight chord limit](motion-contact-turning.md#limit-on-continued-oblique-slip).
The next request reached unrepresentable pressure work after repeated
contacts. Times below are offsets reported within the private attempt.

| Velocity field | Direction | Offset (ps) | Unresolved pressure work (J) |
| --- | --- | ---: | ---: |
| Oblique | Forward | 7.62334 | −3.476×10⁻¹⁴ |
| Oblique | Reverse | 34.43487 | −5.664×10⁻¹² |
| Tilted | Forward | 13.91976 | −1.738×10⁻¹³ |
| Tilted | Reverse | 16.43042 | −1.304×10⁻¹³ |

Each failure identified owner zero and set `coordinateLimit` with no
retry duration or material classification. No partial result was
returned. Revision 475, the pointer and all 592 bytes of physical
data on this build stayed identical, as did the recovered velocities.
Evaluating that boundary again at zero duration gave zero pressure
resultant on both bodies. The private routine owns no published clock.

For a separate continuation of 1 ps from revision 475, also vary the
order and sign of rotation. All 16 first intervals had opposite
pressure impulses within 2.85×10⁻¹³ N s in the pair sum, on impulses
of magnitude about 197.43 N s. All 16 short continuations had exactly
zero pressure impulse on each body and an empty sweep. For gas with up
to 64 substeps per interval, oblique slip reached the elastic energy
limit after 55.33 ns of the second interval. The forward tilted gas
case completed the second step without a contact impulse. These results
bound the demonstrated duration of this approximation.

## Work and torque under step refinement

The final separation check in
[TransportReaction](../@simulation/src/motion-contact/fn/TransportReaction.cpp)
can change the work after the scalar projection. Measure its effect by
recording the rate difference `e` across that final call. For fixed
forces and end velocities its contribution to the kinetic work residual
is `−h Σ e·(Fₚ+Fg)` J and the change of moment is
`h Σ e × Mv₁` kg m²/s. The full moment residual also contains the error
of integrating the initial pressure arm and all other forces. Retain
the independent [physical balance tests](motion-balance.md) on the
accepted fields.

Use both shifted fields, with and without an additional `(−y,x,0)` m/s
spin. Multiply only the upper initial pressure by 1, 1.5 or 2. For S04
derive its density and internal energy again at 3500 K. For gas keep
1 kg and multiply the upper internal energy by the same factor. Use 40,
20, 10, 5 and 2.5 ns for S04 and 2⁻¹¹, 2⁻¹³, 2⁻¹⁵, 2⁻¹⁷ and 2⁻¹⁹ s
for gas. Set `maximumSubsteps=1` to distinguish first-trial acceptance
from a shorter retry. Compare with the production path without recording
`e`. All 120 outcomes and reported residuals agreed. Of the 60 gas
trials, 12 exceeded the impulse or volume error limit and 9 failed
the angular check. All 60 S04 trials passed. None of the 99 accepted
chords contained an intermediate collision or an exact closed contact
at the end. The contact solve uses the initial normal and a linear
pressure-arm approximation. A growing overlap can require subdivision
when the proposed arm leaves the original support. A free velocity
change uniform across each element supplies no zero-mean direction for
the work correction. The solver rejects a nonzero demand in this case.

For S04 the largest change of work due to the last separation was
1.46×10⁻¹¹ J at an energy allowance of 9.11 J. The corresponding change
of angular momentum was 6.49×10⁻²¹ kg m²/s. For a more sensitive gas
check use oblique slip with the extra spin and double the upper pressure.
The full angular residual at 2⁻¹³ s was 5.45×10⁻⁹ kg m²/s, exceeding
1.51×10⁻⁹ kg m²/s. The following shorter trials passed.

| Duration (s) | Last work change (J) | Energy allowance (J) | Full angular residual (kg m²/s) |
| ---: | ---: | ---: | ---: |
| 2⁻¹⁴ | 9.925×10⁻¹³ | 3.814×10⁻¹⁰ | 1.363×10⁻⁹ |
| 2⁻¹⁵ | 1.241×10⁻¹³ | 9.535×10⁻¹¹ | 3.409×10⁻¹⁰ |
| 2⁻¹⁶ | 1.551×10⁻¹⁴ | 2.384×10⁻¹¹ | 8.524×10⁻¹¹ |
| 2⁻¹⁷ | 1.939×10⁻¹⁵ | 5.960×10⁻¹² | 2.131×10⁻¹¹ |

Halving the duration reduced this work term by about eight and the full
angular residual by about four. This is measured local convergence,
without a guarantee for larger strains or a prolonged sequence of impacts.
