# Contact resolution on macOS arm64

These checks cover the [turning contact approximation](motion-contact-turning.md)
and its limits at the scale of a metre.

Use the [unit pair and material states](motion-contact-sliding.md#reproduction-on-macos-arm64)
from [RotatingContact](../@simulation/test/motion-reference-layers/RotatingContact.cpp).
Start with `(±2,−z,y)` m/s in SI coordinates, upper sign on the upper
tetrahedron. At (0,1,0) m read vertical displacement divided by duration
for two successive equal steps. Repeat with zero slip and reversed owners.
The initial rate is 1 m/s. A translation-only projection gave 0.33333333
m/s in the gas case. The common tilt preserves the edge gradient while
the retained mean normal mode can still translate the section.

| Material | Duration | First (m/s) | Second (m/s) |
| --- | ---: | ---: | ---: |
| Gas | 2⁻¹⁹ s | 1.00000000004 | 1.00000000003 |
| Mixture | 1 µs / 64 | 1.068885 | 1.085739 |
| Mixture | 1 µs / 128 | 1.036871 | 1.048688 |
| Mixture | 1 µs / 256 | 1.012280 | 1.016557 |
| Mixture | 1 µs / 1024 | 1.000819 | 1.000662 |

Add `(−y,x,0)/1024` m/s to the axial field and repeat with the opposite
spin. The initial Y velocity difference on edge 0–1 is now ±1/1024 m/s.
A single transverse section removed that difference. Check all three
components against the [acceleration bound](motion-layers.md#common-rotation-during-slip).
Both owner orders completed two steps for the gas at 2⁻²¹, 2⁻²² and
2⁻²³ s and for S04 at 2⁻²⁸, 2⁻²⁹ and 2⁻³⁰ s. For diagonal slip the
[separate storage test](../@simulation/test/motion-reference-layers/RotatingContact.cpp)
checks the gas energy resolution at 2⁻²³ s.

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
or less. Running the endpoint, rotating, sliding and triangular fixtures
together took 2.36 s with a peak footprint of 3.34 MB, excluding build.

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
