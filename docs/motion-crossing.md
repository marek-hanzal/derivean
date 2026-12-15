# Competing contact roots within one binary64 spacing

The [separation search](motion-contact.md#continuous-separation) brackets a contact on one fixed chord.
Let `s` be the dimensionless fraction along that chord and `u` the local fraction between the final adjacent
binary64 bounds. [ContactLocation](../@world/src/moving-contact/fn/ContactLocation.cpp) returns a rational
`sampleFraction` for the geometry. If that fraction is unrepresentable, `timeFraction` is the lower bound.
The [duration search](motion-law.md#events-and-rejection) uses this estimate to propose a cut in seconds.
It can propose the upper of two adjacent durations after recomputing the motion. Each new chord needs its own sweep.

## Which support closes first

On each separating axis compare the closing projections. For a linear gap the secant gives the exact root.
Remove an opening root at zero by dividing by `u` or `u²`. A cubic `p` with `p(0) ≠ 0` and `p(1) = 0` may
close earlier and reopen at 1. Divide by `1−u`. The quadratic quotient `A u² + B u + C` has leading
coefficient opposite to the cubic coefficient of `p` and endpoint values `p(0)` and `−p′(1)`.
For equal nonzero endpoint signs, an interior root requires an interior extremum and nonnegative discriminant.
If either condition fails, retain 1. For a square discriminant use `(−B−sign(C)√(B²−4AC))/(2A)`.
For two irrational interior roots use the secant to the extremum, whose zero is `−2C/B`.

A secant can still lie on the separating side of a curved gap. Choose the sign of the [cubic projection](credits.md#moving-contact)
`f` so it is positive during separation. Let `bᵢ` be its Bernstein ordinates in m³. When the secant gives `f(u) > 0` and
`f(1) < 0`, the three ordinates of `−f′` are `3(bᵢ−bᵢ₊₁)`. Their maximum `M` is positive and bounds `−f′`
because the quadratic Bernstein basis is nonnegative and sums to one. Integration gives
`f(u) ≤ f(1) + M(1−u)`. The sample `1 + f(1)/M` therefore has nonpositive gap on that projection.
This one-sided estimate stays in the original bracket. Arbitrary irrational roots remain approximate.

## Order before a projected sample

Coincidence of two sites proves contact at the sample. An earlier contact can still exist on the same axis.
[SweptContact](../@world/src/moving-contact/fn/SweptContact.cpp) requires the selected axis to separate
throughout the open prefix up to every exact hit inside the final bracket. Each nonzero projection must have
Bernstein ordinates of one common sign. For initially disjoint bodies every projection also has that sign just
after the lower bound. For bodies already touching, require loss of all weak separators immediately after the hit.

For a nonzero support residual, keep the corner pair that generated the sample. Require no separation at the
upper bound or immediately after the sample. Since a secant can overshoot several roots, also
[compare the roots](../@world/src/moving-contact/fn/ContactLocation.hpp) up to the sample, even on a single axis.

Rescale the open prefix to `0 < v < 1`. With `r = v/(1−v)`, dividing a cubic by the positive `(1−v)³` gives
power coefficients `(b₀,3b₁,3b₂,b₃)` in ascending order. Ignore zero coefficients. A constant sign proves that
sign on the open prefix. One change gives exactly one positive root. To see this, orient the last sign
positive and divide by the first power carrying that sign. The negative lower powers then increase strictly
from −∞ to zero and the nonnegative powers have a positive constant term and never decrease.

Require one sign change and a reversed endpoint sign for the generating projection `F`. On the same axis,
any other projection with an ordinate opposing separation must also have one sign change and a reversed
endpoint sign. At its root, prove that `F` has crossed already or crosses simultaneously. This proves that
the chosen pair closes first on this axis.

Each competing axis needs projections of opposite signs immediately after the root of `F`. An identically zero
projection already rules out strict separation. An axis with only zero projections cannot separate.
For a competing projection `G` with one sign change, prove its root occurs no later than that of `F`.

* At the root of `F`, evaluate the sign of `G` by cancelling its highest powers with multiples of `F`.
  Scale by the absolute leading coefficient of `F` at each cancellation to keep integer arithmetic.
  A zero remainder proves a common root. A constant sign settles the comparison.
* For a remainder `R` with one sign change, swap the roles of the polynomials. For unequal roots,
  `sign R(root F) = −sign F(root R) sign F(∞) sign R(∞)`. Exactly one polynomial has crossed its root
  when evaluated at the other's root. Each swap reduces the degree. More changes leave the sign unproved.

If the proof fails at an interior sample, try once more on the shorter prefix ending there. This can
expose an earlier cubic root by factoring out the new endpoint or change the order of two secants. Repeat
the full proof for the new proposal. If no axis passes, reject the unresolved bracket.
The [spatial bounds](motion-contact.md#impact-at-the-resolution-of-the-input-positions)
on the normal gap, lever arm and residual still apply.

## Reproduction on macOS arm64

Run the [layer checks](motion-layers.md) in `simulation-motion-reference`. The controls in
[CrossingOrder.cpp](../@simulation/test/motion-reference-layers/CrossingOrder.cpp) verify orientation over the whole path
and cover both a persistent common vertex and initially disjoint bodies. Set `h = 2⁻⁵³` and `u = (s−½)/h`.

* In `checkRotatingSeparator`, the plane `Z = (1+8s)X` stops separating before `Z = 0`.
  The latter closes at `s = 1/(2−3h)` with the tip at `(h/(4−6h),¼,0)` m inside the triangle.
  The expected normal is +Z. The premature projection returned approximately `(−5,0,1)/√26`.
* In `checkCubicReopening`, set `a = 2⁻¹⁰`, `t = a(s−½)` and `k = ah`. The tip `(½,¾k,¼k²)(1+t)` m
  has vertical gap `¼k²(1+ku)(1−u)(1−2u)` m to `Z = t(Y−tX)`. At `u = ½`, both in-plane weights
  `X` and `Y−tX = k(1+k/2)/2` are positive and sum to less than one. The second zero at 1 is reopening.

Repeat with all 24 first-owner corner orders, both owner orders and both component assignments.
For the rotating plane and the cubic at `a = 1`, agreement rose from 96/384 on `dd9bdc81` to 384/384
on `6632e678`. Single runs took 1.47 and 1.07 s with peak resident sizes of 5,931,008 and 5,865,472 bytes.
The reduced cubic went from 0/192 to 192/192.

For a separate cost check, record successful cross-component sweeps from the S04 pair in
[BoostContact.cpp](../@simulation/test/motion-reference-layers/BoostContact.cpp) at zero offset and zero common
drift over two successive 1 µs advances. Keep the first occurrence of each bitwise distinct path and replay
every eighth starting with the first. The same 374 recorded paths gave 374 sites in each run. Replay took
1.59 and 1.65 s with peak resident sizes of 3,866,624 and 3,833,856 bytes. These timings exclude integration.

### A secant beyond two roots

In `checkSecantOvershoot` the rotating face has outward direction `(−1,0,−hu/8)`. The tip's signed
projection onto this direction, scaled by `128/h²` using metre coordinates, is
`4−(17+8h)u+(12−16h)u²`. It changes sign between ¼ and ⅜ while the height
`h(½−(¾−h)u)` m is positive. At the horizontal hit `u = 2/(3−4h)` the tip is strictly inside the
triangle. The secant `4/(5+24h)` is later, with the tip already inside the tetrahedron.

On `38f03df3` the query returned the rotating normal in 48 of the 96 combinations above. With
root comparison all 96 gave +Z from the lower body, zero residual and `s = 3/(6−8h)`.
`firstMotionContact` gave the same correction on the supplied endpoints. Storing the implied velocities
for a 2⁻¹² s predictor changed the endpoints and the step required a shorter interval. This case
demonstrates a geometric error without establishing an accepted impulse on that stored path.

The 96 sweeps took 0.49 and 0.55 s with peak resident sizes of 5,668,864 and 5,832,704 bytes.
Replaying the same 374 S04 paths across this correction retained 374 sites. Wall time was 1.55 and 1.67 s,
user CPU time 1.47 s in each run, and peak resident memory 3,932,160 and 3,899,392 bytes.

For an independent order check, generate both signs of `(m−nr)(a+br+cr²)` and `(m−nr²)(a+br)`.
Take `m,n` independently from 1 through 5 and `(a,b,c)` from (1,1,1), (3,2,1), (4,1,3), (0,1,1).
Keep one sign change in the first polynomial of each ordered pair. Compare positive roots by their exact
squares `(m/n)²` or `m/n`. Of 144,000 comparisons, 63,260 certified the requested order, including 7,464
equal roots. None certified an incorrect order. In 12,788 cases a valid order remained unproved.

### Several crossings on one axis

* In the second `checkSecantOvershoot` case, the added tip at `Y = ½` m has `Z = −X`. Its exact hit at
  `u = 3/(4−6h)` follows the first tip's horizontal hit at `2/(3−4h)`. The rotating axis has already
  lost separation at the earlier root near 0.298. Swapping lower corners `(0,1)(2,3)` tests the horizontal
  face first while preserving orientation. With the lower body first, `682dfc87` missed the correct
  hit in the original order and found it after the swap.
* In `checkThreeRoots` the gap to `Z = t(Y−tX)` with `t = hu` is
  `16h³(¼−u)(¾−u)(13/16−u)` m. The secant lands exactly on the third root. Restricting to that endpoint
  and factoring it out yields the first root at ¼. Its in-plane weights `X = 28h` and `Y−tX = 39h²/4`
  are positive and sum to less than one. At height `39h³/16` m one binary64 step is `2⁻²¹⁰` m.
  A change of `δ = ±2⁻²¹⁰ m` shifts the dimensionless secant fraction `u` to `13/16 + δ/(3h³ m)`.
  The perturbed gap there has the sign of `δ` and magnitude about `4.94 × 10⁻⁶⁴` m. Neither sign
  establishes which root comes first.
* In `checkReversedSecants` the rotating projections at `Y = ¼` and `½` m, scaled by `64/h²` and `128/h²`
  respectively, are `4−(10+8h)u+(5+4h)u²` and `8−(13+16h)u+(2+6h)u²`. The first zeros are near
  0.552786 and 0.688262. The secants `4/(5+4h)` and `8/(11+10h)` reverse this order.
  The shorter prefix yields a sample near 0.628571 on the correct first corner with the other gap
  still positive. The sample has a nonzero residual and differs from the first root by about
  `8.4 × 10⁻¹⁸` in chord fraction `s`. The time bound stays at ½ and the lower site lies exactly
  on `−X−huZ/8 = 0` at the sample.

Across the same 96 combinations per unperturbed case, correct results rose from 48, 0 and 0 on `682dfc87`
to 96 each on `6f05eb6a`. All bodies preserved orientation. The first two cases and the upward height
perturbation together took 1.29 and 1.35 s with peak resident sizes of 8,454,144 and 8,765,440 bytes.
The reversed secants took 0.41 and 0.46 s with 4,079,616 and 4,358,144 bytes. The 374 S04 replays retained
374 sites in 1.54 and 1.69 s with 1.44 s user CPU each and 3,883,008 and 3,801,088 bytes peak resident.

The downward perturbation alone took 0.69 s on `682dfc87` and 0.71 s on `ce3b52fe` with peak resident
sizes of 8,372,224 and 8,749,056 bytes. Both revisions explicitly rejected all 96 downward cases as
unresolved. All 96 upward cases were also rejected on `682dfc87` and `6f05eb6a`.

On the prescribed endpoints `firstMotionContact` reproduced the errors. The material predictor at 2⁻¹² s
rejected excessive deformation or compression, so these checks establish no accepted faulty full step.

## Coupled check with material recovery

With the [time refinement](../@simulation/src/planet-motion-event/fn/RefineContactTime.cpp) from `749cb533`,
`Crossings`, `RefinedImpact` and `BoostContact` passed together. For two additional S04 controls use the disjoint
cases at `a = 2⁻¹¹`. For the cubic use the formula above. For the rotating plane replace its slope by `1+as`.
Set `w = 3a/2` and `z = 5ha³/32`. Move the tip from `(−w,¼,z)` to `(w−4ah,¼,−z+h²a³/2)` m.
In each case translate the entire upper body at the tip velocity over 2⁻²² s.
Use the same S04 mixture of 30% iron and 70% forsterite by mass. Scale 722.96618139221391 kg and
2127681698.9937918 J by each initial volume divided by ⅙ m³. Store the corner velocities and run
`advanceMotion` for 2⁻²¹ s.

Both predictors reproduced the chords bit for bit with zero support residual at their respective crossings.
The rotating case gave a +Z normal at `s = 1/(2−16h/5)` and completed in 12 substeps. The cubic closed at `u = ½`.
The full cubic trial still stopped at the [pressure work](motion-work.md) check. Its volume change
of 2.598 × 10⁻¹⁷ m³ was below the coordinate resolution of 5.551 × 10⁻¹⁷ m³.
