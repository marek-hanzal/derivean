# Pressure work on a moving tetrahedron

## Two independent conditions on one update

For a fixed mass at common pressure and temperature, the reversible first law at fixed entropy gives dU = −p dV.
Here U is internal energy in J, p pressure in Pa and V occupied volume in m³. The [S04 mixture](motion-state.md) keeps the total masses of iron and
forsterite fixed while allowing phase fractions to equilibrate. [Benjelloun, table 1 and §4, equations 22–27](credits.md#equilibrium-of-condensed-mixtures)
give the thermodynamic identities. This check covers smooth inviscid motion, with no heat flux, shock, chemical exchange or dissipative impact.

[PressureKick](../@simulation/src/planet-motion-step/fn/PressureKick.cpp) uses the **same load** as the momentum equation. With the predicted midpoint
marked by *, vertex i, gᵢ = V* ∇Nᵢ* in m², endpoint average velocity ūᵢ in m/s and duration h in s, the work is

    W = −h p* Σ gᵢ · (ūᵢ − ū₀).

The endpoint average follows from the difference of two kinetic energies with constant mass matrix
([Dobrev, Kolev and Rieben, §7.1, proposition 7.1](credits.md#planetary-motion)). Replacing W by an independent thermodynamic integral would change the
energy balance. The [integrator](motion-law.md#one-private-substep) keeps W and tests its consistency with the motion **per element** before any endpoint
impact. It repeats an inaccurate trial from the original state with a shorter duration. The [balance checks](motion-balance.md) separately test storage,
kinetic energy, gravity and the complete interval. Cancellation of kinetic and internal energy errors alone can hide a wrong sign of heating.

## Geometry and storage

[StepResolution](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp) reads the candidate corners actually stored in binary64. Write aᵢ and bᵢ
for the initial and final edges from vertex 0 to vertex i, dᵢ for the change in position of vertex i and qᵢ = dᵢ − d₀. Let T be the scalar triple
product and σ the sign of T(a₁,a₂,a₃). Orientation is preserved by the drift check. Replacing the edge columns one at a time gives

    D = σ [T(q₁,a₂,a₃) + T(b₁,q₂,a₃) + T(b₁,b₂,q₃)] / 6
    S = Σ gᵢ · qᵢ.

D is the volume change and S its first variation at the predictor, both in m³. Forming qᵢ from displacements avoids subtracting two separately rounded
large volumes. A displacement itself can lose a low bit when a corner crosses zero. Apply [TwoSum](../@world/src/world-time/fn/ExactSum.hpp)
to each endpoint coordinate and the negated start coordinate. The rounded value and residual sum exactly to that difference for finite results
([Ogita, Rump and Oishi, algorithm 3.1 and equation 3.1](credits.md#exact-geometry-of-repeated-gravity-pairs)). Subtract the common displacement
separately in the rounded values and residuals before combining them into qᵢ. The determinant identity is exact in real arithmetic.
Cancellation among its three terms or poor element conditioning can still limit binary64 accuracy.

The final position addition can lose up to half a spacing to rounding. Take the larger adjacent spacing at a power of two
([IEEE 754-2019, table 3.5 and §4.3.1](credits.md#geometry-and-numerical-methods)). Project the rounding intervals onto the volume gradient. With endpoint
coordinate xᵢₖ in m and k ranging over the three axes, the projected half spacing and its total in m³ are

    Rᵢₖ = ½ |gᵢₖ| [nextafter(|xᵢₖ|, +∞) − |xᵢₖ|]
    R = Σᵢₖ Rᵢₖ.

Include only coordinates with nonzero gradient component and either a stored displacement or a nonzero velocity component at one or both
endpoints. A stationary axis contributes no rounding error to the pressure displacement. R estimates how much the displacement used in W
can differ from its stored projection S. A turn in a single active coordinate can exceed that coordinate's half spacing while still remaining
below the total. Use the smallest active Rᵢₖ to decide whether subdivision can expose a return stroke. This is a conservative retry test.
There is no accuracy guarantee for motion below a spacing.

For positive p* apply these conditions to each tetrahedron.

- If W = 0 exactly, require both |D| ≤ R and |S| ≤ R. For this test alone, take the largest |gᵢₖ| at the start, predictor and end in each Rᵢₖ.
  A common translation can round differently at each corner and change the rounded face areas. S still uses the predictor.
  The turn estimate still applies. A resolved volume change with zero work requests a shorter step.
- For W ≠ 0, reject D = 0 or a sign of W opposite to that of −D, even below one spacing. When |D| ≤ R **or** |W| ≤ p* R,
  also require |W + p* S| ≤ η |p* D|, with η the selected relative limit. Subtracting the full rounding allowance in that regime could hide
  nearly the entire exchange. This test is symmetric in which measurement loses resolution.
- On a conflict with W ≠ 0, try a shorter step if the first excursion E₀ defined below exceeds the smallest active Rᵢₖ, |D| exceeds R or
  |W| exceeds p* R. Otherwise record the first such point as a coordinate limit, with the time, W, D, p* and R.

A coordinate limit is terminal for that work discrepancy. Only a separate retryable error in impulse, position, pressure or work above tolerance
takes precedence. Otherwise return the first coordinate limit without a retry or material flag. The original state remains intact.

The generic [stage evaluator](../@simulation/src/planet-motion-stage/fn/EvaluateStage.cpp) also accepts zero pressure.
At p* = 0 require W = 0 and zero pressures at both endpoints. A positive endpoint would give a nonzero trapezoid pressure and the relative discrepancy
has no finite scale at p* = 0. For a pressureless element use |D − S|/V₀ together with the turn estimate. The S04 occupied-volume domains of
[iron](iron.md) and [forsterite](forsterite.md) both have strictly positive minimum pressures.

## Turning points and quadrature

For a smooth stroke compute the endpoint rates r = Σ (∂V/∂xᵢ) · (uᵢ − u₀) in m³/s from each endpoint's own coordinates and velocities. When r₀ and r₁
have opposite signs, linearly interpolating the rate gives the first triangular excursion E₀ and the smaller of the two excursions E.

    E₀ = h |r₀|² / (2 |r₁ − r₀|)
    E  = h min(|r₀|, |r₁|)² / (2 |r₁ − r₀|).

Use zero for both in the absence of a turn. A shorter trial starts at the same position, so E₀ determines whether it can expose a resolved stroke.
At the endpoint with smaller absolute rate, estimate both fractional volume excursion E/V and fractional pressure excursion (ρ c²/p) E/V.
Here ρ is density in kg/m³ and c the [isentropic sound speed](motion-state.md#acoustic-restriction) in m/s. The latter follows from
(∂p/∂ρ)ₛ = c² and dρ/ρ = −dV/V. Use only E/V at zero endpoint pressure. Include this estimate even when W vanishes.

For nonzero W and D with positive p* that pass the sign and resolution checks, the additional dimensionless error indicators are

    |D − S| / |D|
    max(0, |W + p* S| − p* B) / |p* D|
    |p* − (p₀ + p₁)/2| / (p* f).

Use B = R only when both |D| > R and |W| > p* R. Otherwise B = 0. The first indicator measures the geometric error relative to the increment
being integrated. The second isolates disagreement with the actual kinetic work.
The last compares the predictor with a trapezoid in volume along the isentrope. For smooth pressure and motion their pressure difference is O(h²).
Use f = min(1, hω), where ω = √20 c₀ H is the [local acoustic frequency bound](motion-law.md#duration-and-error) in s⁻¹, and f = 1 if ω vanishes.
This allocates the quadrature tolerance linearly over one inverse frequency. At fixed ω the sum of the allowed fractional discrepancies over that
duration is at most the selected tolerance.

Take the maximum with the turn and existing impulse and position estimates. The default local limit is 10⁻³. These are numerical indicators.
Multiple turns between equal-sign endpoint rates, abrupt changes of phase and relative errors in a nearly cancelling sum over many accepted intervals
are outside this local estimate. The checks do not establish spatial convergence or validate a condensed material law experimentally.

## Reproduction on a liquid element

Use [PressureWork.cpp](../@simulation/test/motion-reference-layers/PressureWork.cpp) with the release CPU motion reference. The vertices in m are
the origin and the three Cartesian basis vectors. Set mass to 722.96618139221391 kg, iron mass fraction 0.3, forsterite mass fraction 0.7 and
internal energy to 2127681698.9937918 J. S04 gives 27.246 GPa, 3500 K, 4337.797088353283 kg/m³, both components liquid and specific entropy
1236.510955565631 J/(kg K). Use revision 474 and vertex velocities (0,0,0), (−152,0,0), (0,−202,0), (0,0,−402) m/s.
Call `advanceMotion` for 2 × 10⁻⁶ s at revision 475. The full trial's endpoint rates are about −126 and +126 m³/s.

As an independent integration check, hold the starting masses and specific entropy fixed. Use `evaluateAtPressureAndEntropy` with the same S04
iron and forsterite laws and bisect pressure 45 times over [26, 29] GPa. Raise the lower bound when the resulting volume exceeds the **measured
final volume of that run**. Subtract the initial U from the last evaluation. The final pressure bracket is about 8.53 × 10⁻⁵ Pa, before allowing
for recovery and energy rounding. This isolates integration error within the chosen equation of state. Changing the subdivision changes the final
geometry, so each row has its own isentropic reference.

| Revision and maximum h (s) | Accepted / rejected | ΔV (m³) | ΔU (J) | Isentropic ΔU (J) | Energy residual (J) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `1615189f`, 2 × 10⁻⁶ | 1 / 0 | −2.3864565 × 10⁻⁹ | −802.618680 | +65.021401 | −7.20 × 10⁻⁸ |
| `a1715a0e`, 2 × 10⁻⁶ | 42 / 171 | −5.4417029 × 10⁻⁷ | +14826.476628 | +14826.581357 | −1.87 × 10⁻⁷ |
| `a1715a0e`, 3.125 × 10⁻⁸ | 65 / 0 | −5.4439946 × 10⁻⁷ | +14832.638533 | +14832.825459 | −3.89 × 10⁻⁷ |
| `a1715a0e`, 1.5625 × 10⁻⁸ | 129 / 0 | −5.4449517 × 10⁻⁷ | +14835.385126 | +14835.433417 | +6.87 × 10⁻⁷ |
| `a1715a0e`, 7.8125 × 10⁻⁹ | 257 / 0 | −5.4451951 × 10⁻⁷ | +14836.084261 | +14836.096489 | −5.50 × 10⁻⁷ |

The three finest caps reduce the discrepancy by factors of 3.87 and 3.95. At default limits the longest accepted h was 6.47352 × 10⁻⁸ s.
The inexpensive test uses −p₀ ΔV = 14826.463603 J. At strain 3.27 × 10⁻⁶ the isentropic correction is about 8 × 10⁻⁶ relative, below the 10⁻³
test tolerance. The separate stored heating versus summed work comparison allows 512 binary64 epsilons times U₀ for repeated additions over
42 accepted substeps. Increasing all three incoming speeds by 0.01 m/s gives +15098.365909 J against +15098.470096 J.

For both incoming speed sets and caps 2 × 10⁻⁶ s divided by 1, 2, 4, 8, 16 and 32, including the isentrope searches, one macOS arm64 run
took 0.25 s wall, 0.06 s user and 3162112 peak resident bytes before the change. The repeated run took 0.74 s wall, 0.45 s user and 3325952 bytes.
These are shared-host measurements across revisions. Repeated recovery after rejected trials is costly near the turn.

## Resolution controls

Translate all coordinates by +3600000 m, start at rest and use h = 10⁻⁹ s. Repeat with a second tetrahedron based at (−64,−64,−64) m with
20 m edges along the axes, scaling both mass and U by 8000. With this neighbour `1615189f` accepted −1.71133988 J on the first element while
all four corners stayed fixed. At `a1715a0e` either case returns point 0 at 10⁻⁹ s with D = 0 and R = 2.32830644 × 10⁻¹⁰ m³, without retry.
At the origin the expansion resolves and W = −1.71133988 J. With the translated element alone and the **incoming** velocities above, the first
corner stays fixed, the other three move and the step succeeds with ΔV = −1.25961349 × 10⁻⁷ m³ and ΔU = +3431.290184 J.

For the planetary control, retain the 200 inventories and corners from `initialEquilibrium::solve({}, 4, 0, 0)` at `29f61e19` after 12 iterations.
From rest, use `motionLayout`, `makeMatterView` at revision 474, `recoverMotionMaterial` and `seededPlanet::redistribute` with seed 42. Rebuild the
view, call `evaluateStage` and use default `advanceMotionStage` limits, incrementing the revision per step. At `a1715a0e` with amplitude 0.01,
1/128 s succeeded both from rest and after a 10 s step. After 10 s the short step had maximum error indicator 1.72 × 10⁻⁸ and total energy residual
+2.33 × 10¹⁶ J against 7.30 × 10¹⁹ J allowed.

With amplitude zero the 10 s step passed. For point 198 subtracting rounded volumes gave −3876864 m³ against −3871530.77 m³ from the stored
displacements. A subsequent 1/128 s step passed the pressure checks but failed the separate gravitational balance at this revision.
Starting instead with 1/128 s from rest gives an unresolved pressure stroke. To inspect the rejected candidate use `pressureKick` with the initial
stage as the unchanged midpoint and `displaceMatter` with the average velocity. Convert each binary64 corner to an exact rational and subtract
the two absolute determinants divided by six. Rounded volumes were unchanged for 195 of 200 elements. The exact increments had signs inconsistent
with W in 62 elements and adding W to U rounded back to U in 186. At `a1715a0e` the first refusal was point 6 at 1/128 s, D = +3.9864424 m³, R = 150.04937 m³,
p* = 148.36023 GPa and W = +1.31527 × 10¹¹ J. No smaller interval is requested for this conflict.

## Controls for rounded translations and small turns

These [pressure work checks](../@simulation/test/motion-reference-layers/PressureWork.cpp) isolate the error estimate with prescribed
accelerations, using the same liquid simplex and pressure loads. They bypass the stability selection. A one-second trial serves as an arithmetic
control only. Starting at `867dea71` and repeating at `2484e620` on macOS arm64 gave the following results.

- Translate all corners at (0.3, 0, 0) m/s with zero net acceleration for 1 s. The work is exactly zero. The first two stored X displacements differ
  by 2⁻⁵⁴ m. D = S = +9.25186 × 10⁻¹⁸ m³ and R = 6.01371 × 10⁻¹⁷ m³. The original coordinate failure becomes a zero error estimate. The test
  repeats at 2⁻²⁰ s and checks that injecting 10⁻⁸ J with the wrong sign rejects the identical geometry in both cases. Adding 0.1 m/s at vertex 1
  for 10⁻⁶ s resolves expansion. Clearing that work requests subdivision.
- Translate the starting simplex by +10⁶ m on all axes. Give vertex 1 a velocity of −10⁻¹⁶ m/s and acceleration +0.01 m/s² along X.
  In 10⁻⁶ s the velocity changes sign, but E = 8.33 × 10⁻³² m³ is far below R = 5.82077 × 10⁻¹¹ m³. W = −2.27050 × 10⁻⁵ J and all corners
  remain fixed. The original estimate remained infinite through 24 halvings. The new estimate returns the coordinate limit at 10⁻⁶ s immediately.
- Start that vertex at rest and add an identical simplex based at (−64,−64,−64) m. Set the second simplex's final X acceleration at vertex 1 to
  10¹⁰ m/s², keeping the predicted acceleration zero. Its impulse discrepancy 0.01224745 now requests a retry at the default tolerance.
  At a tolerance equal to the discrepancy the first coordinate limit was terminal at `2484e620`. At `29cda0a7` the X acceleration independently
  triggers the [pressure increment check](../@simulation/src/planet-motion-stage/fn/PressureChange.cpp). Rotate it to Y to keep the impulse
  magnitude while eliminating its volume projection. This restores the coordinate limit. A separate 1 J work conflict on the second simplex
  takes priority over that limit.
- Set only the midpoint pressure to zero. The original estimator returned zero for W = 0 with positive endpoint pressures. The new one requests
  subdivision. With all three pressures zero and X velocities −0.02 and +0.02 m/s at vertex 1 over 1 s, E/V = 0.005 from the two equal triangles.
  The measured value agrees within 512 binary64 epsilons relative.

### Active coordinate controls

Repeat the following cases at `0d685d99` and `fb3a8044` on macOS arm64. The first uses the full motion call with
[reference gas](../@simulation/test/motion-reference/ReferenceGas.cpp). The others prescribe accelerations as above.

- Set s = 2 − 2⁻⁵² and r = 1 − 3 × 2⁻⁵³ in m. Use (s,s,s), (r,s,s), (s,r,s), (s,s,r), mass 2⁻³⁰ kg, U = 2⁻¹⁰⁰ J and uniform velocity
  (−s,−s,−s) m/s. A separate unit simplex at (1024,1024,1024) m with 2⁻¹⁰ kg and 2⁻³⁴ J expands from rest to provide a resolved energy
  exchange for the balance. These inputs are arithmetic controls. In one 1 s trial all four velocities of the translating element stay equal.
  Subtracting rounded displacements gave D = −2⁻⁵³ m³ and a retry. Keeping their residuals gives D = −2⁻⁵⁴ m³ within R and the trial passes
  with W = 0 and total energy residual −2.57 × 10⁻²⁷ J.
- In the 0.3 m/s translation add 2⁻⁵⁴ m/s in X at vertex 1 for 2⁻²⁰ s. The old error estimate was zero although W = −2.40399 × 10⁻¹³ J
  and −p* D = −2.01661 × 10⁻⁷ J. The new test reports a coordinate limit at D = 7.40149 × 10⁻¹⁸ m³ and R = 1.85037 × 10⁻¹⁷ m³.
  Both signs of an injected 10⁻⁸ J are rejected in the uniform translation. With the extra 2⁻⁵⁴ m/s and a full 1 s arithmetic trial,
  W = −2.52076 × 10⁻⁷ J agrees with the geometric work and passes.
- At offset 10⁶ m use initial X speed −0.001 m/s and acceleration +2000.1 m/s² at vertex 1 only. Repeat using vertex 0 only.
  Over 10⁻⁶ s the endpoint rounds in place. E = 4.16646 × 10⁻¹¹ m³ was below the earlier total 5.82077 × 10⁻¹¹ m³. It exceeds the
  active projection 9.70128 × 10⁻¹² m³. The terminal failure becomes a retry. The half interval moves the corner by two spacings and
  resolves W = +1.13519 J for vertex 1 or −1.13519 J for vertex 0.

Repeat the turn and gas controls at `184ea7ea` and `1a5ebc42` on macOS arm64 with these inputs.

- Use −0.00036 m/s and +615 m/s². At 10⁻⁶ s the endpoint rounds in place. E = 8.81098 × 10⁻¹² m³ lies below the active half spacing
  9.70128 × 10⁻¹² m³ while E₀ = 1.75610 × 10⁻¹¹ m³ exceeds it. The original terminal error becomes a retry. The half interval moves
  the corner one spacing with W = +0.468291 J for vertex 1 or −0.468291 J for vertex 0.
- Use s = 1 + 5 × 2⁻⁵² and r = −1 − 2 × 2⁻⁵² in m. The rounded predictor gave R = 4.440892098500632 × 10⁻¹⁶ m³, just below
  |D| = 4.440892098500634 × 10⁻¹⁶ m³. Including endpoint areas gives R = |D|. The 1 s trial passes with W = 0 and
  total energy residual −2.61 × 10⁻²⁷ J.

### Short planetary intervals at `fb3a8044`

Repeat the 200-element procedure above from a fresh S07 solve. The starting corners, component masses and energies matched `29f61e19` bitwise.
Each seeded run accepted one 10 s step and a further 1/128 s from its moving endpoint. The table gives maximum local indicators and total energy
residuals. These local tests do not compare the pressure changes of two separate time partitions.

| Seed | Amplitude | 10 s indicator | 1/128 s indicator | 1/128 s residual (J) | Allowance (J) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 42 | 0.005 | 5.37231 × 10⁻⁵ | 8.61209 × 10⁻⁹ | −1.57690 × 10¹⁶ | 3.65317 × 10¹⁹ |
| 42 | 0.01 | 5.06407 × 10⁻⁵ | 1.72372 × 10⁻⁸ | +2.32903 × 10¹⁶ | 7.30136 × 10¹⁹ |
| 43 | 0.005 | 3.47270 × 10⁻⁴ | 1.18816 × 10⁻⁸ | +1.32898 × 10¹⁶ | 5.17313 × 10¹⁹ |
| 43 | 0.01 | 2.60189 × 10⁻⁴ | 2.37338 × 10⁻⁸ | −1.89081 × 10¹⁶ | 1.03610 × 10²⁰ |

The same driver with the unmixed control included took 13.62 s wall, 13.12 s user and 7110656 peak resident bytes on macOS arm64.
From rest at zero amplitude the first refusal at 1/128 s is now point 0. D = −2.43961 m³ and R = 150.485 m³. W = +1.44474 × 10¹² J
has the correct sign but differs from −p* D = +3.60605 × 10¹¹ J by more than the entire geometric work.
From the accepted 10 s endpoint at zero amplitude, the 1/128 s trial now requests subdivision at point 98 before the
[gravitational balance](motion-balance.md) runs. D = 1979.065 m³, R = 1606.690 m³ and −W/p* = 1403.765 m³. The discrepancy is
29.07% of |p* D|. Its 1/256 s retry reaches a coordinate limit at that point, D = 85.633 m³ and −W/p* = 701.749 m³.

### Coordinate resolution from rest at 3200 elements

Use S07 level 2 from `a507b894` after 90 iterations, S08 seed 42, amplitude zero and one worker. In the 10 s motion call at `8191242e`
inspect point 715 on the first 5 s trial. Its reported time is the trial endpoint. With both initial and predictor velocities zero,
evaluate D and S for x + a h²/2 with exact rational arithmetic on stored coordinates x and accelerations a. Repeat after rounding x + a h²/2 once.

Before storage D = −73.90305016 m³ and S = −73.90303016 m³, consistent with −W/p* = −73.90303016 m³. All twelve stored coordinates are
already the nearest values. The largest error is 0.44360 of one spacing. After storage D = −64.70168863 m³ and S = −64.70166863 m³.
Both |D| and |W|/p* lie below R = 104.19034616 m³. The relative work discrepancy is 14.22% against 0.1% allowed. The nearest stored
energy increment is 8 796 093 022 208 J against W = 8 665 464 356 040 J. More precision before the final rounding leaves this refusal unchanged.

### Pressure resolution after repeated subdivision

At `7f71274c` run the [diagonal slip](../@simulation/test/motion-reference-layers/RotatingContact.cpp) of the two 1 kg gas elements for
2⁻²³ s. At point 0 the full trial has W = −3.03165 × 10⁻¹³ J, D = 7.57789 × 10⁻¹⁴ m³ and R = 3.70074 × 10⁻¹⁷ m³. It passes the pressure
estimate. The kinetic residual +1.46796 × 10⁻¹⁵ J exceeds the 6.06330 × 10⁻¹⁶ J allowance.

To isolate this discrepancy, treat the stored binary64 values as exact rationals. Evaluate the [linear element kinetic integral](motion-balance.md#spatial-integrals)
on the velocities from `pressureKick` and independently on the affine momentum densities from `movedInventory`. For each homogeneous unit mass
the first calculation gives (|Σvᵢ|² + Σ|vᵢ|²)/40. The second gives |P|²/2 + V² Σ|G(xᵢ − x̄)|²/40, with stored momentum P, momentum density
gradient G and vertex mean x̄. For the pair, ΔK + Σ(W − Wg) changes from +1.90588 × 10⁻¹⁶ J before storage to +1.48030 × 10⁻¹⁵ J after storage.
Each component of P is the nearest binary64 value to the corresponding vertex mean. Both X components and the lower element's Y component lie at
rounding ties. All three round away from zero under ties-to-even. Storing both P vectors accounts for +1.24206 × 10⁻¹⁵ J of the difference.

The first half passes, then the second half fails the kinetic balance. At a retry of 2⁻³⁵ s, point 0 has D = 1.65803 × 10⁻¹⁷ m³ below
R = 3.70074 × 10⁻¹⁷ m³. W = −7.40330 × 10⁻¹⁷ J disagrees with −p* D by 11.6% of the latter. The closest representable change of the
starting 0.99999999999992417 J is −1.11022 × 10⁻¹⁶ J. The coordinate refusal at 5.96337 × 10⁻⁸ s occurs after the earlier kinetic failures.
Both adjacent binary64 durations to the full 2⁻²³ s also fail the kinetic balance. The 2⁻²² s and 2⁻²¹ s trials from the same start pass.
