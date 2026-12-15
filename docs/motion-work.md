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
large volumes. The determinant identity is exact in real arithmetic. Cancellation among its three terms or poor element conditioning can still limit
binary64 accuracy.

The final position addition can lose up to half a spacing to rounding. Take the larger adjacent spacing at a power of two
([IEEE 754-2019, table 3.5 and §4.3.1](credits.md#geometry-and-numerical-methods)). Project the rounding intervals onto the volume gradient. With endpoint
coordinate xᵢₖ in m and k ranging over the three axes, the absolute resolution in m³ is

    R = ½ Σᵢₖ |gᵢₖ| [nextafter(|xᵢₖ|, +∞) − |xᵢₖ|].

R estimates how much the displacement used in W can differ from its stored projection S. A single stationary corner can coexist with resolved
deformation at the other three. There is no accuracy guarantee for motion below a spacing.

For positive p* apply these conditions to each tetrahedron.

- If W = 0 exactly, require both |D| ≤ R and |S| ≤ R. A common translation can round differently at each corner. No energy changes hands, and
  the turn estimate still applies. A resolved volume change with zero work requests a shorter step.
- For W ≠ 0, reject D = 0 or a sign of W opposite to that of −D, even below one spacing. If the smaller turning excursion E defined below exceeds R,
  |D| exceeds R or |W| exceeds p* R, try a shorter step. Otherwise shortening further reduces the motion available to resolve the conflict.
  Record the first such point as a coordinate limit, with the time, W, D, p* and R.

All owners share one time interval. If an impulse, position or work error exceeds the selected tolerance, retry the trial before reporting a coordinate
limit. Otherwise return that limit without a retry hint or a material classification. The original state remains intact.

The generic [stage evaluator](../@simulation/src/planet-motion-stage/fn/EvaluateStage.cpp) also accepts zero pressure.
At p* = 0 require W = 0 and zero pressures at both endpoints. A positive endpoint would give a nonzero trapezoid pressure and the relative discrepancy
has no finite scale at p* = 0. For a pressureless element use |D − S|/V₀ together with the turn estimate. The S04 occupied-volume domains of
[iron](iron.md) and [forsterite](forsterite.md) both have strictly positive minimum pressures.

## Turning points and quadrature

For a smooth stroke compute the endpoint rates r = Σ (∂V/∂xᵢ) · (uᵢ − u₀) in m³/s from each endpoint's own coordinates and velocities. When r₀ and r₁
have opposite signs, linearly interpolating the rate gives the smaller of the two triangular excursions

    E = h min(|r₀|, |r₁|)² / (2 |r₁ − r₀|).

At the endpoint with smaller absolute rate, estimate both fractional volume excursion E/V and fractional pressure excursion (ρ c²/p) E/V.
Here ρ is density in kg/m³ and c the [isentropic sound speed](motion-state.md#acoustic-restriction) in m/s. The latter follows from
(∂p/∂ρ)ₛ = c² and dρ/ρ = −dV/V. Use only E/V at zero endpoint pressure. Include this estimate even when W vanishes.

For nonzero W and D with positive p* the additional dimensionless error indicators are

    |D − S| / |D|
    max(0, |W + p* S| − p* R) / |p* D|
    |p* − (p₀ + p₁)/2| / (p* f).

The first measures the geometric error relative to the increment being integrated. The second isolates disagreement with the actual kinetic work.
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
with W in 62 elements and adding W to U rounded back to U in 186. The first refusal was point 6 at 1/128 s, D = +3.9864424 m³, R = 150.04937 m³,
p* = 148.36023 GPa and W = +1.31527 × 10¹¹ J. No smaller interval is requested for this conflict.

## Controls for rounded translations and small turns

The remaining [pressure work checks](../@simulation/test/motion-reference-layers/PressureWork.cpp) isolate the error estimate with prescribed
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
  At a tolerance equal to the discrepancy the first coordinate limit remains terminal. A separate 1 J work conflict on the second simplex takes
  priority over that limit.
- Set only the midpoint pressure to zero. The original estimator returned zero for W = 0 with positive endpoint pressures. The new one requests
  subdivision. With all three pressures zero and X velocities −0.02 and +0.02 m/s at vertex 1 over 1 s, E/V = 0.005 from the two equal triangles.
  The measured value agrees within 512 binary64 epsilons relative.
