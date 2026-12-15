# Material response during pressure motion

[Motion material recovery](../@simulation/src/motion-material/fn/RecoverMotionMaterial.cpp)
takes one S01 inventory in point order. Each homogeneous thermal element has fixed
constituent kilograms, its current tetrahedral volume in m³ and signed internal
energy in J. The equilibrium supplies pressure in Pa, temperature in K, density in
kg/m³, entropy and both phase stocks. Bulk motion and affine momentum do not
enter these balances. A mass or internal energy gradient would require a
[spatial equilibrium calculation](spatial-thermal.md#box-integrals). Reject
that case with the point index. A geometric free face has zero external load
and no thermodynamic sample.

## Joint recovery

Use the [S04 component laws](thermodynamics.md), including the compressed
[iron](iron.md) correction, the [silicate](forsterite.md) phase envelope and
their occupied-volume checks. Use current extensive inputs
on every trial. Initial entropy, radial position and the previous result
supply no material property. Only [initialization](motion-state-volume.md) prescribes entropy.

The [accelerated iteration](../@simulation/src/motion-material/fn/MaterialEquilibrium.cpp)
solves the same two [mixture balances](mixture.md#recovering-pressure-and-temperature).
For two positive components first try both molten branches, including the
silicate melt with residual periclase. Form vectors A and B of changes in
(V,U) for pressure +100 kPa and temperature +0.01 K. Solve
A a + B b = (Vtarget − V, Utarget − U) and add a × 100 kPa and b × 0.01 K.

Start Newton iteration at 80 GPa and 4250 K inside the hot S04 domain,
independently of the planet. The increments resolve changes above binary64
rounding in the hot mixture. For a pressure outside the domain try a midpoint
towards the crossed bound. For an unsupported molten proposal halve the
step in both coordinates towards the previous supported trial of this solve.
Count retries towards the 12 iterations. Stop on other failures, a nonnegative
volume slope or a singular or incorrectly oriented Jacobian.
On a stable smooth branch the determinant has the sign of (∂V/∂p)ₜ times
positive isochoric heat capacity.

If an iterate leaves the molten branches, try the exact silicate solidus at
that pressure. Use the S04 coexistence solver only when its two endpoints
bracket the requested enthalpy Utarget + p Vtarget. Apply the scalar Newton
step to the remaining volume error, re-solving the temperature and phase
allocation at both pressures. This eliminates the discontinuous temperature
derivative. At a three-state intersection or an unresolved or unsuccessful
trial, run the general S04 inverse from the original inputs. The three-state
case needs both extensive constraints.

Accept only supported equilibria that pass both S04 residual budgets. In the
accelerated search these are 32 binary64 epsilons of Vtarget and 256 epsilons
of the largest energy scale among |Utarget|, absolute constituent contributions
and p Vtarget. Retain the supplied volume and joules exactly and use the same
phase publication code. Different numerical root searches can choose different
last bits inside those tolerances. Every stage recovers from its inventory
without a warm start or cache. Failure returns the input, point and cause.
Only S04 `unsupportedState` sets `MotionError::materialLimit`. This labels
the failed trial independently of whether a shorter step can succeed.

## Acoustic restriction

[Benjelloun (2026)](credits.md#equilibrium-of-condensed-mixtures), equations 13,
22–25 and 49, gives c² = (∂p/∂ρ)ₛ at fixed component masses. In SI, Pa divided
by kg/m³ gives m²/s². Use the total specific entropy s of the **recovered**
state. For a small adiabatic displacement dU = −p dV. The equilibrium
approximation assumes thermal and phase relaxation faster than the wave
period and wavelengths much larger than constituent domains. Solid shear
waves, frozen phase kinetics, slip, reactions and vapor have no representation.
This bulk pressure response cannot predict crustal strength or separation.

[AcousticSpeed.cpp](../@simulation/src/motion-material/fn/AcousticSpeed.cpp)
sets h = max(10000 Pa, 10⁻⁶ p). On each side use pressures p, p ± h and p ± 2h
in order. Recover density at fixed s for each displaced pressure. On a
smooth branch solve the entropy equation by local secants starting at T and
T + 0.01 K with at most five evaluations. On the silicate solidus the two
complete endpoint entropies give the upper mass share from
`(s − s_lower)/(s_upper − s_lower)`. This follows from equations 41–45 and
56–60 of Benjelloun with the other constituent included in both endpoints.
The melt endpoint may itself contain solid periclase. Re-evaluate the summed
entropy and enforce the [S04 isentrope tolerance](isentropic.md). An unresolved
local solve uses the full pressure and entropy inversion. No derivative holds
a phase share artificially fixed.

Use the largest √(Δp/Δρ) across the available adjacent intervals. This
retains separate incoming and outgoing slopes at phase boundaries. At the
[invariant deep intersection](mixture.md#two-solids-and-a-melt), a phase
redistribution can change volume at fixed p,T and s. A secant using only the
central state can then underestimate both outgoing speeds. The outer two
intervals sample the regular responses on either side. When a probe lands on
[that intersection](motion-state-volume.md#acoustic-probes-at-the-intersection),
resolve each slope on its own branch. Stop at coverage limits. Other ambiguity,
numerical failure, nonpositive stiffness or no supported direction fails recovery.

The result estimates the local fastest equilibrium response. A finite
stencil cannot bound all possible later states or resolve arbitrarily narrow
branches. For a tetrahedron with barycentric coordinates Nᵢ, the acoustic term
in [step resolution](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp)
limits seconds to 1 / (3 c √(Σᵢ |∇Nᵢ|²)). The mechanics also checks deformation,
acceleration, the middle and final state, work and temporal error. Every
change of geometry and energy is subject to renewed S04 validation.

## Independent checks

Run `mise run test-core --only motionMaterial`, then
`.out/simulation/simulation-tests --only motionMaterial --verbose`.
The [compression control](../@simulation/test/motion-material/MotionMaterialTests.cpp)
displaces volume at fixed mass by ±ε V with the opposite change ∓p ε V
in internal energy. Use the **general** volume and energy inverse on both
sides, then compute the centered √(Δp/Δρ). The linear work approximation
has the correct tangent to the isentrope. Centering cancels second-order
terms in the numerator and denominator on a smooth branch. Halve ε from
2⁻¹⁹ to 2⁻²⁰. For the two pure liquids and eighteen 1 kg mixtures the speed
change was below 0.000013 m/s. For bulk modulus Kₛ ≈ 24 GPa, 32 binary64
epsilons of volume correspond to about 0.00017 Pa per end over roughly 46 kPa.
The resulting speed uncertainty is of order 4 × 10⁻⁹ relative. Allow 0.003 m/s
including inversion of U and residual curvature. The one-sided production
estimate differs from the fine control by less than 0.009 m/s. Allow 0.05 m/s
for the first-order variation over two pressure increments. These numerical
allowances have no experimental interpretation.

The S04 compression checks use fixed pressures from two historical starts.
The original four-shell geometry at `c6c27ce5` supplied 27.246, 84.013,
125.787 and 148.540 GPa. The outer points of the projected S07 columns
at `980a9e2e`, before 3D relaxation, supplied 15.520 and 31.219 GPa.
At each pressure, test 29.8%, 30% and 30.2% Fe by mass using a condensed
reference at 2400 K.
Check the recovered pressure, temperature and liquid kilograms within the
[S04 allowances](mixture.md#numerical-scope) of 0.05 Pa, 10⁻⁶ K and 10⁻¹⁰ kg.
Check component identities, the [S07 entropy budget](../@simulation/src/initial-planet/fn/VerifyEquilibrium.cpp)
of 10⁻⁹ J/(kg K) and 32 epsilons of density from the volume budget at fixed
mass. At 148.540 GPa verify the **exact** returned solidus temperature.

The [one-sided control](../@simulation/test/motion-material/AdiabaticChecks.hpp)
uses [Benjelloun, Table 1 and equations 25–27](credits.md#equilibrium-of-condensed-mixtures).
Recover from V + ΔV and U − p ΔV with ΔV/V = ±2⁻²⁰ and ±2⁻²¹.
Compute √(Δp/Δρ) relative to the original state on each side before taking
the larger speed. At 24 GPa and 0.01 K below, exactly on and 0.01 K above
the 30/70 liquidus at 3351.73781 K, the fine estimates are 5224.0433,
5311.5668 and 5311.5693 m/s. At the liquidus compression alone gives
5224.0417 m/s. At the 170 GPa edge only expansion is admissible and gives
9548.8357 m/s against 9548.8328 m/s in motion. Halving changed each speed
by less than 0.00275 m/s and halving again by less than 0.00137 m/s,
consistent with first-order error. At the smallest fine pressure change
of 55 kPa, 0.05 Pa pressure uncertainty contributes about 0.0024 m/s.
Use 0.01 m/s for refinement including rounding and curvature and the same
0.05 m/s production allowance as above. These checks test the derivative
of the assumed equilibrium model. They share its constituent laws.

At the historical S08 three-state point 353 (eight shells at `c6c27ce5`),
100 and 200 kPa probes on each side give 10489.175 m/s on the faster side.
At the 170 GPa edge the suite perturbs V by ±2⁻³⁵ V and U by ∓p 2⁻³⁵ V.
That strain resolves 4096 volume budgets. Expansion must lower pressure
and compression must fail. Also check the vacuum reference, zero volume,
gradient handling and cancellation.

At `5fd0c994` use Fe fractions 0.29, 0.30 and 0.31, potential temperatures
2300, 2400 and 2500 K and every whole GPa from 1 to 170. Supply S04 isentropic
V,U to both inversions. In 1530 cases on macOS arm64 the largest differences
were 0.00847 Pa, 6.10 × 10⁻¹⁰ K and 2.03 × 10⁻¹³ kg silicate melt per kg.
Using the full entropy solver at the generating state changed the signal
by at most 0.000082 m/s. At `4ec9d514` repeat for 0, 1, 10, 50, 75, 99 and
100% Fe, 2100, 2300 and 2500 K and pressures 1, 5, 15, 20, 25, 40, 50, 80,
120, 140, 150, 160, 169 and 170 GPa. All 292 supported cases agreed within
0.00287 Pa and 0.000089 m/s. At 1 GPa the 2500 K reference entropy for
99% and 100% Fe exceeded the entropy at the S04 temperature limit of 2550 K.

### Material evidence withheld from calibration

- [Kuwayama et al. (2020)](https://doi.org/10.1103/PhysRevLett.124.165701)
  measured liquid Fe by inelastic x-ray scattering. [Matsumura et al.,
  InputData.xlsx](https://doi.org/10.5281/zenodo.4034164), Table2 A1:D4 and
  A6–A7, gives run 13 at 32.7 ± 1.1 GPa and 2700 ± 270 K with
  5400 ± 320 m/s. Errors are one standard deviation. S04 gives liquid Fe
  at the nominal state, melting at 2623.87 K. Small compression gives
  5333.281 m/s and the motion signal gives 5333.283 m/s. The temperature
  uncertainty crosses melting. Runs 12 and 14 have measured liquid at
  16 GPa and 2200 K and 44.9 GPa and 2700 K. At those nominal pairs S04
  predicts solid Fe, with melting at 2302.24 and 2799.63 K. Neither is a
  same-phase velocity check.
- [Thomas and Asimow (2013)](https://doi.org/10.1002/jgrb.50374), Table 1,
  §3.1, Figure 2 and §4.1, infer 2674 ± 188 m/s for liquid Mg₂SiO₄ at
  1 bar and 2273 K. This is the zero-particle-speed intercept of the
  unconstrained linear fit to six shocks, with the lowest peak pressure
  9.21 GPa. It is an extrapolation to small compression. Keep the quoted
  fit uncertainty without assigning a new confidence level. At that initial
  pressure and temperature S04 predicts liquid, 3052.354 m/s in the small
  compression test and 3052.363 m/s in motion. The 378 m/s excess (14.1%)
  lies outside the reported interval. Leave the S04 law unchanged and
  report this discrepancy separately from numerical convergence.

Neither comparison validates a hot compressed two-component mixture, the
high-pressure phase allocations or their relaxation times. In particular
the [silicate extension](forsterite.md#range-and-purpose) above 136 GPa
remains model-dependent.

## Reproduction on a moving planet

For the relaxed mesh see the [S07 radii and residual accelerations](motion-startproof.md#spatial-relaxation-at-fixed-composition-and-entropy)
and [subsequent motion at seed 42](planet-delivery.md#motion-after-three-dimensional-relaxation).
The two historical starts below used different initial geometries.

### Historical S07 projection before 3D relaxation

At `980a9e2e` motion began directly from the projected isentropic columns.
Use a macOS arm64 release build, four shells, zero margin and revision 1.
After `solveRadial` and `verifyCoverage` use `initialEquilibrium::solve`.
S06 took 42 passes and the radial S07 solve took 21 iterations with default
inputs. The initial equal-volume radius was 6307097.577 m. Use actual component
masses, V and U throughout. Apply S08 at 3000 km and amplitude 0 for seed 0
or 0.01 for seeds 42 and 43. Keep mesh connectivity fixed.
At 200 and 800 points run `verifyEquilibrium` before exchange and
`evaluateStage` afterwards. Recomputed S10 gravitational force, torque and
potential energy differences were zero for all three inputs.

At each resolution and seed compare initial motion states to general S04 and
the full entropy stencil. At 3200 points test only this initial material.
The largest differences were 0.00756 Pa, 4.25 × 10⁻¹⁰ K and 0.000116 m/s
(rounded up). For seed 42 the initial acoustic limits at 200, 800 and 3200
points were 16.3571, 10.8852 and 5.9812 s. The last requires subdivision of
a 10 s step. Six 10 s calls to `advanceMotionStage` passed on 800 points.
Peak pressure at 60 s was 151.368 GPa. Elapsed time including the first
stage and margin checks was 64.48 s with 12.80 MB peak process memory.

At 200 points call `advanceMotion` five times for 100 s with default limits,
carrying the returned matter forward. Each input took 35 substeps without
rejection. Wall time includes one initial stage check. Memory is process
peak including preparation. Timings vary with load on the shared machine.

| Seed | Peak at 500 s (GPa) | Wall (s) | S04 (s) | Peak (MB) |
| --- | ---: | ---: | ---: | ---: |
| 0 | 155.371 | 51.70 | 4.72 | 5.96 |
| 42 | 155.450 | 39.10 | 4.06 | 6.08 |
| 43 | 155.384 | 45.77 | 4.39 | 6.26 |

For seed 43 with amplitude 1, initial pressure peaked at 159.132 GPa.
The minimum of 1 − V(170 GPa, s)/V over occupied points was 1.458%.
This margin assumes fixed local entropy. For seed 42 at amplitude 10⁻²⁵
S08 rejected point 0 before recovery because a transfer of −5.705 × 10⁻⁶ kg
Fe cannot be represented in 1.190 × 10²¹ kg.

For seed 42, 200 points at rest, take medians of 11 `recoverMotionMaterial`
calls. Backtracking at `7dc1f7e3` reduced CPU time from 44.07 ms at `27b8c187`
to 13.86 ms, wall time from 101.50 to 22.57 ms and process peak from
3.39 to 3.34 MB.

### Historical S07 and S08 measurements

For the historical `c6c27ce5` case (0.85 × 5.97217 × 10²⁴ kg, 30% Fe, 2400 K),
use the S06 shell geometry directly. At `5fd0c994` the medians of 11 calls
on 200 elements for seed 42 were 112.56 ms for S04 and 10.01 ms including
the accelerated solve and sound speed. At `588e5bbf` the second 100 s
interval failed at the silicate limit at 110.971671 s (control, point 3),
110.842439 s (seed 42, point 3) and 110.561764 s (seed 43, point 18).
For the control, halving the time step changed peak pressure by 0.036 GPa
against a 25.56 GPa spread within the central shell at 100 s.

To isolate the failure, give S04 1.1883210513340912 × 10²¹ kg Fe and
2.777573089290909 × 10²¹ kg Mg₂SiO₄ with 6.254761551164114 × 10¹⁷ m³ and
3.0499630805429234 × 10²⁸ J. At 170 GPa `solveIsobar` matches energy at
5477.617 K with liquid Fe and silicate liquid mass fraction 0.385189.
The occupied volume exceeds the input by 17,377,920 m³ against a 4444 m³
allowance. At 100 Pa below the ceiling the excess rises to 442,844,288 m³.
