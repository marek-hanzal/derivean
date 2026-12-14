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
supply no material property, including after restoration.

The [accelerated iteration](../@simulation/src/motion-material/fn/MaterialEquilibrium.cpp)
solves the same two [mixture balances](mixture.md#recovering-pressure-and-temperature).
For two positive components first try both molten branches, including the
silicate melt with residual periclase. At a trial (p,T), form the column
vectors A and B of changes in (V,U) for pressure +100 kPa and temperature
+0.01 K respectively. Solve

```text
A a + B b = (Vtarget − V, Utarget − U)
pnext = p + a × 100000 Pa
Tnext = T + b × 0.01 K
```

This is a finite-difference Newton step. The trial starts at 80 GPa and
4250 K, a supported hot interior point near the middle of the pressure
domain. Both increments resolve the residual differences far above binary64
rounding in the hot mixture. They only select another trial. An excursion
outside the pressure interval proposes a midpoint towards the crossed bound.
No out-of-domain property is used. Stop this search after 12 iterations,
on an unsupported evaluation, on a nonnegative volume slope or on a singular
or incorrectly oriented Jacobian. The determinant has the sign of
(∂V/∂p)ₜ times positive isochoric heat capacity on a stable smooth branch.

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
intervals sample the regular responses on either side. At a coverage limit
stop probing in the unsupported direction. An ambiguous or numerical failure,
nonpositive stiffness or no supported direction fails recovery. A one-sided
signal never authorizes a step outside the law.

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
2⁻¹⁹ to 2⁻²⁰. For the two pure liquids and twelve 1 kg mixtures the speed
change was below 0.000013 m/s. For an isentropic bulk modulus Kₛ,
a volume uncertainty of 32 binary64 epsilons corresponds to 32 εₘ Kₛ
in pressure, compared with about 2 × 2⁻²⁰ Kₛ across the fine stencil.
For instance Kₛ ≈ 24 GPa gives 0.00017 Pa per end over roughly 46 kPa.
The resulting speed uncertainty is of order 4 × 10⁻⁹ relative, below
0.00005 m/s here. Allow 0.003 m/s for the two resolutions combined,
including inversion of U and residual curvature. The one-sided production
estimate differs from the fine control by less than 0.009 m/s. Allow 0.05 m/s
for the first-order variation over two pressure increments. These numerical
allowances have no experimental interpretation.

For each of 29.8%, 30% and 30.2% Fe by mass use the 2400 K condensed reference
entropy and 27.246, 84.013, 125.787 and 148.540 GPa. These are controlled
perturbations around the [four-shell pressures](initial-reference.md).
Use the S04 comparison allowances of 0.05 Pa, 10⁻⁶ K and 10⁻¹⁰ kg of liquid
per kilogram. At 148.540 GPa verify the **exact** returned solidus temperature.
At 24 GPa the 30/70 mixture gives 5224.04, 5311.57 and 5311.57 m/s at
0.01 K below, exactly on and 0.01 K above the 3351.73781 K liquidus.
Independent one-sided 2 kPa probes differ by under 0.003 m/s.
At the three-state point 353 from the eight-shell S08 regression, probes
100 and 200 kPa outwards on each side give 10489.175 m/s on the faster side.
At the 170 GPa edge the suite perturbs V by ±2⁻³⁵ V and U by ∓p 2⁻³⁵ V.
That strain resolves 4096 volume budgets. Expansion must lower pressure
and compression must fail. Also check the vacuum reference, zero volume,
gradient handling and cancellation.

For a wider numerical comparison, repeat with Fe fractions 0.29, 0.30 and
0.31, potential temperatures 2300, 2400 and 2500 K and every whole GPa
from 1 through 170. Recover V,U by the S04 pressure and entropy solve and
compare both inversions on those inputs. In 1530 cases on macOS arm64 the
largest differences were 0.00847 Pa, 6.10 × 10⁻¹⁰ K and 2.03 × 10⁻¹³ kg
silicate melt per kg. Repeating the pressure stencil using the full entropy
solver at the generating state changed signal speed by at most 0.000082 m/s.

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

Use a macOS arm64 release build, four shells from `initialPlanet::prepare({}, 4)`,
`solveRadial`, `verifyCoverage` and [S06 geometry](hydrostatic-geometry.md)
with zero margin. Apply [S08 redistribution](seeded-region.md) once at 3000 km
with amplitude zero for the control or 0.01 for seeds 42 and 43. Assemble S01
at revision 1. Keep the mesh connectivity while moving all corners.
For each element compute 1 − V(170 GPa, s)/V using its own current components
and recovered entropy. The minimum gives the local isentropic compression
margin. It cannot predict changes of entropy, geometry or later admissibility.

Time 11 successive evaluations in point order, retaining the state vector
and summing its pressures. The medians below exclude setup. Compare S04
`recoverFromVolumeAndEnergy`, then binding and `recoverEquilibrium`, then
`recoverMotionMaterial` including the signal. At 200 elements the respective
process peaks across all three inputs were 3.26, 3.15 and 3.15 MB including
setup. The result holds 80 bytes per equilibrium, two 48-byte phase records
and 8 bytes per speed, excluding allocator overhead.

| Initial input | Pressure (GPa) | Margin | S04 (ms) | Accelerated (ms) | With signal (ms) |
| --- | --- | ---: | ---: | ---: | ---: |
| Control | 27.246–148.540 | 3.694% | 113.01 | 5.24 | 9.84 |
| Seed 42 | 27.222–148.595 | 3.686% | 112.56 | 5.35 | 10.01 |
| Seed 43 | 27.217–148.522 | 3.697% | 112.20 | 5.08 | 9.81 |

For the long interval check at 200 elements use `advanceMotion` directly
at 100 s per call with default substep limits, starting from the previous
successful result. At revision `588e5bbf` all three first calls took seven
substeps with no rejection. The second calls failed at the silicate pressure
limit. Times below include retries and vary with concurrent CPU load. Count
failed material evaluations separately. No partial interval is published.

| Input | Peak at 100 s (GPa) | Failure time (s) | Point | S04 failures / calls in second interval | Wall times (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control | 166.989 | 110.971671 | 3 | 116 / 138 | 17.79, 30.13 |
| Seed 42 | 167.026 | 110.842439 | 3 | 102 / 130 | 6.12, 13.07 |
| Seed 43 | 167.078 | 110.561764 | 18 | 227 / 274 | 19.48, 48.85 |

To isolate the failure, give S04 1.1883210513340912 × 10²¹ kg Fe and
2.777573089290909 × 10²¹ kg Mg₂SiO₄ with 6.254761551164114 × 10¹⁷ m³ and
3.0499630805429234 × 10²⁸ J. At 170 GPa `solveIsobar` matches energy at
5477.617 K with liquid Fe and silicate liquid mass fraction 0.385189.
The occupied volume exceeds the input by 17,377,920 m³ against a 4444 m³
allowance. At 100 Pa below the ceiling the excess rises to 442,844,288 m³.
The input lies beyond the supported joint solution.

Separate spatial effects using the unmixed central fan at rest. The determinant
gives V″/V = Σᵢ ∇Nᵢ · aᵢ. At point 3 the pressure and gravity parts were
−3.322 and −5.090 in 10⁻⁶ s⁻². Over the fan their volume-weighted means
were +4.064 and −5.097. After 100 s point 3 lost 3.191% of its volume
while the fan lost 0.488%. Halving the time step (cap 7.6 s, 14 substeps)
changed the pressure maximum by 0.036 GPa against a 25.56 GPa spread in
one shell. Angular refinement alone did not remove the initial variation.
At 20 and 80 faces V″/V ranged over [−8.413, 3.978] and [−8.977, 7.008]
in 10⁻⁶ s⁻². These diagnostics include the discretized pressure and inertia.

For short intervals at `13b0ad00` use `evaluateStage` and six calls to
`advanceMotionStage` of 10 s each, carrying the exact end stage forward.
At 200 elements the control and seeds 42 and 43 passed without subdivision.
The 60 s peaks were 156.353, 156.393 and 156.357 GPa. With twelve 5 s steps
they were 156.342, 156.382 and 156.346 GPa. Seed 42 took 4.86 s and 5.32 MB
for six steps at 200 elements. At 800 elements (one angular refinement),
seed 42 also passed all six. Its stable step limit decreased from 11.2943 to
11.1272 s. The peak pressures at 10 through 60 s were 148.834, 149.580,
150.764, 152.305, 154.098 and 156.029 GPa. At 60 s the temperature range
was 3126.95–5143.71 K, the signal range 5266.46–11009.81 m/s and the
compression margin 2.413%. Elapsed time was 33.84 s including intermediate
margin checks. The 12 material calls took 0.503 s. Peak memory was 11.45 MB.
With two angular refinements (3200 elements), check only the initial state.
Its pressure peaked at 148.600 GPa with 3.685% margin. The acoustic term
alone limited the step to 6.20514 s at point 464.
