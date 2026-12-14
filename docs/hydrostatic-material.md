# Material states in hydrostatic initialization

## One set of laws

The [material adapter](../@simulation/src/hydrostatic-material/fn/Material.hpp) uses the [S04 component contract](thermodynamics.md#component-contract) for both the [radial solve](hydrostatic.md) and each [occupied S01 point](matter.md#committed-inventory). The [world keys](../@simulation/src/thermodynamics/constant/ComponentKeys.hpp) identify conserved bulk compositions.

| Key | Component | S04 law | Limits and evidence |
| --- | --- | --- | --- |
| 2 | Fe | `ironLaw()` | [Iron](iron.md#domain) |
| 3 | Mg₂SiO₄ | `forsteriteLaw()` | [Magnesium silicate](forsterite.md#range-and-purpose) |

Each positive mass must have a supported state at the common pressure and temperature. Keep the [mixture assumption](mixture.md) of separate, nonreacting constituents. The additive balances in [Benjelloun §4, equations 22–27](credits.md#equilibrium-of-condensed-mixtures) give shell volume V and internal energy U by summing component kilograms times specific contributions. Each law includes its own transition energy. Negative U is possible with these reference states.

Use `occupiedVolume` throughout. Zero pressure belongs to the free face alone. For instance, [NIST-JANAF Fe-008](credits.md#pure-iron-equilibrium) at 2400 K gives log₁₀ K = −1.822. With the pure-Fe vapor assumption this requires at least 100000 × 10^(−1.822) Pa, about 1507 Pa. An Fe point there fails at 1000 Pa and passes at 2000 Pa. This screening estimate has no tabulated row uncertainty. Recheck all components at the actual sample pressure after mesh refinement.

## Forward evaluation and branch selection

`evaluateMaterialState` takes the actual shell masses in kg, pressure in Pa, temperature in K and any constraints. Each liquid mass fraction refers to one component. The energy constraint is the total in J after the radial caller multiplies its layer value in J/kg by shell mass. This strict call keeps pressure fixed and reports any missing phase constraint, unsupported state or conflict through the original S04 error.

`evaluateMaterial` returns V/M in m³/kg and U/M in J/kg. Only a rejected trial with an input conflict and a constraint on Fe melting can start the [pressure search](../@simulation/src/hydrostatic-material/fn/MeltingPressure.cpp). Eligible inputs prescribe a partial Fe melt, or constrain energy while leaving the Fe split free. One total energy can select the split in a mixture with one remaining jump. S04 checks all constituents, feasibility and uniqueness together. The search does not solve for arbitrary mineral transitions, solid polymorph shares or unconstrained phases.

At trial pressure p read the last Fe transition Tₘ(p). Verify a solid and a liquid endpoint there. For differences liquid minus solid, require Δs > 0 and Δv > 0 and take the Newton step

```text
p(next) = p + (T − Tₘ(p)) Δs / Δv
```

Equality of chemical potentials gives the Clapeyron derivative dp/dT = Δs/Δv in Pa/K for these two phases. [Benjelloun §5, equations 39–45, p. 7](credits.md#equilibrium-of-condensed-mixtures) derives it for liquid and vapor. Here the endpoint entropies and volumes come entirely from the [Fe law](iron.md#stable-crossings). At 10 GPa the model gives Δs = 127.14043 J/(kg K), Δv = 3.649006 × 10⁻⁶ m³/kg and dTₘ/dp = 28.70059471 K/GPa. Centered differences of the S04 boundary with steps of 100, 10 and 1 MPa give 28.70067540, 28.70059551 and 28.70059472 K/GPa.

Binary64 crossings can skip the prescribed T between adjacent pressures. At 10 GPa only 15 of 1025 pressures within 512 representable steps on either side returned that exact Tₘ. Use at most 53 Newton steps and a local increment equal to the larger of one pressure spacing and one eighth of a temperature spacing converted by dp/dT. Within 1024 increments search up to 4096 increments on both sides, then retry with a quarter increment bounded below by the pressure spacing. These are work limits. A narrow solution can still be missed. Require exact agreement with T and successful S04 evaluation with every original constraint. The response carries the actual pressure if it changed. Both halves of the shell must still satisfy [gravity and pressure balance](hydrostatic.md#convergence-and-failure).

For a second starting pressure, `differentPhase` checks both trials with strict S04 and compares the position of T against every reported transition. A change in boundary count also warrants a probe. Two solids can have identical liquid fractions. At 10 GPa this test distinguishes the transitions near 634 and 977 K as well as melting. An inadmissible probe supplies no alternative. The comparison only selects a starting point. Establishing two mechanical solutions requires the radial solver.

## Recovery from stored matter

`recoverMaterialStates` receives only `world::MaterialFields`. Validate column lengths and component offsets before indexing. For every occupied tetrahedron call `recoverFromVolumeAndEnergy` with its component kilograms, [geometric volume](../@world/src/material-geometry/fn/VolumeGeometry.hpp) in m³ and stored signed internal joules. The [inverse calculation](mixture.md#recovering-pressure-and-temperature) has no radial profile, prior pressure, temperature, phase fraction or reference estimate. Equal nominal shell properties never substitute for this point calculation.

The derived vector follows S01 point order and each phase list follows component key order. It belongs to this snapshot alone. [Projection verification](../@simulation/src/hydrostatic-graph/fn/VerifyProjection.cpp) compares recovered states with the requested shells only after recovery. Forces and display can use the same derived vector. A new inventory requires a fresh calculation. An error discards the entire vector, preserving the S04 failure and keys, with point number, component masses, volume and energy for a failed inversion. A malformed column layout fails before assigning a point.

## Controls

Run `mise run test-core --only hydrostaticMaterial`. The [point tests](../@simulation/test/hydrostatic-material/HydrostaticMaterialTests.cpp) include adding 2500 J at fixed volume and expanding one tetrahedron by 10 parts per million at fixed energy. The first increases the liquid share of the heated Fe point. The second lowers its pressure. Unknown component 77 in the second point rejects the batch.

The [single-shell tests](../@simulation/test/hydrostatic-material/ConstrainedMelting.cpp) set T to the S04 melting temperature at 10 GPa, 2145.64916146 K. Take the average of both specific volumes and energies for 50% liquid Fe, then mass-weight the solid silicate contribution for the mixture. At uniform density ρ the [spherical equations](credits.md#hydrostatic-equilibrium) give half-mass pressure p = p₀(1 − 2^(−2/3)), center pressure p₀ = 2πGρ²R²/3 and M = 4πρR³/3. Use [the shared G](credits.md#physical-constants-and-blackbody-color) and invert for the test inventory. The solver receives no radius or density.

| Inventory | M (kg) | U/M (J/kg) |
| --- | ---: | ---: |
| Fe | 1.91616641108 × 10²³ | 1426986.38889 |
| 30% Fe and 70% Mg₂SiO₄ by mass | 7.19410902312 × 10²³ | 319304.68598 |

Prescribe the Fe liquid fraction or the specific energy separately. Both starting estimates p₀ × (1 ± 0.01) recover the same half-mass pressure, center pressure, radius, energy and split within 10⁻¹² relative for dimensional values and 10⁻¹² absolute for fraction. Raising all masses by 2% with the same constraints fails the gravitational balance. Repeating both profiles through 80 tetrahedra each, including simultaneous fraction and energy, gives 960 inversions across twelve runs. The largest errors were 0.000193 Pa, 1.28 × 10⁻¹¹ K and 1.27 × 10⁻¹³ in Fe liquid mass fraction.

These tests check the coupling. The experimental disagreement on [cooling Fe](iron.md#the-unresolved-cooling-interval) remains. At 15 GPa [Ezenwa and Fei §3.1, Figure 1](credits.md#pure-iron-equilibrium) bracket melting with 2043 and 2073 K, while the model crosses at 2278 K. An internally balanced calculation can therefore select the wrong phase. No new calibration or mixture experiment follows from the numerical checks.

## Sensitivity and cost

To check pressure search separately from gravity, use 10²³ kg Fe at half mass and take Tₘ and U for a 50% liquid split from S04 at each test pressure. Query at ±1% pressure with the fraction alone, energy alone and both. Use 0.0001, 0.001, 0.01, 0.1, 0.5, 1, 2, 3, 4, 5, 7, 8, 9, 9.5, 9.9, 10, 10.1, 11, 15, 20, 30, 50, 80, 100, 120, 150 and 200 GPa. Add two logarithmic grids in Pa with `p = exp(lerp(log(1e5), log(2e11), (i + a)/N))` for `0 ≤ i < N` and (N, a) equal to (100, 0.33) and (200, 0.71). All 1962 strict calls rejected the displaced pressure. All 1962 radial material calls found a crossing, with maximum pressure error 0.00533 Pa and maximum relative specific volume error 3.79 × 10⁻¹⁴. These calls do not test mechanical equilibrium at that inventory.

For the [three four-shell controls](hydrostatic.md#material-refinement) use a 4 GPa estimate, at most 128 sweeps and 10⁻¹² relative tolerance. Build the occupied geometry at surface refinements 0, 1 and 2, with zero margin. The table measures a single serial call to `recoverMaterialStates` per body in a macOS arm64 release build. Storage counts the state objects and their component arrays, excluding allocator overhead, geometry and temporary workspace.

| Points per body | Fe 1500 K (ms) | Fe 2400 K (ms) | Two layers 2400 K (ms) | Fe storage (bytes) | Two-layer storage (bytes) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 121 | 142 | 165 | 24000 | 28800 |
| 800 | 493 | 578 | 668 | 96000 | 115200 |
| 3200 | 1946 | 2258 | 2614 | 384000 | 460800 |

Across 12600 points the largest pressure and temperature differences from the corresponding shell samples were 0.000384 Pa and 4.46 × 10⁻¹¹ K. All cold Fe was solid. All hot components were liquid. Total stored volumes and internal energies differed from shell sums by at most 3.34 × 10⁻¹⁶ relative. Cost grew approximately in proportion to the point count. These times exclude the independent three-dimensional gravity and force checks.
