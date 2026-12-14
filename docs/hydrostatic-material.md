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

For an [isentropic layer](hydrostatic.md#isentropic-layers), `evaluateMaterialState` calls [evaluateAtPressureAndEntropy](../@simulation/src/isentropic/fn/Isentropic.hpp) with the actual shell masses, both component laws, the local pressure and the prescribed specific entropy. The [mixture balance](credits.md#equilibrium-of-condensed-mixtures) gives the constraint Σ mᵢ sᵢ = M s₀ with M the shell mass. At coexistence the solver includes each constituent’s own phase partition in sᵢ, V and U. No extra heat of fusion or common melt fraction enters. `evaluateMaterial` returns the solved T in K, V/M and U/M directly. The fixed-temperature transition pressure search does not apply.

For a prescribed temperature, `evaluateMaterialState` takes the actual shell masses in kg, pressure in Pa, temperature in K and any constraints. Each liquid mass fraction refers to one component. The energy constraint is the total in J after the radial caller multiplies its layer value in J/kg by shell mass. This strict call keeps pressure fixed and reports any missing phase constraint, unsupported state or conflict through the original S04 error.

`evaluateMaterial` returns V/M in m³/kg and U/M in J/kg. A prescribed partial liquid fraction or total energy also invokes the [transition pressure search](../@simulation/src/hydrostatic-material/fn/TransitionPressure.cpp). A positive trial pressure can be outside occupied coverage. The eventual state must pass S04 at the original T, composition and constraints. A directly valid trial also undergoes the search for competing transitions. Without a binding constraint the adapter keeps the strict result.

A liquid fraction can determine a split across a jump in that fraction. The upper endpoint can itself be partly molten. A transition between two solids has zero liquid fraction at both ends. One total energy can select the share across a single remaining energy jump, including in a mixture. S04 checks all constituents, feasibility and uniqueness together. A continuous liquidus without two distinct endpoints supplies no such jump.

### Locating a transition

At an S04 boundary Tₜ(p) take the differences of the two states on heating. Use the entire specific volume of each state, including both its solid and liquid contributions. At equal Gibbs energy the two differentials at fixed bulk composition agree. From dg = v dp − s dT the Clapeyron derivative is dp/dT = Δs/Δv in Pa/K. [Benjelloun §5, equations 39–45, p. 7](credits.md#equilibrium-of-condensed-mixtures) derives it for liquid and vapor. We use the same equilibrium identity between two complete states of one conserved component. All numerical endpoints come from [Fe](iron.md#stable-crossings) or [Mg₂SiO₄](forsterite.md#incongruent-melting). Require positive Δs and finite nonzero slope. Preserve the sign of Δv, since a denser state can be stable on heating.

Compare Δv/Δs with centered differences of the transition temperatures returned by S04. All slopes below are in K/GPa. The last two columns give the pressure increment on each side.

| Component and transition | p (GPa) | T (K) | Δv/Δs | 10 MPa | 1 MPa |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fe solid to solid | 1 | 1053.2734 | −59.649420 | −59.649750 | −59.649424 |
| Fe solid to solid | 1 | 1691.5643 | 99.743567 | 99.743898 | 99.743571 |
| Fe melting | 10 | 2145.6492 | 28.700595 | 28.700596 | 28.700595 |
| Mg₂SiO₄ melting onset | 15 | 2583.8715 | −1.016386 | −1.016396 | −1.016386 |
| Mg₂SiO₄ melting onset | 24 | 2668.3410 | 68.474146 | 68.474157 | 68.474146 |

Use each present component's pressure bounds independently of the initial estimate. Divide the interval up to the pressure ceiling into 64 equal parts, retaining the occupied lower bound and sampling 41 successive halvings of the first division where covered. Read each reported transition and keep actual jumps. Where the number, type or slope sign changes, subdivide up to 12 more times and skip intervals whose branches still disagree. For a bracket of Tₜ(p) − T, alternate a Newton step with bisection, also bisecting if Newton would leave the bracket. Allow up to 106 iterations, enough for at least 53 halvings.

```text
p(next) = p + (T − Tₜ(p)) Δs / Δv
```

Binary64 crossings can skip the prescribed T between adjacent pressures. At 10 GPa only 15 of 1025 pressures within 512 representable steps on either side returned that exact Fe melting temperature. Define one local increment as the larger of one pressure spacing and one eighth of a temperature spacing converted by |dp/dT|. Once the predicted correction is within 16 increments or the bracket within one increment, search up to 4096 increments on both sides. Retry with one quarter of the increment and then one pressure spacing where finer. For energy alone, a local S04 check at the computed boundary first screens out infeasible energy jumps. Only an exact temperature match with a successful strict S04 evaluation at the requested T can supply a projected state. Even a rounded temperature match on the first trial can require a neighboring pressure to satisfy a redundant energy.

The search caps bound work. Very narrow or disconnected branches, stationary transitions, near-endpoint energies and sparse rounded crossings can still be missed. If no crossing works, preserve the original S04 result. Report `ambiguousState` when distinct transition pressures satisfy the same constraints, including an initially exact trial. This conservative limit avoids choosing a phase by the initial estimate. It can reject a case where mechanics could disambiguate by trying every combination of material branches. With one projected state the response carries the actual pressure. Both halves of the shell must still satisfy [gravity and pressure balance](hydrostatic.md#convergence-and-failure).

For a second starting pressure the material probe compares the position of T against the reported transitions at both pressures. For fixed entropy, solve T at both pressures so that even a request carrying the reference temperature compares two local equilibria. A change in boundary count also warrants a probe. Two solids can have identical liquid fractions. At 10 GPa this test distinguishes the transitions near 634 and 977 K as well as melting. An inadmissible probe supplies no alternative. The comparison only selects a starting point. Establishing two mechanical solutions requires the radial solver.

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

Prescribe the Fe liquid fraction or the specific energy separately. Both starting estimates p₀ × (1 ± 0.01) recover the same half-mass pressure, center pressure, radius, energy and split within 10⁻¹² relative for dimensional values and 10⁻¹² absolute for fraction. Raising all masses by 2% with the same constraints fails the gravitational balance. Repeating both profiles through 80 tetrahedra each, including simultaneous fraction and energy, gives 960 inversions across twelve runs. The largest errors were 0.000189 Pa, 8.19 × 10⁻¹² K and 7.14 × 10⁻¹⁴ in Fe liquid mass fraction.

[Transition controls](../@simulation/test/hydrostatic-material/TransitionTests.cpp) also start at 1 Pa and 0.1, 0.99, 1, 1.01 and 10 times the analytic central pressure. They cover both solid Fe transitions at 1 GPa, melting of both components separately at 10 GPa and partial silicate melting at 24 GPa. At 1 MPa, 999999.999746 Pa can yield the same rounded Fe melting temperature while missing the redundant energy. Repeat the strict call at the returned pressure with both constraints.

At 1005.1126676 K and 606082.6142 J/kg, Fe admits solid transitions at 2 and about 10.55 GPa. At 2583.8715378 K, Mg₂SiO₄ with a liquid fraction of 0.45298272 also admits multiple pressures. The unrounded inputs in the tests come from S04 endpoints. Both cases must reject ambiguous pressures from either side and on the boundary. Adding the corresponding energy of 904240.74256 J/kg to the silicate request isolates the 15 GPa state.

These tests check the coupling. The experimental disagreement on [cooling Fe](iron.md#the-unresolved-cooling-interval) remains. At 15 GPa [Ezenwa and Fei §3.1, Figure 1](credits.md#pure-iron-equilibrium) bracket melting with 2043 and 2073 K, while the model crosses at 2278 K. An internally balanced calculation can therefore select the wrong phase. No new calibration or mixture experiment follows from the numerical checks.

## Sensitivity and cost

To check pressure search separately from gravity, use 10²³ kg Fe at half mass and take Tₘ and U for a 50% liquid split from S04 at each test pressure. Query at ±1% pressure with the fraction alone, energy alone and both. Use 0.0001, 0.001, 0.01, 0.1, 0.5, 1, 2, 3, 4, 5, 7, 8, 9, 9.5, 9.9, 10, 10.1, 11, 15, 20, 30, 50, 80, 100, 120, 150 and 200 GPa. Add two logarithmic grids in Pa with `p = exp(lerp(log(1e5), log(2e11), (i + a)/N))` for `0 ≤ i < N` and (N, a) equal to (100, 0.33) and (200, 0.71). All 1962 strict calls rejected the displaced pressure. Of 1962 radial material calls, 1920 found a unique crossing with maximum pressure error 0.00293 Pa and maximum relative specific volume error 6.20 × 10⁻¹⁵. The remaining 42 energy-only requests also admitted a solid transition at another pressure. All 42 reported ambiguity. These calls do not test mechanical equilibrium at that inventory.

For the [three four-shell controls](hydrostatic.md#material-refinement) use a 4 GPa estimate, at most 128 sweeps and 10⁻¹² relative tolerance. Build the occupied geometry at surface refinements 0, 1 and 2, with zero margin. The table measures a single serial call to `recoverMaterialStates` per body in a macOS arm64 release build. Storage counts the state objects and their component arrays, excluding allocator overhead, geometry and temporary workspace.

| Points per body | Fe 1500 K (ms) | Fe 2400 K (ms) | Two layers 2400 K (ms) | Fe storage (bytes) | Two-layer storage (bytes) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 121 | 142 | 165 | 24000 | 28800 |
| 800 | 493 | 578 | 668 | 96000 | 115200 |
| 3200 | 1946 | 2258 | 2614 | 384000 | 460800 |

Across 12600 points the largest pressure and temperature differences from the corresponding shell samples were 0.000384 Pa and 4.46 × 10⁻¹¹ K. All cold Fe was solid. All hot components were liquid. Total stored volumes and internal energies differed from shell sums by at most 3.34 × 10⁻¹⁶ relative. Cost grew approximately in proportion to the point count. These times exclude the independent three-dimensional gravity and force checks.
