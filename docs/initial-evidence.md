# Physical inputs at year zero

[Scenario inputs](initial-planet.md) · [Sources](credits.md#initial-thermal-state) · [Component laws](thermodynamics.md) · [Hydrostatic equilibrium](hydrostatic.md)

## Inventory and thermal condition

[The year-zero scenario](https://github.com/marek-hanzal/derivean/issues/471) starts with one assembled, dry, nonrotating body at rest. Its [default mass](../@simulation/src/initial-planet/schema/Parameters.hpp) is **M = 0.85 M⊕**. This choice keeps the composition and temperature controls within the [silicate pressure limit](#pressure-coverage). The solver never adjusts the requested mass to meet that limit.

The 4.568 billion years of subsequent evolution specify no accretion history. The initial metal remains dispersed so its mechanical separation can be studied. In [Johansen et al.](credits.md#initial-thermal-state), §3 and Fig. 6, the growing Earth analogue differentiates during accretion and reaches 0.6 Earth masses before a later impact. That mass depends on their growth history. Neither that history nor a pre-existing core enters this scenario.

| Input | Default | What supports it |
| --- | ---: | --- |
| Total mass M | 5.0763445 × 10²⁴ kg | [JPL](credits.md#planetary-astronomy-tidal-spin-evolution--insolation), Earth, Mass, reference H, gives (5.97217 ± 0.00028) × 10²⁴ kg from the present gravitational parameter and G. Use the central value for M⊕. |
| Fe and bulk Mg₂SiO₄ mass fractions | 0.30 and 0.70 | [Dou et al.](credits.md#surface-limits), §2.1, prescribe this ratio in differentiated impact models. Their separate layer entropies use M-ANEOS. Here both materials have the same spatial distribution. |
| Potential temperature | 2400 K | [Nikolaou et al.](credits.md#silicate-thermodynamics), Fig. 1, illustrate this adiabat. Their Table 1 starts at 4000 K with H₂O and CO₂. We choose the lower example to start with both condensed components molten at the reference. |
| Reference pressure | 0 Pa | The free face carries zero load in [S06](hydrostatic.md). We use the same pressure for the mathematical condensed reference. |

The mass factor, composition, thermal condition and dry start are choices without statistical error bars. JPL's uncertainty concerns the present mass scale only. For enclosed mass fraction `q = m/M`, assign `M wᵢ Δq` kg of each component i to a shell of width Δq. The inventory products are **1.52290335 × 10²⁴ kg Fe** and **3.55344115 × 10²⁴ kg Mg₂SiO₄**. The extra digits check arithmetic. Densities, volume shares, phases, radius and eventual segregation remain outputs.

The two inventories fix the atomic Mg/Si ratio at 2 and bind all oxygen in the silicate inventory. Using the [S04 atomic weights](credits.md#condensed-magnesium-silicate), the Mg, Si and O percentages of the body are `70 × (2 × 24.3050, 28.0855, 4 × 15.9994) / 140.6931`, or 24.19%, 13.97% and 31.84%. These are already included in the silicate kilograms. The model omits FeO in silicates, Fe–Ni alloys, dissolved light elements in metal, sulfur, Ca, Al, volatiles and oxidation or reduction between inventories.

[Wang et al.](credits.md#initial-thermal-state), Table 1, estimate 15.1 ± 0.2%, 16.0 ± 0.8% and 30.8 ± 0.7% respectively in today's bulk Earth. They give 31.2 ± 1.0% for all elemental Fe, including Fe in the mantle. Their core contains 82.8 ± 2.9% Fe by mass and accounts for 32.5 ± 0.3% of the planet (Fig. 5). None of these determines a pure-metal mass fraction or a future core size here.

## Constant entropy through melting

Assume reversible adiabatic compression of a fixed composition for initialization. [S04](mixture.md) treats the two components as immiscible, nonreacting and at common pressure p and temperature T, with no interfacial or excess mixing terms. Use the same specific energy and entropy origins at every pressure. [Fe](iron.md#one-potential-per-branch) retains the phase offsets of [Dorogokupets et al.](credits.md#pure-iron-equilibrium), Table 1. Their equation 22 adds `−2.12 R (T − 1811 K)` to the liquid molar free energy, hence `+2.12 R` to liquid molar entropy. [Mg₂SiO₄](forsterite.md#common-potential) has zero crystal U and S at 0 Pa and 2163 K, with liquid offsets 142000 J/mol and 142000/2163 J/(mol K). This transfers [Richet et al.'s](credits.md#condensed-magnesium-silicate) 142 ± 14 kJ/mol at 2174 K over 11 K. Shifting all branches of one component by the same entropy constant shifts both sides of the entropy constraint equally.

[Benjelloun, equations 22–27](credits.md#equilibrium-of-condensed-mixtures) give the extensive balances. For mass fractions wᵢ, let `v = Σ wᵢ vᵢ`, `u = Σ wᵢ uᵢ`, `s = Σ wᵢ sᵢ` and `ρ = 1/v` in m³/kg, J/kg, J/(kg K) and kg/m³ respectively. Evaluate the unique condensed reference once to obtain s₀. A reference with unresolved endpoints needs another physical constraint. Reject it if that constraint is absent. At each trial pressure solve `s(p,T) = s₀` with the occupied laws.

On differentiable single-phase branches, the Gibbs differential `dg = v dp − s dT` gives `(∂s/∂p)ₜ = −(∂v/∂T)ₚ`. With `cₚ = T (∂s/∂T)ₚ` and `α = (∂v/∂T)ₚ / v`, [equations 31–35](credits.md#equilibrium-of-condensed-mixtures) give

```text
cₚ = Σ wᵢ cₚᵢ                         [J/(kg K)]
α  = Σ wᵢ vᵢ αᵢ / v                   [1/K]
ds = (cₚ/T) dT − α v dp
(dT/dp)ₛ = α T / (ρ cₚ)               [K/Pa]
```

This checks [Nikolaou et al., equation 2](credits.md#silicate-thermodynamics) with local mixture derivatives. A gradient per GPa is 10⁹ times the SI gradient. A phase boundary requires the actual equilibrium endpoints.

At a reversible jump in component j, equality of Gibbs energy at the same p and T gives `Δhⱼ = T Δsⱼ`. Write s⁻ for the mixture entropy with j at its lower endpoint, including every other component at that same p and T. With one positive entropy jump, the upper endpoint's **mass share within j** is

```text
x = (s₀ − s⁻)/(wⱼ Δsⱼ)                 for s⁻ ≤ s₀ ≤ s⁻ + wⱼ Δsⱼ
fⱼ = (1 − x) fⱼ⁻ + x fⱼ⁺               liquid mass fraction within j
Δu = wⱼ x (T Δsⱼ − p Δvⱼ)             J/kg of mixture above the lower endpoint
```

[Benjelloun, equations 41–44](credits.md#equilibrium-of-condensed-mixtures) supply the two-portion balance. For pure solid to pure liquid, fⱼ = x. This recovers the form of [Nicholls et al., equation 1](credits.md#initial-thermal-state) for one isothermal jump. SPIDER's interpolation across a mantle melting interval supplies no per-component fractions here. In [incongruent silicate melting](forsterite.md#incongruent-melting) the upper endpoint can retain periclase. For a solid transition both f values can be zero. On a continuous partial-melt branch the component already determines fⱼ. Weight the actual volumes and energies once, including transition energy. The bulk liquid mass fraction is Σ wᵢ fᵢ. The liquid volume fraction uses the sum of liquid volumes divided by total occupied volume.

With several independent positive jumps, one entropy equation fixes every split only at the two joint extremes. An interior target leaves multiple allocations. A zero entropy jump cannot resolve its own split. Reject unresolved cases without publishing any component.

For the [S04 analytic control](mixture.md#independent-checks), 1 kg at 100 MPa and 1800 K absorbs 400000 J on complete melting. Adding `400000/(4 × 1800)` J/(kg K) to the solid entropy selects 25% liquid by mass. The volume is `300 + 0.25 × 50 = 312.5` cm³, including 87.5 cm³ of liquid. The internal energy increases by `0.25 × (400000 − 10⁸ × 50 × 10⁻⁶) = 98750` J. Pressure and temperature alone leave this test state ambiguous.

## Independent checks on the inputs

Run `mise run test-integration --only thermalLimits`, then `.out/simulation/simulation-tests --only thermalLimits --verbose`. These one-kilogram S04 probes separate the thermal input from the pressure profile. Both components are liquid at the following condensed references.

| Fe mass fraction | Potential temperature (K) | s₀ (J/(kg K)) | Reference density (kg/m³) | Reference u (J/kg) |
| ---: | ---: | ---: | ---: | ---: |
| 0.30 | 2400 | 1064.179581 | 3160.485 | 1585639.21 |
| 0.31 | 2400 | 1078.063199 | 3184.116 | 1591093.99 |
| 0.30 | 2500 | 1127.598455 | 3135.411 | 1741003.29 |

For a separate entropy check at 100000 Pa, subtract the 2400 K rows of [JANAF Fe-007 and Mg-030](credits.md#surface-limits) from the 2500 K rows. This cancels the entropy origins. The pure liquids give 1.879 and 8.369 J/(mol K). Using the molar masses of the [independent heating comparison](thermal-limits.md#heating-at-100-kpa), `0.30 × 1.879/0.055845 + 0.70 × 8.369/0.140691` gives 51.7335 J/(kg K). Using S04's 0.1406931 kg/mol changes this by less than 0.001 J/(kg K). S04 gives `1127.595877 − 1064.177095 = 63.418782` J/(kg K), **22.6% higher**. This changes the entropy response to heating and therefore the inferred temperature profile. JANAF supplies no row uncertainties. The comparison shares the additive assumption and supplies no direct entropy measurement for compressed mixtures.

## Where the material laws apply

**Free surface.** The vacuum face carries no material. At zero pressure `condensedReference` is a mathematical evaluation only. At positive pressure require every occupied component to pass its own limits, including after recovery from the stored volume and internal energy. The following pressures are isothermal checks of the [Fe](iron.md#domain) and [silicate](forsterite.md#range-and-purpose) vapor screens.

| Temperature (K) | Fe (Pa) | Mg₂SiO₄ (Pa) | Conditional mass ceiling below the larger pressure (kg) |
| ---: | ---: | ---: | ---: |
| 2400 | 1506.61 | 124.87 | 2.87 × 10¹⁷ |
| 2500 | 3126.08 | 367.42 | 5.95 × 10¹⁷ |

Use `10⁵ × 10^(log₁₀ Kf)` Pa with [JANAF Fe-008](credits.md#surface-limits) values −1.822 and −1.505. For [Stewart et al.](credits.md#condensed-magnesium-silicate) interpolate log pressure against reciprocal temperature between 55.3708 Pa at 2389.37 K and 222.710 Pa at 2518.72 K, then double the pressure per S04. The factor of two is a model margin. Requiring both screens gives the larger pressure at a given T. These thresholds supply no equilibrium vapor pressure for a reacting mixture.

The last column uses the [spherical pressure-band inequality](thermal-limits.md#how-much-material-could-the-surface-approximation-affect) at M = 0.85 M⊕, conditional on mean density ≥2000 kg/m³. The four-shell calculation at this mass gives 4857 kg/m³ from total mass and occupied volume. With `A = 1.33462133 × 10¹⁰ Pa`, set `x = p*/A` for the stated fixed band edge and round `M x/(1 + √(1 − x))` upward. The wider 100 kPa band gives 1.91 × 10¹⁹ kg. A varying temperature requires rechecking local limits. A finite shell can intersect such a band even with a supported midpoint. Report unresolved sub-shell mass separately from any rejected occupied volumes. No vapor flow or surface mass removal is modeled.

**Interior.** Intersect the actual law domains for all positive masses. [Fe](iron.md#domain) stops at 208.1 GPa and at the smaller of 6000 K and `2500 K + 50 K/GPa × p`, subject to its vapor screen. [Mg₂SiO₄](forsterite.md#range-and-purpose) requires 10.4 Pa to 170 GPa and 1000–6000 K, further restricted by vapor and the 58.4 cm³/mol expansion limit. Thus 2500 K already reaches the Fe reference ceiling. Check the center as well as each occupied sample. A valid midpoint leaves the center untested. An unresolved triple point or a missing branch must remain visible.

In [Baron et al., Table S1](credits.md#condensed-magnesium-silicate), the two runs withheld from the silicate fit test the MgO–MgSiO₃ eutectic. MB_E32 at 99.1 GPa gives 4072 ± 130 K against 4154 K calculated. MB_E33_A at 69.8 GPa gives 3637 ± 112 K against 3836 K, outside that interval. Their temperature errors include spectral fitting and scatter over the plateau. The test samples contain 42 mol% SiO₂ in oxide equivalents, compared with 33⅓% for bulk Mg₂SiO₄. A common binary eutectic permits an onset comparison when both compositions cross it. The amounts of residual solid can differ.

The silicate fit continues beyond the 136 GPa comparison into an assumed high-pressure regime. At 136 GPa S04 gives about 4700 K for onset while [Yao, Figs. 5.2 and 5.7](credits.md#condensed-magnesium-silicate) obtains 5420 ± 180 K for the MgO–MgSiO₃ eutectic. This is a model comparison with shared inputs. It leaves even the presence of melt uncertain near onset. [Iron measurements](iron.md#density-and-caloric-checks) also leave high-pressure liquid energy and the sign of small density contrasts unresolved. Convergence tests consistency within these laws. See [S04](https://github.com/marek-hanzal/derivean/issues/468) for the calibration scope.

## Pressure coverage

The [independent radial integration](initial-reference.md) at N = 256 gives a central pressure of 160.08 GPa at the default inputs. Changing only the composition to 31/69 by mass gives 161.94 GPa. Raising only the potential temperature to 2500 K gives 158.57 GPa. The highest of these pressures lies 8.06 GPa below the 170 GPa limit. At **0.88 M⊕**, used only for comparison, the same three cases leave a minimum margin of 2.82 GPa.

These margins describe model coverage. At M, 30/70 and 2400 K about 4.93% of the mass (2.50 × 10²³ kg) still lies at pressures above 136 GPa and depends on the assumed continuation of the silicate fit.

Run `mise run test-engine` and `.out/engine/derivean-engine-tests --initial-planet 4 1` for the [selected grid](initial-graph.md) and its controls. The 800-point calculation at the default mass gives 155.52 GPa at the center. Its innermost and outermost occupied midpoints give 148.54 GPa at 4967 K and 27.25 GPa at 3206 K respectively. The four shells leave the thin surface band unresolved. Refining to eight shells raises the central pressure to 158.58 GPa. The differences from the independent result estimate radial discretization error under the same material laws.

## Pressure beyond the fit

At the original mass of **1 M⊕** the [hydrostatic iteration](initial-planet.md) rejects the central shell before a verified profile exists. In the rejection control `.out/engine/derivean-engine-tests --initial-reference 4 1 1` the fifth sweep requests 171.636 GPa at q = 1/128. Its 9.332 × 10²² kg describe the entire shell. The mass beyond 170 GPa in a converged body remains unknown.

A change to the pressure ceiling alone would extend the [compression fit](forsterite.md#compression-and-expansion) and deep phase boundaries beyond their last fitting constraints. As a sensitivity calculation only, solve the [residual periclase](forsterite.md#incongruent-melting) minimum over 0 ≤ y ≤ 1 and then the equality of its Gibbs energy with the post-perovskite and periclase assemblage. Bisect in 4000–6000 K. The onset changes from 5477.62 K at 170 GPa to a formal 5957.93 K at 190 GPa. At 6000 K bisecting in 190–195 GPa places the equality near 191.761 GPa. Above that crossing the onset leaves the temperature bracket. The fully liquid boundary `L(p)` reaches 6000 K already at 177.058 GPa and would give 6103.34 K at 190 GPa. Only the 170 GPa endpoint lies in S04. The other results demonstrate sensitivity to extrapolation.

[Mosenfelder et al.](credits.md#initial-thermal-state) report a forsterite shock at 188.5 ± 2.0 GPa. Table 1 infers melting from the shock response and supplies no measured equilibrium temperature there. [Root et al.](credits.md#initial-thermal-state) show that even above 200 GPa, pressure and density along the shock path can agree with both Mg₂SiO₄ liquid and a mixture of liquid and solid MgO. Neither path validates equilibrium entropy, a phase fraction or an adiabat for our undifferentiated body.

## A check at silicate coexistence

Keep the default inputs and angular resolution and refine to eight radial shells with `.out/engine/derivean-engine-tests --initial-reference 8 1`. The [point check](../@engine/test/initial-planet/InspectPoints.cpp) reads the recovered state of point 0 at q = 1/1024. Take its pressure 156.797614142 GPa as the independent variable. This checks local phase allocation separately from the pressure calculation.

1. For the [silicate potentials](forsterite.md#common-potential) use the pressure integrals of the fitted powers. At each trial temperature minimize in y as above by bisecting the derivative. Equality of the two potentials gives 5161.933265 K and y = 0.511626 mol of residual MgO per mole in the upper state. The lower state is solid. The upper one is only 0.853434 liquid by mass.
2. On the [liquid Fe branch](iron.md#one-potential-per-branch) differentiate the scalar molar Helmholtz energy numerically. Bisect in 4–8.7 cm³/mol to solve `∂F/∂V = −1000 p` with F in J/mol, V in cm³/mol and p in GPa. The root is 5.097996 cm³/mol before the [compression correction](iron.md#compressed-liquid). The correction changes volume and energy while leaving entropy unchanged. Use `−∂F/∂T` at fixed volume for entropy. Use `(4 D(h) − D(2h))/3` with `D(h) = [F(z+h) − F(z−h)]/(2h)` to cancel the quadratic step error. Halve the steps of 0.002 cm³/mol and 0.2 K twice. Sixty bisections per root suffice to reach binary64 spacing. The computed liquid fraction within the silicate changes by less than 10⁻⁹ and mixture u by less than 0.001 J/kg.
3. Fe and solid silicate give 2084.89796 and 372.68960 J/(kg K). Thus s⁻ = 886.35211 J/(kg K). The silicate entropy jump is 384.58621 J/(kg K). With s₀ = 1064.179581 J/(kg K), the [entropy balance](#constant-entropy-through-melting) gives x = 0.660552. The liquid mass fraction is **0.563738 within the silicate** and **0.694617 in the mixture** because all Fe is liquid. The liquid fraction of silicate volume is 0.572589 after subtracting the periclase volume.
4. The silicate specific volume jump is 9.12997 × 10⁻⁶ m³/kg. Weighting `T Δs − p Δv` by 0.70 x adds 256000.49 J/kg of mixture to the lower state. Summing the two component energies and volumes gives 7089751.65 J/kg and 6196.23142 kg/m³. The recovered point matches both and the silicate fractions to the digits shown. This verifies the calculation under S04. The high-pressure caveats above still apply.

## From reference to inventory

Vary one default input at a time at unchanged resolution. Changing 30/70 to 31/69 transfers 5.0763445 × 10²² kg from silicate to Fe in the prescribed inventory. Raising potential temperature by 100 K leaves both masses unchanged. Reducing M by 10% gives 0.765 M⊕ with 1.370613015 × 10²⁴ kg Fe and 3.198097035 × 10²⁴ kg silicate at unchanged s₀. Compare volume, equivalent radius, central pressure, phase profiles and energy after solving each body.

Use the [verified 3D inventory](hydrostatic-graph.md) to sum component kilograms and signed internal joules at the actual compression. The reference u times M would omit compression and phase changes. Keep gravitational energy from [the 3D field](gravity.md) separate and require zero initial momentum at each point. No accretion heating is added. A subsequent spatial rearrangement must preserve component totals without supplying heat. It can change local equilibrium, geometry and gravitational energy. The initial entropy is a construction constraint only.

## Optical comparison

Use a [grey body](credits.md#thermal-surface-rendering) with dimensionless emissivity 0.5 for the test views. This is a display assumption for the unresolved mixture. At fixed local temperature the emitted spectral radiance scales as `ε Bλ(T)`. Varying ε alone from 0.5 to 0.2 or 0.8 scales the emitted term by 0.4 or 1.6 before exposure and tone mapping. Keep exposure fixed across thermal variants. No inferred emissivity, heat loss or phase change enters the stored state.
