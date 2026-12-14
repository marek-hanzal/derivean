# Physical inputs at year zero

[Scenario and comparisons](credits.md#initial-thermal-state) · [Component laws](thermodynamics.md) · [Hydrostatic equilibrium](hydrostatic.md)

## Inventory and thermal condition

[Year zero](https://github.com/marek-hanzal/derivean/issues/471) starts with one assembled, dry, nonrotating body at rest. The 4.568 billion years of subsequent evolution specify no accretion history. The initial metal remains dispersed so its mechanical separation can be studied. In [Johansen et al.](credits.md#initial-thermal-state), §3 and Fig. 6, the growing Earth analogue differentiates during accretion and reaches 0.6 Earth masses before a later impact. That mass depends on their growth history. Neither that history nor a pre-existing core enters this scenario.

| Input | Value in the reference calculation | What supports it |
| --- | ---: | --- |
| Total mass M | 5.97217 × 10²⁴ kg | [JPL](credits.md#planetary-astronomy-tidal-spin-evolution--insolation), Earth, Mass, reference H. Present-day estimate derived from the gravitational parameter and G. The table quotes ±0.00028 × 10²⁴ kg. |
| Fe and bulk Mg₂SiO₄ mass fractions | 0.30 and 0.70 | [Dou et al.](credits.md#surface-limits), §2.1, prescribe this ratio in differentiated impact models. Their separate layer entropies use M-ANEOS. Here both materials have the same spatial distribution. |
| Potential temperature | 2400 K | [Nikolaou et al.](credits.md#silicate-thermodynamics), Fig. 1, illustrate this adiabat. Their Table 1 starts at 4000 K with H₂O and CO₂. We choose the lower example to start with both condensed components molten at the reference. |
| Reference pressure | 0 Pa | The free face carries zero load in [S06](hydrostatic.md). We use the same pressure for the mathematical condensed reference. |

The ratio, thermal condition and dry start are choices without statistical error bars. JPL's uncertainty concerns the present mass scale only. For enclosed mass fraction `q = m/M`, assign `M wᵢ Δq` kg of each component i to a shell of width Δq. The inventory products are **1.791651 × 10²⁴ kg Fe** and **4.180519 × 10²⁴ kg Mg₂SiO₄**. The extra digits check arithmetic. Densities, volume shares, phases, radius and eventual segregation remain outputs.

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
| 2400 | 1506.61 | 124.87 | 3.03 × 10¹⁷ |
| 2500 | 3126.08 | 367.42 | 6.28 × 10¹⁷ |

Use `10⁵ × 10^(log₁₀ Kf)` Pa with [JANAF Fe-008](credits.md#surface-limits) values −1.822 and −1.505. For [Stewart et al.](credits.md#condensed-magnesium-silicate) interpolate log pressure against reciprocal temperature between 55.3708 Pa at 2389.37 K and 222.710 Pa at 2518.72 K, then double the pressure per S04. The factor of two is a model margin. Requiring both screens gives the larger pressure at a given T. These thresholds supply no equilibrium vapor pressure for a reacting mixture.

The last column uses the [spherical pressure-band inequality](thermal-limits.md#how-much-material-could-the-surface-approximation-affect) at the reference mass, conditional on mean density ≥2000 kg/m³. With `A = 1.48734635 × 10¹⁰ Pa`, set `x = p*/A` for the stated fixed band edge and round `M x/(1 + √(1 − x))` upward. The wider 100 kPa band gives 2.01 × 10¹⁹ kg. A varying temperature requires rechecking local limits. A finite shell can intersect such a band even with a supported midpoint. Report unresolved sub-shell mass separately from any rejected occupied volumes. No vapor flow or surface mass removal is modeled.

**Interior.** Intersect the actual law domains for all positive masses. [Fe](iron.md#domain) stops at 208.1 GPa and at the smaller of 6000 K and `2500 K + 50 K/GPa × p`, subject to its vapor screen. [Mg₂SiO₄](forsterite.md#range-and-purpose) requires 10.4 Pa to 170 GPa and 1000–6000 K, further restricted by vapor and the 58.4 cm³/mol expansion limit. Thus 2500 K already reaches the Fe reference ceiling. Check the center as well as each occupied sample. A valid midpoint leaves the center untested. An unresolved triple point or a missing branch must remain visible.

The silicate fit continues beyond the 136 GPa comparison into an assumed high-pressure regime. At 136 GPa S04 gives about 4700 K for onset while [Yao, Figs. 5.2 and 5.7](credits.md#condensed-magnesium-silicate) obtains 5420 ± 180 K for the MgO–MgSiO₃ eutectic. This is a model comparison with shared inputs. It leaves even the presence of melt uncertain near onset. [Iron measurements](iron.md#density-and-caloric-checks) also leave high-pressure liquid energy and the sign of small density contrasts unresolved. Convergence tests consistency within these laws. See [S04](https://github.com/marek-hanzal/derivean/issues/468) for the calibration scope.

## From reference to inventory

At unchanged resolution vary one input at a time. Changing 30/70 to 31/69 transfers 5.97217 × 10²² kg from silicate to Fe in the reference inventory. Raising potential temperature by 100 K leaves both masses unchanged. Multiplying M by 0.90 at fixed composition gives 1.6124859 × 10²⁴ kg Fe and 3.7624671 × 10²⁴ kg silicate at unchanged s₀. These are sensitivity tests. Compare volume, equivalent radius, central pressure, phase profiles and energy after solving each body.

Use the [verified 3D inventory](hydrostatic-graph.md) to sum component kilograms and signed internal joules at the actual compression. The reference u times M would omit compression and phase changes. Keep gravitational energy from [the 3D field](gravity.md) separate and require zero initial momentum at each point. No accretion heating is added. A subsequent spatial rearrangement must preserve component totals without supplying heat. It can change local equilibrium, geometry and gravitational energy. The initial entropy is a construction constraint only.

## Optical comparison

Use a [grey body](credits.md#thermal-surface-rendering) with dimensionless emissivity 0.5 for the test views. This is a display assumption for the unresolved mixture. At fixed local temperature the emitted spectral radiance scales as `ε Bλ(T)`. Varying ε alone from 0.5 to 0.25 or 1 halves or doubles the emitted term before exposure and tone mapping. Keep exposure fixed across thermal variants. No inferred emissivity, heat loss or phase change enters the stored state.
