# Surface limits of the condensed mixture

[Scope](https://github.com/marek-hanzal/derivean/issues/468#issuecomment-7682966990) ·
[Component contract](thermodynamics.md) · [Data, equations and experiments](credits.md#surface-limits)

## Which states can be used?

[The scenario](https://github.com/marek-hanzal/derivean/issues/471) chooses
5.97217 × 10²⁴ kg, 30% Fe and 70% Mg₂SiO₄ by mass everywhere. This uses the
present JPL Earth mass scale (±0.00028 × 10²⁴ kg), the proportions in Dou et al.
and one example potential temperature in Nikolaou et al. The uniform mixture
and dry initial state are game assumptions.

- **Boundary.** The vacuum supplies zero normal load at the free face.
  No mass, temperature or vapor inventory belongs to that mathematical face.
- **Reference.** Ask explicitly for `condensedReference` at 0 Pa and 2,400 K.
  Use the unique condensed entropy per kg to construct the initial isentrope.
  This calculation cannot establish the stability of an exposed melt in vacuum.
- **Occupied volume.** Check the pressure and temperature of the actual
  material, including the last finite interior volume. Require a supported
  equilibrium for every positive component, valid phase amounts and both
  balances. Check again from the stored volume and internal energy. A positive
  pressure alone is insufficient. Neither a reference result nor its extensive
  inputs at the hot zero-pressure limit may bypass this check.
- **Failure.** An uncovered phase, missing data or unresolved phase split
  prevents publication. Report the reason, location, composition and inputs.
  Preserve the previous [joint revision](architecture.md#requests-and-publication)
  with every component, energy, momentum and time intact. Never delete the
  layer, charge latent heat, insert a reservoir or alter resolution to pass.

## How much material could the surface approximation affect?

In the spherical, nonrotating hydrostatic limit of [S06](https://github.com/marek-hanzal/derivean/issues/470),
divide the two conservation equations of Zeng and Jacobsen to obtain
`dp/dm = −Gm/(4πr⁴)`. Let `d` be an assumed lower bound on **mean** density.
Then `r ≤ R ≤ B = (3M/(4πd))^(1/3)`. Integrating from enclosed mass `m` to
the surface gives `p ≥ A (1 − (m/M)²)`, with `A = GM²/(8π B⁴)`.
For a trial pressure band from zero to `p*`, set `x = p*/A`. When `0 < x < 1`,

```text
mass fraction inside the band ≤ 1 − √(1 − x) = x / (1 + √(1 − x)).
```

This bound needs no chosen planet radius or surface gravity. As a check,
a uniform sphere of density `d` has central pressure `3A` and exact band
fraction `1 − (1 − x/3)^(3/2)`. The comparison script checks this against the
bound using logarithms to retain small differences. It uses nominal
`G = 6.67430 × 10⁻¹¹ m³ kg⁻¹ s⁻²` (CODATA uncertainty 0.00015 in the mantissa).

The 2,000 kg/m³ condition leaves margin below the liquid silicate density scale
of about 2,434 kg/m³ from de Koker et al. (57.8 ± 0.3 cm³/mol at 3,000 K,
zero pressure, fitted by simulation). S06 must check the condition. Increasing
the assumed floor to 3,000, 5,000 or 7,000 kg/m³ reduces the 100 kPa mass
fraction bound to 1.96, 0.991 or 0.633 parts per million. The corresponding
uniform sphere central pressures span 77–237 GPa. These are comparison scales,
with no upper bound asserted for a compressed planet.

### Pressure choices and energy sensitivity

Run `python3 @simulation/test/thermal-limits/surface_sensitivity.py`.
The table uses `d = 2,000 kg/m³`. Its first three pressure bands use the
sum of two pure-phase pressure scales as a perturbation for separate,
nonreacting liquids. The fourth tests excluding everything below the
standard pressure of the source tables. **None is a universal cutoff.**
The last two columns multiply the mass bound by specific energy scales
at the stated temperature, assuming the entire band has the initial composition.

| K | Fe scale (Pa) | Silicate scale (Pa) | Trial p* (Pa) | Mass fraction ceiling | Mass ceiling (kg) | Condensed heating (J) | Additional conversion (J) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2,300 | 679 | 25 | 704 | 2.37 × 10⁻⁸ | 1.42 × 10¹⁷ | 3.74 × 10²³ | 1.75 × 10²⁴ |
| 2,400 | 1,507 | 73 | 1,579 | 5.31 × 10⁻⁸ | 3.18 × 10¹⁷ | 8.79 × 10²³ | 3.91 × 10²⁴ |
| 2,500 | 3,126 | 193 | 3,319 | 1.12 × 10⁻⁷ | 6.67 × 10¹⁷ | 1.93 × 10²⁴ | 8.17 × 10²⁴ |
| 2,400 | | | 100,000 | 3.37 × 10⁻⁶ | 2.01 × 10¹⁹ | 5.57 × 10²⁵ | 2.47 × 10²⁶ |

The ceilings round upward from the unrounded pressures. At 100 kPa the band
includes at most 6.03 × 10¹⁸ kg Fe and 1.41 × 10¹⁹ kg silicate. Reducing
the total mass by 10% at the same density floor gives a 3.61 × 10⁻⁶ fraction
ceiling. The bound concerns a pressure interval in one state. It cannot
limit cumulative loss as fresh material reaches a surface. A finite cell
intersecting the band can contain much more mass than its intersection.
Report separately the mass of all rejected cells and the actual affected
mass interval if known.

### Reproducing the scales

Use NIST-JANAF at `p° = 100,000 Pa` and the low-pressure, unit-activity limit
of Ewing et al. The tabulated logarithms are base ten. For Fe(g) over pure
liquid Fe at 2,400 K, `p° × 10^(−1.822) = 1,507 Pa` to the shown precision.
At 3,133.345 K the table gives unit bar fugacity. A 100 kPa evidence limit
chosen near 2,400 K would fail to rule out vaporization at higher temperatures.

For an order-of-magnitude silicate check only, take the stoichiometric
products 2 Mg, SiO and 1.5 O₂ per Mg₂SiO₄, each ideal. Mg and O₂ are
elemental reference states here. With `z` the SiO partial pressure divided
by `p°`, the dimensionless pressure product is
`(2z)² z (1.5z)^1.5 = 10^(5.983 − 22.179)` at 2,400 K. The pressure scale is
`4.5 z p°`. Nichols et al. detected Mg and SiO at roughly 1,675–1,875 K,
also atomic oxygen. The restricted products omit dissociation. Nagahara
et al. estimated a 5.2 Pa triple point near 2,163 K from data at
1,400–1,860 °C. Neither experiment measures the hot liquid mixture here.
Hayakawa et al. found that Fe evaporation depends on ambient conditions
and dissolved oxygen. Surface exposure, activities, gas return and cooling
are unknown. No pressure in this comparison supplies a flux or a bound on
the actual mixture vapor pressure.

Use nominal 0.055845 and 0.140691 kg/mol from CIAAW (Fe 55.845 ± 0.002,
Mg 24.305 ± 0.002, Si 28.085 ± 0.001, O 15.999 ± 0.001, rounded molar
mass constant 0.001 kg/mol). At 2,400 K the condensed enthalpy increments
above each solid at 298.15 K are 99.653 and 449.676 kJ/mol. They already
include fusion. Weight the increments per kg by mass to obtain 2.773 MJ/kg.
This independent energy reference serves only to size the inventory.
At 1 bar and densities ≥2,000 kg/m³ at both ends, converting this rise to
internal energy changes it by at most 50 J/kg via the difference in `p v`.

For the separate full-conversion sensitivity the formation enthalpies give
364.641 kJ/mol for Fe (6.53 MJ/kg) and `−168.132 − (−2363.384) = 2195.252`
kJ/mol for the restricted silicate products. Subtract `n R T` for the ideal
products (1 and 4.5 mol respectively, `R ≈ 8.314462618 J/(mol K)`).
Neglect the condensed `p v` term as above. This gives another 12.327 MJ/kg
for complete conversion of the 30/70 band, or 0–41.5 J per kg of the whole
planet if zero to all of the 100 kPa band converted once at 2,400 K in this
approximation. No such transfer occurs in S04. These conditional estimates
carry model error beyond rounding. For example, the old JANAF fusion step
of 71.128 kJ/mol at 2,171 K differs from Richet et al.'s 142 ± 14 kJ/mol
at 2,174 K. Substituting just that difference shifts the condensed scale by
about 0.35 MJ/kg of mixture. It cannot calibrate the actual phase branches.

## Consequences for terrain and profile checks

A small planetary fraction cannot certify a local melt fraction or buoyancy.
On a smooth, stable, reversible condensed branch `dh = v dp` at fixed entropy.
If local density stays ≥2,000 kg/m³, going from 0 to 100 kPa then costs
at most 50 J/kg in enthalpy. As a sensitivity check, assume `|αT| ≤ 1`
and `cₚ ≥ 800 J/(kg K)`. Tilford's gradient `dT/dp = αT/(ρ cₚ)` gives
at most 0.0625 K across that band, or 0.125 K if the heat capacity floor
is halved. For scale, de Koker et al. give liquid silicate expansivity
(121 ± 50) × 10⁻⁶ K⁻¹ at 2,163 K and JANAF gives 46.024 J/(mol K) for
liquid Fe at 2,400 K, about 824 J/(kg K). The inequalities are assumptions
to verify in the mixture. Never integrate this estimate through melting
or replace the exact zero-pressure reference with a different pressure.

The [CPU checks](../@simulation/test/thermal-limits/ThermalLimitsTests.hpp)
require the production component laws and mixture solver. Once integrated,
run `.out/simulation/simulation-tests --only thermalLimits --verbose`
for values and uncovered inputs.

- At 0 and 100 kPa, vary 30/70 to 31/69 and 2,400 to 2,500 K independently.
  One percentage point moves 5.97217 × 10²² kg from silicate to metal in
  the scenario. At 1 bar the table-based heating increment drops from
  126.729 to 126.095 kJ/kg. The comparison uses `ΔU + p ΔV` and cancels
  the energy origins. To estimate the initial isentropic temperature shift,
  divide the entropy difference between the reference and 1 bar at 2,400 K
  by the 1 bar entropy slope over 2,400–2,500 K. This secant estimate
  diagnoses sensitivity only. Stable heating requires `2400 < ΔH/ΔS < 2500` K by
  integration of `dH = T dS`. Report the actual table discrepancy separately.
  The tables supply no uncertainty for a mixture heat capacity.
- Pressures 5–250 GPa with temperatures 2,600–6,000 K probe compression and
  heating over the uniform-sphere scales above. These deliberate trial pairs
  have no assigned depth. Compare masses, both phase volumes, density, energy
  and entropy to the independent sum of the two production laws. Allow 32
  binary64 epsilons of the term magnitude for a few products, sums and a
  division, including cancellation in signed totals. This checks accounting
  only. A successful rejection test still leaves the reported domain uncovered.
- At 9.7 GPa, Presnall and Walter's run 492 puts congruent silicate melting
  at 2,250 °C (2,523 K, run boxes ±30 K and ±0.2 GPa). Require 0 and 0.70 kg
  liquid silicate per kg at 2,400 and 2,650 K. A wrong side here changes the
  entire silicate melt inventory. Above about 10.1 GPa the experiment shows
  incongruent melting. This bracket cannot be carried into the deep interior.
  The Fe comparison reports departures from Jackson et al.'s melting points
  at 20 ± 0.5, 37 ± 3, 50 ± 3 and 82 ± 5 GPa. Those pressures include
  an assumed half thermal-pressure correction. A departure beyond the quoted
  temperature uncertainty requires checking whether the local phase or
  buoyancy changes. Check for reuse in calibration before calling any
  comparison independent validation.

S06 and S07 must still solve for actual pressures, isentropic temperatures,
phase amounts and geometry together. Check the full traversed intervals,
including both sides of branch changes and any gaps between samples.
Recompute the finite volumes from the stored 3D inventory. A crossing
that changes melt or reverses a density contrast matters even when global
energy agrees. Neither these probes nor a forward and inverse round trip
establishes coverage of the planet.
