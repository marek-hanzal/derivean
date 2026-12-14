# Physical evidence for the hydrostatic controls

[Scope and equations](credits.md#hydrostatic-equilibrium) · [Laboratory sources](credits.md#hydrostatic-material-checks) · [Numerical controls](credits.md#hydrostatic-controls)

## What the comparison can establish

The [S06](https://github.com/marek-hanzal/derivean/issues/470) controls compare [spherical equilibria](hydrostatic.md#physical-scope) at 10²² kg with prescribed temperature and composition by enclosed mass fraction q. They describe neither the heating path nor the heat required to move a body between states. The [outward integration](hydrostatic-reference.md#material-profiles) and the inward sweep share [the Fe model](iron.md). Refinement tests the integration. A separate comparison with experiments tests the material.

Use the [reference study](hydrostatic-reference.md#reproduction-and-cost) at 1024 steps per region. The 2400 K pure Fe body has a 27.83 km larger radius than the 1500 K body. Its central pressure is lower by 534 MPa and its central density by 804 kg/m³. No measurement here determines the radius or central pressure of either body. Bower et al. Figure 10 distinguishes a contracting silicate surface from an atmosphere extending to 10 mbar. Their fixed Earth core and mantle evolution cannot validate either Fe isotherm. The radial boundary, the radius of a sphere of equal occupied volume and the [local 3D surface](hydrostatic-rendering.md#three-different-distances) are separate observables.

## Material at low pressure

Use `evaluateAtPressureAndTemperature` on 1 kg of pure Fe at 100 kPa with `occupiedVolume`. The original furnace pressures are not specified to this precision. Varying the probe from 10 kPa to 1 MPa changes either computed density by less than 0.13 kg/m³.

In the [radial refinement](hydrostatic.md#material-refinement) with four shells the last Fe samples are at 757 and 645 MPa, far above this range. At 4096 shells both fall below 1 MPa. Dividing the last shell mass by its occupied volume then gives 7479.57 and 6577.57 kg/m³, within 0.09 kg/m³ of the respective 100 kPa probes. The zero-pressure face supplies no density sample.

| Fe comparison | Data-derived density (kg/m³) | S04 (kg/m³) | (S04 − data) / data |
| --- | ---: | ---: | ---: |
| 1500 K, Seki and Nagata, Table 1 interpolation | 7491.60 | 7479.51 | −0.16% |
| 1500 K, same study, equation 3 | 7477.79 | 7479.51 | +0.023% |
| 2400 K, Kirshenbaum and Cahill fit | 6517.08 | 6577.49 | +0.93% |
| 2400 K, Assael et al. equation 2 | 6489.55 | 6577.49 | +1.36% |

- **Solid.** Interpolate the γ-Fe cell edge linearly between 0.36681 nm at 1452.0 K and 0.36761 nm at 1549.7 K. This gives 0.36720304 nm. Equation 3 for 1183–1550 K gives `0.35519 + 8.1593 × 10⁻⁶ T` nm, or 0.36742895 nm. Convert either edge a in metres using four atoms per face-centred cubic cell, `ρ = 4 × 0.055845 / (6.02214076 × 10²³ a³)`. The reported ±0.00001 nm cell uncertainty alone corresponds to about ±0.61 kg/m³. The 13.81 kg/m³ discrepancy between these two estimates exceeds that scale. Keep both. The table brackets 1500 K with two nearby fixed-temperature measurements. Neither estimate has a reported uncertainty at 1500 K.
- **Liquid.** The immersed-sinker fit gives `1000 (8.523 − 0.0008358 T)` kg/m³ from melting to 2500 K. Assael et al. Table 2 lists 0.05% uncertainty for that series, with no uncertainty for the interpolated fit. The assessed correlation `7034.96 − 0.926 (T − 1811)` kg/m³ covers 1809–2480 K. S04 exceeds its estimated ±0.8% absolute uncertainty (about 52 kg/m³). Assael et al. include the sinker series and Lucas (1972). The latter also enters the original liquid calibration through Anderson and Ahrens. Treat the compilation as a cross-check. Seki and Nagata and the sinker experiment are separate from the reported calibration series. Neither supplied S04 parameters.
- **Heating at fixed pressure.** JANAF Fe-007 puts 1500 K in γ-Fe and 2400 K above fusion at 1809 K. Its enthalpy increment is `(99.653 − 45.643) / 0.055845 = 967.14` kJ/kg. The S04 difference of `U + pV` for one kilogram gives 1003.08 kJ/kg (+3.72%). This includes fusion once and cancels energy offsets. The table supplies no row uncertainties.

These data support the direction and scale of the low-pressure density change. The two individual studies give a drop of 974.52 kg/m³ using the table interpolation, against 902.02 kg/m³ in S04. We lack independent density data spanning both isotherms through their central pressures.

## Sensitivity and the interface

As a sensitivity calculation only, suppose the same density ratio `s = data / S04` applied at every q. With fixed mass and the same normalized profile, volumes scale as 1/s, radii as s^(−1/3) and pressure as s^(4/3) from `dp/dm = −Gm/(4πr⁴)`. Apply these factors to the unrounded reference results. The interpolated solid and sinker ratios shift the radii by −0.37 and +2.18 km and the central pressures by +8.1 and −39.5 MPa, respectively. This diagnostic ignores the material response to the new pressure. It supplies neither an error bound nor a replacement state.

At 2400 K the layered control places 5 × 10²¹ kg of Fe inside q = 0.5 and 5 × 10²¹ kg of a 30/70 Fe/Mg₂SiO₄ mixture by mass outside. The outer radius is 818677.26 m. At the computed interface (561022 m, 830.335 MPa) the densities on the two sides are 6674.21 and 3270.53 kg/m³. The composition jump is prescribed. There is no experimental interface radius here.

For a separate low-pressure check of the outer material, Shuseki et al. measured **pure** liquid Mg₂SiO₄ in 2 atm dry air. Their fit spans 1495–2270 °C. At 2400 K, `2911 − 0.13 (2400 − 273.15)` gives 2634.51 kg/m³ with a 3% density error, against 2584.99 kg/m³ at 202650 Pa in S04. Combining the two pure-liquid fits using `1 / (0.3/6517.08 + 0.7/2634.5095)` gives 3207.83 kg/m³ against 3160.51 kg/m³ in S04 at 202650 Pa. This estimate neglects the small pressure mismatch and assumes [additive volumes](mixture.md). It cannot test that assumption, reactions or high-pressure phase boundaries.

## Coexistence at 10 GPa

The separate [constrained](hydrostatic-material.md#controls) and [unconstrained](hydrostatic-reference.md#rejection-and-multiple-equilibria) single-shell checks use the S04 melting temperature of 2145.65 K at 10 GPa. In [Ezenwa and Fei, Table S1](credits.md#pure-iron-equilibrium), the last solid (W119, 1933 K) and first liquid (W124, 1973 K) give 1953 ± 20 K by midpoint and half-width. The model crossing is 193 K higher. Evaluate pure Fe at 10 GPa and the two run temperatures, then at 2053 K (W137, liquid). S04 returns solid in all three cases. This [known discrepancy](iron.md#the-unresolved-cooling-interval) limits the physical interpretation of the coexistence and rejection checks. All three 10²² kg profiles stay below 4 GPa, outside this experiment’s pressure range.

## Unresolved surface band

The [occupied-volume limits](thermal-limits.md#which-states-can-be-used) apply to every representative material state. A finite layer can straddle the lower limit. For each computed spherical radius R, substitute `B = R` in the [mass bound](thermal-limits.md#how-much-material-could-the-surface-approximation-affect). Use the Fe screening pressure `100000 × 10^(log₁₀ Kf)` Pa from JANAF Fe-008. The values −6.816 and −1.822 give 0.01528 and 1506.61 Pa respectively. At 2400 K the [silicate limit](forsterite.md#range-and-purpose) is lower. The mean densities of the cold, hot and layered controls are 7578, 6719 and 4351 kg/m³.

| Control | Mass fraction ceiling at the Fe screen | Ceiling at 100 kPa |
| --- | ---: | ---: |
| Solid Fe | 6.17 × 10⁻¹² | 4.04 × 10⁻⁵ |
| Liquid Fe | 7.14 × 10⁻⁷ | 4.74 × 10⁻⁵ |
| Two compositions | 1.28 × 10⁻⁶ | 8.46 × 10⁻⁵ |

These conditional ceilings round upward. They apply to the spherical hydrostatic relation with the stated radii, assuming it holds through the unresolved band. They give no vapor flux or guarantee of stability in vacuum. No layer is removed. An unsupported occupied state still rejects initialization. The [S04 calibration limits](https://github.com/marek-hanzal/derivean/issues/468) remain relevant when the [actual scenario](https://github.com/marek-hanzal/derivean/issues/471) supplies its own mass and thermal history.
