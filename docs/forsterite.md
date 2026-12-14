# Condensed Mg₂SiO₄

[The component law](../@simulation/src/forsterite/fn/ForsteriteLaw.cpp) represents dry bulk Mg₂SiO₄. A kilogram stays a kilogram of the same inventory through every change. Only solid and liquid masses and volumes leave the law alongside energy and entropy. The [component contract](thermodynamics.md#component-contract) supplies the common pressure and temperature. There is no exchange of MgO with another parcel, iron in solution, phase memory, gas reservoir or kinetic delay.

## Range and purpose

The [sources and locators](credits.md#condensed-magnesium-silicate) constrain different parts of this game approximation. The mathematical domain is broader than any one experiment. The law rejects inputs outside it.

- An occupied point requires 10.4 Pa to 170 GPa and at least 1000 K. The inclusive upper temperature is the least of 6000 K, the liquid expansion limit of 58.4 cm³/mol and the vapor guard below. The expansion bound uses the fully liquid isobar. The cold cut follows the lower limit of the crystal simulations. Cooling below it needs another assessment.
- For the explicit condensed reference at 0 Pa allow 1000–3000 K. At 2400 K the unique liquid gives 2584.96 kg/m³, 1421995.82 J/kg and 647.6710 J/(kg K). Weight the entropy by 0.7 and add 0.3 times the Fe value for [S07](https://github.com/marek-hanzal/derivean/issues/471). This datum cannot be published as occupied matter. Both component queries reject a nonzero reference pressure as `invalidInput`. Use `occupiedVolume` for positive pressures.
- Nagahara's Knudsen range ends at 1860 °C. Its inferred triple point is 5.2 Pa at 1890 °C. Use 2163 K rounded, then interpolate inverse temperature against log vapor pressure from the selected ANEOS rows. The hot boundary requires twice the pure model pressure, an explicit exclusion margin for uncertain vapor chemistry. Below the triple point retain the same 10.4 Pa floor. This deliberately excludes some cold tenuous states. No phase balance with vacuum is asserted.
- At 2400 and 2500 K the resulting pressure floors are 124.87 and 367.42 Pa. Halving the margin reduces both by half. At either temperature 1, 2 and 100 kPa pass for this component alone. For a constant 10 m/s² column at 2400 K the excluded load is 12.49 kg/m², about 4.83 mm at reference density or 17.76 MJ/m² of internal energy at this reference. The half-margin case halves each estimate. This is a geometric sensitivity, never a vapor flux or permission to delete the layer. The Fe mixture needs its own joint check.
- The 170 GPa ceiling is an engineering limit. Near the upper end the hot liquid is still above 26.18 cm³/mol, half the 2008 volume scale. The 2013 molecular calculations reach approximately 136 GPa and use a different compression scale. From 136 to 170 GPa pressure response and phase boundaries are explicit model continuations. Constraints on actual melting are sparse already above 26 GPa. No full-planet coverage follows from this component alone. In particular 180 GPa and 5000 K is unsupported.

A pressure sweep at 0.01 GPa spacing with a 10.4 Pa first point, every 50 K from 1000 K, the upper limit and each transition with both adjacent doubles gave total density 2409–5720 kg/m³. Individual solid and liquid densities spanned about 2945–5720 and 2409–5186 kg/m³ respectively, excluding residual solids below 0.001% for this diagnostic. These envelopes are checks, never clamps. Minimum observed energy was −1.656 MJ/kg. The −2 MJ/kg transfer floor is deliberately loose. At fixed pressure energy on a single solid branch has derivative `195 − p ∂V/∂T` in molar units, positive throughout. The smallest cold energy is near 5.3 GPa. Re-evaluation after transfers remains necessary, including at the solid transitions.

## Common potential

Use SI internally, with 0.1406931 kg/mol for Mg₂SiO₄ and 0.0403044 kg/mol for MgO. The coefficients below use molar units. Take crystal U and S zero at the mechanical reference of 0 Pa and T₀ = 2163 K. The liquid at this point has ΔH = ΔU = 142000 J/mol and ΔS = ΔH/T₀, hence equal Gibbs energy. This transfers Richet's calorimetry from 2174 K over 11 K. At the assumed heat capacity difference the correction would be 550 J/mol, small beside ±14000 J/mol. Premelting is unresolved. Changing that anchor alone to 128 or 156 kJ/mol moves the 9.7 GPa crossing from 2517 to 2558 or 2484 K.

Each [isobar](../@simulation/src/forsterite/fn/Isobars.cpp) has reference Gibbs energy A, entropy B, volume C and volume derivative D. For fixed composition on a branch,

```text
G = A − B (T − T₀) − Cp [T ln(T/T₀) − (T − T₀)]
S = B + Cp ln(T/T₀)
V = C + D (T − T₀)
A(p) = A(0) + ∫ C dp       B(p) = B(0) − ∫ D dp
U = G + T S − p V
```

All branches use that last identity once. On heating at equality, ΔU + pΔV = TΔS. A positive entropy step need not imply increasing internal energy at fixed pressure. At 24 GPa and 2668.341 K, for instance, the two endpoints have energies 1.24874 and 1.59201 MJ/kg and liquid mass fractions 0 and 0.81519. The common solver must determine the relative amounts. Inferring the amount solely from temperature on this boundary would lose energy information.

## Compression and expansion

The reduction uses pressure powers `(1+p/a)^−n` with analytic integrals and linear thermal expansion. Use the same 195 J/(mol K) heat capacity for solids and 245 J/(mol K) for the homogeneous liquid. These represent typical calculated values near melting (approximately 188–214 for solids and 231–254 for liquid), ignoring their variation. This makes solid Gibbs differences affine in T. The lower envelope supplies the stable branch and every solid crossing. At melting a bracketed Newton solve compares this envelope with the minimized liquid potential. Its equality residual is below 10⁻⁸ J/mol. Within 10⁻⁶ J/mol recompute that same crossing to distinguish the exact returned double from either neighbour. No finite band of arbitrary coexistence is introduced. The [deep intersection](#solid-transition-at-melting-onset) supplies a third endpoint. Other exact three-state coincidences remain unsupported.

For the pressure fits, use GPa and cm³/mol here. The [coefficients in code](../@simulation/src/forsterite/fn/Isobars.cpp) convert to Pa and m³/mol.

1. For the crystal, de Koker 2008 uses individual strain scales 44.8 ± 0.2 and 57.8 ± 0.3 cm³/mol at 1000 and 3000 K. The heat capacity and Grüneisen functions use 52.36 cm³/mol and seven atoms give 7R. Simulations cover V/Vₓ of 0.7–1.0 at 1000–3000 K for the crystal and 0.5–1.2 at 3000–6000 K for liquid, excluding the glass at 0.5 and 3000 K. The tabulation lacks a common energy offset. Equations 4–5 with nonconstant Cv also require a pressure correction for Maxwell consistency. Integrating equation 5 at fixed V gives the additional pressure `(dCv/dV)[T ln(T/Tref) − (T − Tref)]`. The uncorrected Table 1 liquid gives about 52.34 cm³/mol at 2163 K, inconsistent with Table 2's 53.55. Use the latter as a soft constraint and use the crystal potential with the correction. Fit C and the 1000–2163 K secant D separately to single pressure powers at 80 uniformly spaced pressures from 0 to 24 GPa. High-pressure metastable points only determine the smooth baseline.
2. For the deep solid and residual periclase, fit the 3000 K volume and the ±50 K centred slope of the de Koker 2013 model over 21–170 and 10–170 GPa respectively, again at 80 uniform pressures. For the deep solid sum the bridgmanite and periclase molar volumes. Use positive compression energy in Yao's equation 4.2 and multiply the logarithmic thermal term by Cv. Interpret the BurnMan numbers called F₀ in Table 5.1 as **E₀** before subtracting T₀S₀. The MgO equality at 24 GPa then gives 4761.6 K versus 4760 K in §5.3. This checks convention only. Align the reduced deep solid with ringwoodite at 1900 K and 23.005095 GPa (Fei's fit), then with wadsleyite at 2700 K and 23.5 GPa (assumed between Liebske's 23 and 24 GPa observations). Solving those two equalities gives A(0) = 148166.790 J/mol and B(0) = −7.41535 J/(mol K) on the common scale.
3. For liquid D use the fitted 2013 3000 K slope, approximately `0.00370 (1+p/15.2)^−0.882`. For C take six powers with a = 10 and n = 0.25 through 5.25 in unit steps. The small linear least-squares fit below balances density, compression response and phase onset. Neither mineral sizes nor the appearance of a planet enter.

To reproduce the last fit, minimize the sum of squared residuals. The weights are modeling choices. For each triple below use the Gibbs difference between the optimized melt and the least-energy solid in J/mol divided by the last number. Temperatures round low-pressure phase diagrams and selected points in Baron Table S1. The 136 GPa target is de Koker's estimate and 170 GPa is an assumed continuation.

```text
(GPa, K, J/mol)
(3,2308,1600) (7,2446,1600) (10.1,2523,300) (14,2570,1500)
(16.7,2588,1400) (20,2640,1500) (23,2693,1800) (24,2705,1400)
(30.7,2793,5000) (40.3,3174,5000) (48.2,3150,7000)
(63.6,3617,6000) (77.4,4013,9000) (136,4930,11000) (170,5440,15000)
```

Include the following volume residuals in cm³/mol. Use `(C(0)−53.55)/0.02`. Compare C with de Koker's homogeneous Mg₂SiO₄ liquid at 3000 K minus 837 D at pressures 0, 3, 7, 10.1, 14, 18, 24, 36, 55, 80, 110, 140 and 170 GPa. Divide by 0.8 below 70 GPa and 0.45 above. For compression include `[K(C(p+0.01)−C(p))+0.01 C(p)]/0.06` with approximate target K of 23, 34, 45, 71, 98, 132, 195, 302, 399, 520 and 602 GPa for p of 0, 2, 4, 10, 16, 24, 40, 70, 100, 140 and 170 GPa. These are loose constraints from the pressure derivative scale, not measured moduli. Local slopes remain uncertain. In particular the 3000 K volume at low pressure is 56.65 instead of the 2013 value 58.40 ± 0.08 cm³/mol.

## Incongruent melting

[Melting.cpp](../@simulation/src/forsterite/fn/Melting.cpp) minimizes a scalar potential at fixed bulk Mg/Si = 2. Let y moles of periclase remain per initial mole. The liquid contains (2−y) MgO and one SiO₂ in oxide equivalents, so its silica mole fraction is 1/(3−y). Subtract the tangent at y = 0 from Yao's symmetric regular solution to retain the homogeneous reference and add the separation derivative there. With p in GPa only for the logarithm,

```text
L(p) = 2523 + 1540 ln((p+9.4)/19.5) K
I = (2−y) ln(1−y/2) − (3−y) ln(1−y/3)
J = −y²/[9(3−y)]
ΔG = 27 y (T−L) + RT I + (−174000−17 T) J
```

The 27 J/(mol K) and logarithmic L approximate the temperature slope and root of `G(periclase) − G(MgO liquid) − RT ln(2/3) − W/9` with Yao's W. The slope is about 28 J/(mol K) at 24 GPa near onset. Anchor loss of congruence near Presnall's 10.1 GPa. At 24, 40, 99.1 and 136 GPa the unshifted roots are about 3395, 3929, 5132 and 5608 K versus 3352, 3954, 5166 and 5617 K here. Below onset L has no independent status. The actual onset meets L near 10.16 GPa. Phase B near 16 GPa is included only through this effective partition. Yao's alternative silica-poorer eutectic near 60 GPa could change the identity of the residue and increase the melt fraction there. The reduced law cannot resolve that alternative.

The derivative in y increases strictly on [0,1]. At a nonnegative initial derivative the minimum is y = 0. Otherwise solve the unique interior root. The cold trial endpoint y = 1 cannot be published as a melt. At the stationary point differentiate ΔG at fixed y for S and V. Assign the actual solid contribution y times the molar periclase volume and the rest of the total volume to liquid. The liquid mass fraction is `1 − y × 0.0403044/0.1406931`. There is no new inventory or extra fusion term.

## Why these internal distinctions matter

For each solid transition add `ΔV [p − pTransition(T)]` to the parent Gibbs energy. This supplies both the volume and entropy changes. The fixed volume steps approximate local values, with constant slopes extended over the active part of the envelope. The first two steps borrow mantle magnitudes, with uncertainty from composition and differing pressure scales. The last uses 1.5% of about 18 cm³/mol of compressed MgSiO₃. All are reversible.

| Controlled comparison at fixed p and T | Without the distinction | With it |
| --- | ---: | ---: |
| Wadsleyite, 16 GPa and 1800 K | 3453 kg/m³ | 3639 kg/m³ |
| Ringwoodite, 20 GPa and 1500 K | 3757 kg/m³ | 3846 kg/m³ |
| Solid at 24 GPa and 2764 K, metastable comparison | 3536 kg/m³ extending olivine | 4057 kg/m³ for bridgmanite and periclase |
| Residual periclase, 24 GPa and 2764 K | Homogeneous equality at 2769 K, zero melt | 83.57% melt, liquid density 3688 kg/m³ |
| Post-perovskite, 160 GPa and 5200 K | 85.53% melt, onset 5153 K | Solid, onset 5238 K |

The 24 GPa comparison reverses buoyancy relative to the modeled liquid. The two shallower steps change density by more than the solid to melt contrast of about 1.8% at 99.1 GPa onset. The 160 GPa result illustrates sensitivity in the extended region, not experimental confirmation of that phase split.

## Solid transition at melting onset

The deep solid branches differ by ΔV times the distance in pressure from their [transition line](../@simulation/src/forsterite/constant/PostPerovskite.hpp). Evaluate the line directly as `T = 2750 + (p − 125 × 10⁹)/(7.5 × 10⁶)` in K with p in Pa. Subtracting the large shared Gibbs energies loses enough digits to reverse the branch order near melting.

[Locate the intersection](../@simulation/src/forsterite/fn/Melting.cpp) once by bisecting the difference between minimized melt and solid Gibbs energy on that line from 2163 to 6000 K. Require the two stable solids on the envelope. Of the adjacent pressures bracketing the sign change, use the smaller absolute residual. The occupied law checks both solid equalities at this single pressure and temperature to the same 10⁻⁸ J/mol as melting elsewhere. The three endpoints in order of increasing entropy are post-perovskite plus periclase, bridgmanite plus periclase, and the minimized melt with residual periclase. Each has the same bulk Mg₂SiO₄ composition.

When the temperature separation of the two transitions times the melting entropy jump falls below the existing Gibbs cancellation guard of 10⁻⁶ J/mol, evaluate the local melting temperature from the crossing with [Clapeyron](credits.md#equilibrium-of-condensed-mixtures), `dT/dp = Δv/Δs`. Use the solid stable at onset on that side and recheck the actual Gibbs residual at the requested pressure. The slopes are about 18.07 and 22.84 K/GPa, both below the solid transition's 133.33 K/GPa. Only the exact intersection has three endpoints. A sweep over 32,768 adjacent binary64 pressures on each side found two distinct jumps below it and one above it, plus loss of residual periclase in both cases.

[Tsuchiya et al. (2004), abstract](credits.md#condensed-magnesium-silicate) calculate a 7.5 ± 0.3 MPa/K slope and about 1.5% volume change for MgSiO₃ near 125 GPa and 2750 K. Extending that line to the modeled Mg₂SiO₄ solidus is a game assumption. Holding the volume step, anchor and all other coefficients fixed, repeat the root calculation with 7.2, 7.5 and 7.8 MPa/K. The intersections are respectively 139.48224, 140.17999 and 140.88708 GPa at 4761.422, 4773.999 and 4786.806 K. The liquid mass fractions of the hot endpoint are 0.81184, 0.81281 and 0.81381. These sensitivities give no experimental uncertainty interval at onset. Independent measurements of this intersection and its phase splits are missing. The [S04 calibration limits](https://github.com/marek-hanzal/derivean/issues/468) still apply.

## Verification and limits

[Reference checks](../@simulation/test/forsterite/ForsteriteTests.cpp) use independent pressure quadrature of V, the integral of the chemical potential difference in y, bracketed roots and four-point centred derivatives of the resulting Gibbs energy. Halving pressure and thermal steps from 2 MPa and 0.2 K to 1 MPa and 0.1 K changed energy at 24 GPa, 2764 K and 99.1 GPa, 4300 K by less than 0.00006 J/kg. A further halving gave under 0.001 J/kg change. The tests allow 0.01 J/kg, 2 × 10⁻⁶ J/(kg K) and 2 × 10⁻¹³ m³/kg for differencing and rounded input. At 100 MPa and 1900 K, keep 0.00033426264112 m³/kg and add 197500 J/kg to −367945.03844 J/kg. An independent simultaneous root gives 738047960 Pa and 2058.53680 K, still solid. Allow 0.02 J/kg for the rounded endpoint. [Boundary checks](../@simulation/test/forsterite/ForsteriteBoundaries.cpp) test adjacent doubles, equality of enthalpy and TΔS, Maxwell reciprocity and positive compressibility and heat capacity. The 2 × 10⁻⁶ J/kg balance bound covers the molar root residual and binary64 cancellation.

Physical comparisons have much larger errors. Independent quantities and held-out runs are distinguished below. Several runs share an apparatus or nearby calibration points.

- Katsura's corrected rows at 11.155 and 11.329 GPa give 1.681% expansion between 1327.91 and 1953.61 K. The model gives 1.837%. The ratio check allows 0.0032, approximately twice the propagated volume scatter of 0.0016. The pressure spreads near 0.072 GPa include calibration alternatives.
- Shuseki's 2 atm relation at 2400 K gives 2635 ± 79 kg/m³. The law gives 2585 kg/m³, within the 3% density error. The slope −0.176 exceeds the measured magnitude of −0.130 ± 0.003 kg/(m³ K). Density agreement does not validate the expansion slope.
- Presnall run 492 gives 2523 ± 30 K at 9.7 ± 0.2 GPa versus 2517 K here. The nearby 10.1 GPa diagram anchor constrains the fit. Liebske's separate H3126 Fe-free liquid measurement of 43 ± 1 mol% SiO₂ gives 80.68% melt (79.17–82.27%) by bulk balance. The predicted 41.21 mol% gives 83.57%, outside the composition-only interval. The test allows five mass percentage points as a gameplay error budget, retaining a significant solid residue and excluding either pure phase.
- At 99.1 GPa Baron MB_E32 gives 4072 ± 130 K versus 4154 K. At 69.8 GPa MB_E33_A gives 3637 ± 112 K versus 3836 K, outside that interval. Both are onset comparisons with the binary eutectic, with additional systematic pressure uncertainty. At 136 GPa the computed onset of 4700 K falls below both de Koker's 4930 ± 170 K and Yao's 5420 ± 180 K. Treat a deep predicted phase fraction near onset as model-dependent. No independent high-pressure calorimetry or density validation was obtained. [S04](https://github.com/marek-hanzal/derivean/issues/468) and the [scenario check](https://github.com/marek-hanzal/derivean/issues/471) must retain that limitation.
