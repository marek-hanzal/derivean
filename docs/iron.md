# Pure iron at a material point

[IronLaw](../@simulation/src/iron/fn/IronLaw.cpp) supplies the [component contract](thermodynamics.md#component-contract).
A single Fe inventory can be solid, liquid or partly molten. Crystal structures only select the equilibrium properties of the solid.
All sources and data locations are in [Pure iron equilibrium](credits.md#pure-iron-equilibrium).

## Domain

Use 298.15 K through the smaller of 6000 K and `2500 K + 50 K/GPa × p`, through 208.1 GPa inclusive.
This is a game coverage envelope. The gas check below further restricts occupied volumes.
At very low pressure the original liquid fit gives 59.82 J/(mol K) at 2400 K, 64.99 at 2500 K and about 223 at 3000 K.
Desai §2.4 recommends 46.632 ± 3.0 J/(mol K). Stop at 2500 K there, with substantial uncertainty already at the profile reference.
The sloping ceiling retains the measured compressed liquid points while keeping the uncorrected liquid molar volume below 8.7 cm³/mol and away from zero stiffness. The pressure ceiling ends at the last measured central pressure of the compression series.
These are limits on extrapolation. Most pressure-temperature combinations within them have no direct measurements.
The domain excludes gas, alloys, chemical reactions, nucleation barriers and hysteresis.

For occupied volumes use the pure Fe equilibrium vapor pressure as a screening limit.
NIST-JANAF Fe(g) gives the formation constant relative to condensed Fe and standard pressure 100000 Pa.
Assume unit condensed activity and ideal vapor, interpolate log₁₀ K linearly in reciprocal temperature between JANAF rows.
Accept the condensed endpoint at saturation. Below the required pressure, reject the state and leave the inventory unchanged.
The lowest bound is 100000 × 10^(-64.788) Pa at 298.15 K. The numerical inverse near this cold limit cannot resolve such small pressures from bulk compression.
At 2400 K the limit is 1506.61 Pa and the tabulated formation enthalpy gives 364641 / 0.055845 = 6.53 MJ/kg.
At 2500 K it is 3126.08 Pa. Of 1, 2 and 100 kPa, only the last two clear the first limit and only the last clears the second.
Above 0.1 MPa rely on the compressed condensed envelope. The screen predicts neither vapor transport nor the partial pressure over a reacting mixture.

Only the explicit condensed reference at 0 Pa bypasses that screen.
At 2400 K this gives liquid Fe at 6577.478 kg/m³, 1967473.781 J/kg and 2036.033 J/(kg K).
It supplies the Fe term in the entropy of the 30/70 reference. The reference temperature is a potential temperature.
Local temperatures at depth require the mixture solution.

## One potential per branch

Use the Dorogokupets parameters in SI, including the workbook's R = 8.31451 J/(mol K) to reproduce its fit and the CIAAW mass 0.055845 kg/mol.
One cm³/mol is 10⁻⁶ m³/mol, one GPa is 10⁹ Pa and one kJ/mol is 1000 J/mol.
Table 1's superscript 84 after 7.957 is a citation, confirmed by the liquid calibration paragraph on p. 6.
Use equations 1 and 22 with the original free energy offsets 0, 4470, 4500 and −100204 J/mol for body-centered cubic, face-centered cubic, hexagonal close-packed and liquid Fe.
At each volume subtract thermal and electronic free energies at 298.15 K for solids and 1811 K for liquid. Subtract the magnetic reference only for body-centered Fe.
Keep the resulting energy and entropy origins unchanged. The solid reference free energy of zero at 7.092 cm³/mol and 298.15 K gives about 8109 J/mol of internal energy.
Zero J/kg is a conservative withdrawal floor over this domain. A remaining stock still requires joint evaluation.

Solve −∂F/∂V = p with the Vinet pressure, Einstein and electronic pressure differences and their analytic isothermal moduli (equations 2–17).
Use safeguarded Newton steps in [4, 8.7] cm³/mol, accepting a positive modulus and pressure residual ≤0.002 Pa.
The thermal, electronic and magnetic heat capacity terms are positive or zero individually, with strictly positive total at fixed volume.
Use S = −∂F/∂T, G = F + pV and U = G + TS − pV before dividing by molar mass.
The liquid contribution −2.12 R (T − 1811 K) adds 2.12 R to entropy.
At 1900 K and 1 bar the workbook row 76 reports 85773.00 J/mol in InEnergy but 84205.02 J/mol in Enthalpy.
Subtracting 0.802 J/mol of work gives 84204.22 J/mol, consistent with equation 22. Omitting the linear term in F shifts U by 55.77 kJ/kg of 30/70 material at 2400 K.

### Compressed liquid

At 132.2 GPa and 3900 K the original model selects solid Fe while the Geballe compression series places this temperature above melting.
The original branch energy contrast there is 146.2 kJ/kg of 30/70 material. Shifting only the crossing would violate ΔU + pΔV = TΔS.
Use the following game correction to liquid G, with p in Pa, A = 42.33493474475948 × 10⁻⁹ m³/mol and B = 51.15606540324908 × 10⁹ Pa.

- δG = −A p²/(p+B). This vanishes with its first derivative at zero pressure and keeps the volume change bounded.
- δV = ∂δG/∂p = −A [1 − (B/(p+B))²], δS = 0 and δU = δG − p δV = A B (p/(p+B))².
- The second pressure derivative is negative, so the correction increases compressibility and preserves stability. Temperature derivatives at fixed pressure are unchanged.

Determine A and B by solving A p²/(p+B) = G_liquid − G_solid at 51.7 GPa / 2886 K (face-centered, 1100.14537 J/mol) and 186.6 GPa / 4099 K (hexagonal, 6199.98400 J/mol).
These measurements constrain crossings. The functional form, pressure derivative and unchanged entropy are assumptions.
At 132.2 GPa and 3900 K the correction changes liquid density from 10708 to 10789 kg/m³ and liquid U by +20.16 kJ/kg Fe.
Switching from the original equilibrium solid (10979 kg/m³) to corrected liquid changes U by +152.29 kJ/kg of 30/70 material, holding the silicate fixed.

### Stable crossings

Follow the connected solid fields in Dorogokupets Figures 1–4. At 200 GPa and 4000 K an extrapolated face-centered branch has G about 2844 J/mol below hexagonal Fe despite being outside its field. Discard that extrapolation.
Use the following heating order. The break pressures solve the simultaneous Gibbs equalities after correction, or the cold endpoint equality at 298.15 K.

| Pressure interval in GPa | Successive branches on heating |
| --- | --- |
| 0 to 5.36028253147 | body-centered, face-centered, body-centered, liquid |
| to 7.34533884334 | body-centered, face-centered, liquid |
| to 15.7405479872 | body-centered, hexagonal, face-centered, liquid |
| to 79.6836393246 | hexagonal, face-centered, liquid |
| to 208.1 | hexagonal, liquid |

In each field select the least Gibbs energy among the listed branches. Their positive-stiffness roots give densities within 6400–12600 kg/m³ across the covered domain. The liquid spans about 6480–11978 kg/m³ and the solid 7281–12581 kg/m³.
Find crossings by safeguarded Newton steps using −ΔS as slope. Accept residuals ≤10⁻⁹ J/mol and allow 2 × 10⁻⁸ J/mol in the independent endpoint comparison to cover binary64 cancellation.
Inside that roundoff bound recompute the listed crossing of the two candidates. Only its exact binary64 temperature returns both limits in increasing entropy order, including solid-to-solid transitions.
Adjacent representable temperatures select one side each. The mixture determines the split.
Triple points at 2001.328160, 830.044990 and 3197.847147 K require three endpoints.
Reject evaluation within 2 Pa **and** 10⁻⁶ K of each intersection, both limits inclusive. These numerical bounds cover the Gibbs tolerance divided by the smallest third-branch separation slope (about 1.1 × 10⁻⁸ m³/mol) and the associated movement of the crossings. At these pressures, the [range query](../@simulation/src/iron/fn/IronLaw.cpp) returns both [supported edges of the gap](thermodynamics.md#component-contract) and keeps all resolved crossings outside it. Each edge has one equilibrium. No transition width or hidden phase history enters the energy.

For 30% Fe and 70% Mg₂SiO₄ by mass at the entropy of the 2400 K condensed reference, [direct bisection](../@simulation/test/isentropic/IronIntersections.cpp) gives 2586.260275, 2646.681330 and 4115.107241 K respectively at the three intersection pressures. Fe is liquid in all three states. Rejecting a whole isobar would discard these states and prevent recovery from their occupied volumes and internal energies. These are numerical checks of the corrected model. The pressures and temperatures of the intersections differ from those in Dorogokupets Figures 1–3. The ±2 Pa and ±10⁻⁶ K guards quantify no experimental uncertainty.

## Comparison with withheld data

Recompute the original crossings by setting A to zero **and** using the original high-pressure solid switch near 106.5 GPa. All pressures below are GPa and temperatures K.
Geballe's KCl compression rows use the authors' dP and dT, rounded here. Their confidence level is unspecified in the processed table.
The two calibration rows are excluded from the ten-point mean absolute temperature error, which changes from 415.54 to 40.75 K.
Most points share apparatus and some share samples. This is a within-series check. No decompression or extrapolated-pressure rows enter it.

| Pressure | Measured melt | Original | Corrected |
| --- | --- | ---: | ---: |
| 26.7 ± 5 | 2378 ± 73 | 2577 | 2523 |
| 51.7 ± 4 | 2886 ± 62 | 3028 | 2886 fit |
| 74.2 ± 5 | 3147 ± 62 | 3359 | 3140 |
| 79.4 ± 4 | 3245 ± 65 | 3431 | 3195 |
| 94.7 ± 4 | 3349 ± 76 | 3635 | 3382 |
| 132.2 ± 4 | 3722 ± 66 | 4123 | 3746 |
| 150.9 ± 4 | 3844 ± 93 | 4343 | 3887 |
| 152.2 ± 8 | 3850 ± 66 | 4358 | 3896 |
| 163.0 ± 4 | 3947 ± 87 | 4477 | 3967 |
| 175.90 ± 10 | 4044 ± 79 | 4612 | 4043 |
| 186.6 ± 5 | 4099 ± 86 | 4720 | 4099 fit |
| 208.1 ± 15 | 4157 ± 79 | 4925 | 4196 |

At fixed nominal pressures the 26.7 GPa value misses the temperature interval. Changing pressure by ±5 GPa moves the calculated boundary by roughly ±90 K there.
At 208.1 GPa the calculated local slope is 4.04 K/GPa. Do not extrapolate the correction to the core of an arbitrary planet.

### The unresolved cooling interval

[Ezenwa and Fei Table S1](credits.md#pure-iron-equilibrium) directly constrains seven pressures. The parentheses in their table describe bracketing estimates. The 18 GPa run W140 is labeled melting.
The last solid and first liquid at 15 GPa imply 2058 ± 15 K by the table's averaging rule, differing from its printed 2063 (20). Retain both.
Neither version agrees with our crossing. No extrapolation of these observations enters the comparison.

| Pressure | Last solid / first liquid or melting | Reported melt | Original | Corrected |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 1893 / 1923 | 1908 (15) | 2093 | 2086 |
| 10 | 1933 / 1973 | 1953 (20) | 2155 | 2146 |
| 12 | 1973 / 2003 | 1988 (15) | 2215 | 2201 |
| 14 | 2003 / 2038 | 2020 (17) | 2271 | 2253 |
| 15 | 2043 / 2073 | 2063 (20) | 2299 | 2278 |
| 18 | 2075 / 2088 | 2088 (10) | 2377 | 2348 |
| 21 | 2108 / 2133 | 2120 (12) | 2450 | 2413 |

Both variants select a solid at every tabulated liquid or melting run. At 15 GPa / 2073 K, replacing that solid by the calculated liquid changes Fe density from 8074 to 7872 kg/m³.
For fixed 70% silicate, the sensitivity is +0.30 liquid mass fraction, +74.45 kJ/kg internal energy and +88.74 kJ/kg enthalpy in the mixture.
Those are branch comparisons, not measured latent heats. A buoyancy reversal requires a surrounding density between the two mixture densities.

At fixed 2400 K the model selects liquid at 8–18 GPa in this table and solid at 21 GPa. In the latter case the liquid alternative changes Fe density from 8224 to 8051 kg/m³ and mixture U by +75.10 kJ/kg.
At trial pairs 10/2500, 15/2600 and 21/2700 both calculations and the measured melting bounds imply liquid, so the disagreement matters on subsequent cooling there.
These trials assume 30% Fe and 70% silicate by mass with common pressure and temperature. They do not predict the local adiabat.
Treat phase and buoyancy in the discrepancy interval as unresolved in [S04](https://github.com/marek-hanzal/derivean/issues/468#issuecomment-7683287743). Do not use the computed split as experimental confirmation.

### Density and caloric checks

Kuwayama runs 1–11 use one standard deviation on P, T and density. Densities here are g/cm³.
Mean absolute relative density error rises from 1.13% to 1.50%. The largest absolute deviation rises from 2.55% to 2.96%.
A 3% density error changes the Fe contribution to additive volume by up to 3.1%, weighted by its volume share in the mixture.
This is sufficient for a gross density contrast much larger than that bound. It cannot certify the sign of a smaller buoyancy contrast or a small fusion volume difference.
Pressure and temperature uncertainty are shown separately from residuals at the central values.

| Pressure | Temperature | Observed | Original | Corrected |
| --- | --- | --- | ---: | ---: |
| 21.5 ± 1.2 | 2600 ± 260 | 7.91 ± 0.07 | 7.978 | 8.002 |
| 31.3 ± 1.7 | 2870 ± 287 | 8.24 ± 0.11 | 8.319 | 8.351 |
| 40.6 ± 0.5 | 2880 ± 288 | 8.64 ± 0.15 | 8.669 | 8.709 |
| 40.7 ± 2.1 | 3060 ± 306 | 8.48 ± 0.09 | 8.623 | 8.662 |
| 52.7 ± 1.6 | 3250 ± 325 | 8.93 ± 0.07 | 8.975 | 9.022 |
| 52.8 ± 1.8 | 3340 ± 334 | 9.19 ± 0.13 | 8.956 | 9.002 |
| 68.5 ± 2.2 | 3530 ± 353 | 9.32 ± 0.10 | 9.371 | 9.426 |
| 69.8 ± 1.9 | 3540 ± 354 | 9.30 ± 0.11 | 9.404 | 9.460 |
| 73.8 ± 2.4 | 3630 ± 363 | 9.53 ± 0.07 | 9.491 | 9.548 |
| 106.3 ± 3.5 | 4250 ± 425 | 10.01 ± 0.11 | 10.138 | 10.208 |
| 116.1 ± 3.9 | 4350 ± 435 | 10.10 ± 0.14 | 10.325 | 10.399 |

No direct liquid density test here exceeds 116.1 GPa. At 127.9736 ± 1.4755 GPa and 2976 ± 112 K, Miozzi report a hexagonal cell volume of 16.683 ± 0.004 Å³. Twice the model molar volume divided by the Avogadro constant gives 16.797 Å³ (+0.68%, outside the quoted volume uncertainty).
At 0.1 MPa, 1811 K was used by the original fit. The independently measured fusion enthalpy of Kawamoto et al. is 12.7 ± 1.1 kJ/mol (combined standard uncertainty), compared with 13.247 here.
For solid Fe at 12000 kg/m³, 2000 to 4000 K, Wu Table III gives 159.69 to 180.84 GPa and +1.24 MJ/kg. Our model gives 181.32 to 200.13 GPa and +1.354 MJ/kg.
That comparison uses energy differences to cancel arbitrary references. These electronic structure calculations have no tabulated experimental uncertainty.
The 5000 K liquid isochore would require over 208.1 GPa here. High-pressure calorimetry, liquid energy validation and the effects of alloying remain uncovered.

## Reproduction and numerical tolerances

For an independent numerical check, transcribe equations 1, 5, 6, 13, 15, 16 and 19–22 in J/mol with volume in cm³/mol and pressure in GPa.
Differentiate the scalar F numerically in arbitrary precision. Solve ∂F/∂V + 1000 p = 0 for each branch.
Use −∂F/∂T for S, add the compression correction in Gibbs space and solve equality in T.
Repeating at 35 and 48 decimal digits left 20 printed significant digits unchanged for the tabulated numerical fixtures.
The [CPU tests](../@simulation/test/iron/IronTests.cpp) allow 2 × 10⁻⁷ kg/m³, 2 × 10⁻⁵ J/kg, 2 × 10⁻⁸ J/(kg K) and 10⁻⁷ K for rounded fixtures, binary64 derivatives and the root residuals.
Their 10⁻⁶ J/kg balance bound exceeds the endpoint tolerance divided by molar mass.
Perturb temperature by ±0.1 K and pressure by ±1 MPa away from transitions to check the Gibbs derivatives, positive compressibility and positive heat capacity at constant volume.
The numerical derivative tolerances (2 × 10⁻⁵ J/(kg K) and 3 × 10⁻¹³ m³/kg) include central difference truncation and cancellation.
Separate [measurement checks](../@simulation/test/iron/IronMeasurements.cpp) report model residuals at nominal pressures. Reproduction tolerances for the means cover rounding to the displayed digits.

At 10 GPa the independent melt temperature is 2145.64916146 K. For one kilogram at half melt the occupied volume is 0.0001304537602779363 m³ and U is 1426986.38889127 J.
Subtracting 790000 J at fixed volume gives the body-centered root at 794112906.72 Pa and 1054.09739973 K.
The 1 GPa / 1000 K cover has density 7696.650136 kg/m³ and U of 582341.303578 J/kg.
