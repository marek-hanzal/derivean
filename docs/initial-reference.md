# Independent integration of the year-zero isentrope

The [original S07 input](initial-planet.md) exceeds current [Mg₂SiO₄ coverage](forsterite.md#range-and-purpose). With the specified 30/70 mixture and 2400 K potential temperature, assigning **170 GPa at the center** gives **5.419464 × 10²⁴ kg**, about **90.7453%** of the requested 5.97217 × 10²⁴ kg. The result is a different mass. The calculation supplies no state for the missing pressure range. No test chooses a replacement scenario.

Run `mise run test-integration --only initialReference` and `.out/simulation/simulation-tests --only initialReference --verbose` with the S07 suite registered. The [suite](../@simulation/test/initial-reference/InitialReferenceTests.cpp) is an explicit CPU study. It uses no seed, time step, display, 3D geometry or world publication. All results below use the S04 laws with the [Fe intersection handling](iron.md) at `fa650a2a`. The table values include more digits than the physical evidence warrants so a change in numerical method can be detected.

## Thermodynamic reference

The [test inversion](../@simulation/test/initial-reference/Isentrope.cpp) calls only `ironLaw()` and `forsteriteLaw()` for thermodynamic input. With mass fractions a and b, take s₀ = a sᶠ + b sˢ at the unique 0 Pa condensed reference, using each component's fixed [energy and entropy origins](thermodynamics.md#component-contract). At each positive trial pressure, intersect the occupied temperature ranges. Test the endpoints and every relevant transition at its exact returned temperature. Away from coexistence bisect in temperature within the remaining interval, up to 48 halvings. A trial outside the coverage or a failed component evaluation stops the integration.

[Benjelloun, equations 22–27 and 39–44](credits.md#equilibrium-of-condensed-mixtures) give the additive quantities for separate constituents and the weights for two coexisting phases. At an entropy jump form the **whole mixture** endpoint values s⁻ and s⁺, including the other component. The upper endpoint share is (s₀ − s⁻)/(s⁺ − s⁻). Apply this share to the changing component's two complete states, including phase volumes. An upper state can already contain residual solid. Assume a single unresolved jump here. Reject simultaneous free splits. Add each component's specific volume v and specific internal energy u with weights a and b. No additional fusion term enters. Require the final specific entropy error below 10⁻⁹ J/(kg K). The continuous bisection targets 10⁻¹⁰ J/(kg K), with margin for recombining the endpoints.

[Production comparisons](../@simulation/test/initial-reference/Compare.cpp) use the S07 inversion separately, with the same pressures and entropy. Probe 1 MPa on both sides of each section boundary, 100 kPa, the upper limit and the surface guard. For a 1 kg mixture require agreement to 10⁻⁶ K, 10⁻⁶ kg/m³, 0.001 J/kg and 10⁻¹⁰ in each component's mass and volume fractions of liquid. These allow the S04 [recovery tolerances](hydrostatic-graph.md) and propagation of a microkelvin through the specific properties. Recover from the resulting volume and joules alone within 0.05 Pa and 10⁻⁶ K. The next representable pressure above 170 GPa must fail.

## Pressure as independent variable

[Seager et al. (2007), §2, equations 1–3](credits.md#hydrostatic-equilibrium) give dm/dr = 4πr²ρ and dp/dr = −Gmρ/r². Use the same [nominal G](credits.md#physical-constants-and-blackbody-color) as S05. Let P be a trial central pressure, x = √(1 − p/P), A = r/x and B = m/x³. The [integrator](../@simulation/test/initial-reference/PressureIntegral.hpp) advances from x = 0 to 1 without shell pressures or a radius estimate. At the regular center the uniform leading density gives A₀ = v₀ √(6P/(4πG)) and B₀ = 4πA₀³/(3v₀). With H = 2PA²/(GB) and D = 4πA²H,

```text
dA/dx = (Hv − A)/x                 dB/dx = (D − 3B)/x
dU/dx = x² D u                     dΩ/dx = −x⁴ D G B/A
```

A is in metres, B and D in kilograms, U and Ω in joules. U and Ω start at zero. All four initial derivatives vanish for a smooth central state. [Ω counts each gravitational interaction once](credits.md#hydrostatic-controls). It describes the sphere, separate from the S05 energy of a mesh.

Use [Ralston (1962), equations 4.10–4.11](credits.md#hydrostatic-controls), sampling at fractions 0, ½ and ¾ of each step. The free face is never a material sample. In each section take ceil(N Δx) steps. In the last section take at least N/4 to resolve rapid liquid expansion. At 170 GPa, 30/70 and 2400 K, this reduced the N = 64 radius error from 187 m to 2.95 m against N = 1024. All quadrature samples must pass S04. This finite integration cannot certify an arbitrarily thin layer at the free face.

[Locate sections](../@simulation/test/initial-reference/Profile.cpp) by bisecting the first periclase appearance in 10–25 GPa, silicate coexistence in 130–160 GPa and loss of the solid transition from the stable envelope in 140–141 GPa. These brackets are specific to the three paths below. Stop with width ≤0.25 Pa and restart 0.25 Pa below the lower bracket edge, preserving the accumulated integrals. This locates the low-pressure side within 0.5 Pa even after rounding. Keep a section at 136 GPa to measure the mass in the model continuation. To solve for a supported target mass, bracket P in 100–170 GPa, then interpolate linearly between the bracketing masses. Require relative mass error below 10⁻¹¹ within 16 trials.

For comparison at a shell's exact half-mass q, set z = q^(2/3). The pressure slope from hydrostatic balance is −3GM²/(8π(r/∛q)⁴), with r/∛q tending to (3Mv₀/(4π))^(1/3) at the origin. Add a correction t(1−t)[(1−t)(h p′₀−Δp) + t(Δp−h p′₁)] to the straight line in z, where t spans 0 to 1 across a step of width h. Differentiation gives the specified slopes at both ends. Only p is interpolated. Evaluate T, density, u and phase contributions directly from the isentrope there.

## Rejection and conditional estimates

Let M denote the requested mass. Holding central pressure fixed, the integrated mass rises across the sampled 100, 120, 136, 150, 160 and 170 GPa trials on each path. The endpoint results at N = 1024 agree with N = 256 within 1.7 × 10⁻⁸ relative in mass. The sampled trend does not prove global uniqueness.

| Fe mass fraction | Potential T (K) | s₀ (J/(kg K)) | Mass at 170 GPa (10²⁴ kg) | Fraction of M | Central T (K) | Silicate liquid mass fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.30 | 2400 | 1064.179581 | 5.419464 | 0.907453 | 5477.617 | 0.388935 |
| 0.31 | 2400 | 1078.063199 | 5.351376 | 0.896052 | 5477.617 | 0.385345 |
| 0.30 | 2500 | 1127.598455 | 5.482059 | 0.917934 | 5477.617 | 0.582438 |

At M the [S06 iteration](initial-planet.md#coverage-of-the-original-earth-mass-input) rejects all three paths at four and 64 shells. Check the first shell's q interval, the Mg₂SiO₄ key, pressure above coverage, unsupported-state error and unavailable local temperature. The rejected trial pressure, rejected shell mass and difference between the table mass and M each describe different quantities. None measures the mass above 170 GPa in a converged planet.

Coarse discretization can conceal the failure. In a separate check at `fa650a2a`, `solveRadial` accepted all three M inputs with one shell (central estimates 156.772, 158.498 and 155.319 GPa in table order). At two shells it also accepted the 2500 K input with 169.909 GPa. Three shells rejected all three inputs. Convergence of a coarse discrete system alone cannot establish that the center of the requested planet is covered.

**Sensitivity to missing compression data only.** To size a possible extension, let ρ₁₆₀ and ρ₁₇₀ be the two supported densities on the path. In the mechanical equations alone, beyond 170 GPa try ρ = ρ₁₇₀ + k (ρ₁₇₀ − ρ₁₆₀)(p/GPa − 170)/10 for k = 0, 1, 2. Split the integration at 170 GPa. Starting from 185 GPa, subtract 172 GPa times (computed mass/M − 1) until relative mass error is below 10⁻⁹. The factor approximates the inverse mass slope near 170 GPa. Repeating at N = 128 and 256 changed P by less than 0.022 MPa. The temperature column merely extends the 160–170 GPa coexistence slope of 23.9493 K/GPa. No thermodynamic solution, phase inventory, energy or physical uncertainty interval follows from these assumptions.

| Fe and potential T | Conditional P (GPa) | Conditional T scale (K) | Radius inside 170 GPa contour (km) | Enclosed mass (10²³ kg) |
| --- | ---: | ---: | ---: | ---: |
| 30%, 2400 K | 185.47–187.13 | 5848–5888 | 1659–1686 | 1.213–1.303 |
| 31%, 2400 K | 187.52–189.66 | 5897–5948 | 1754–1786 | 1.444–1.564 |
| 30%, 2500 K | 183.45–184.67 | 5800–5829 | 1562–1584 | 1.002–1.066 |

The [S04 calibration](forsterite.md#verification-and-limits) already depends on assumptions below its pressure ceiling. The [evidence](initial-evidence.md) distinguishes a model comparison from independent experimental validation. In particular the 136 GPa eutectic of 5420 ± 180 K in [Yao, Figs. 5.2 and 5.7](credits.md#condensed-magnesium-silicate) exceeds S04 onset near 4700 K. An equilibrium melt fraction at greater pressure remains poorly constrained.

## Supported diagnostic calculations

Multiply only the original mass by the stated factor and vary composition or potential temperature independently. For 0.85 M use 5.0763445 × 10²⁴ kg. For 0.88 M use 5.2555096 × 10²⁴ kg. The following N = 1024 values come from the reference.

| Mass | Fe | Potential T (K) | Central p (GPa) | Central T (K) | R (km) | U (10³¹ J) | Ω (10³² J) | Fraction above 136 GPa |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.85 M | 30% | 2400 | 160.08073 | 5240.049 | 6330.314 | 1.866243 | −1.693853 | 0.04928 |
| 0.85 M | 31% | 2400 | 161.93664 | 5284.346 | 6312.757 | 1.872818 | −1.698615 | 0.05414 |
| 0.85 M | 30% | 2500 | 158.57331 | 5204.141 | 6345.972 | 1.949060 | −1.690068 | 0.04563 |
| 0.88 M | 30% | 2400 | 165.24541 | 5363.519 | 6392.934 | 1.966815 | −1.798169 | 0.06291 |
| 0.88 M | 31% | 2400 | 167.18036 | 5409.915 | 6375.160 | 1.973973 | −1.803251 | 0.06806 |
| 0.88 M | 30% | 2500 | 163.59986 | 5324.115 | 6408.837 | 2.051645 | −1.794067 | 0.05891 |

At fixed mass, raising potential temperature lowers central pressure enough to lower the central coexistence temperature while increasing total internal energy. The center stays on the modeled melting curve. The actual fraction of each phase must still come from the entropy balance.

For 0.88 M, 30/70, 2400 K, the reference gives these samples on the lower-pressure side of each boundary. Fe is liquid throughout this example. The Fe column uses total volume. The final two columns use the mass and volume of silicate respectively.

| q | p (GPa) | T (K) | ρ (kg/m³) | u (MJ/kg) | Fe volume fraction | Silicate liquid mass fraction | Silicate liquid volume fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 165.245407 | 5363.519 | 6288.696 | 7.471807 | 0.169115 | 0.449698 | 0.461054 |
| 0.04969637 | 140.179993 | 4773.999 | 6017.154 | 6.376766 | 0.167127 | 0.809147 | 0.807327 |
| 0.05062604 | 139.873920 | 4768.475 | 6014.382 | 6.366040 | 0.167125 | 0.812385 | 0.810418 |
| 0.06291345 | 136 | 4732.524 | 5983.269 | 6.246789 | 0.167300 | 0.812575 | 0.810385 |
| 0.84570201 | 14.556438 | 2839.967 | 3928.767 | 1.907989 | 0.156803 | 1 | 1 |

### Coverage at interfaces

- **Silicate.** At 140179993053.6 Pa ± 1 Pa on the 2400 K path, the two 30/70 densities are 6017.15442 and 6017.33617 kg/m³. The silicate liquid mass fractions are 0.80914656 and 0.80929824. A change of solid branch intersects the solidus. The precise intersection is a consequence of extending the [Tsuchiya et al. slope](credits.md#condensed-magnesium-silicate) far from its calculation near 125 GPa and 2750 K. Each side recovers separately. Half the volume and joules of each 1 kg state together give 0.000166189003664 m³ and 6377117.624 J. Recovery rejects this unresolved combination with opposite volume residuals of about 2.51 × 10⁻⁹ m³ on adjacent binary64 pressures. The 31% Fe path shows the same gap. The 2500 K path crosses that pressure at 4935.434 K above onset and its midpoint inventory recovers. No mass belongs to the single mathematical interface. A finite sample requiring three independent endpoints remains unresolved.
- **Iron.** The three [Fe intersections](iron.md) at 5.36028253, 7.34533884 and 79.68363932 GPa have excluded temperatures away from the hot paths. At each pressure and ±2 Pa the hot solution survives independent inversion and volume and energy recovery. The 30/70, 2400 K temperatures at the three pressures are 2586.260, 2646.681 and 4115.107 K.
- **Free surface.** Bisect the pressure at which the entropy at the common upper temperature reaches s₀, between 1000 and 5000 Pa. Both components are then liquid. The limits are 1506.608 Pa for either 2400 K case and 3126.082 Pa for 2500 K. Test rejection 0.1 Pa below each and recovery 0.1 Pa above. For the six diagnostics the [pressure-band bound](thermal-limits.md#how-much-material-could-the-surface-approximation-affect) using the respective computed radius gives less than 9.1 × 10¹⁶ kg at 2400 K and 1.9 × 10¹⁷ kg at 2500 K below these guards, conditional on spherical balance through that band. No vapor or missing surface mass is modeled. At 128 shells in the example the last occupied midpoint is at q = 0.98837256, 1.027024 GPa and 2438.879 K. The outer face has 0 Pa and no material temperature.

## Numerical checks and cost

For 10²² kg at uniform 4000 kg/m³, the exact [sphere](credits.md#hydrostatic-controls) gives R = 841945.15048 m. At N = 256 the mass, radius and U for constant u = 1 MJ/kg agree within 10⁻¹² relative. These integrals reduce to constant reduced quantities and a quadratic energy slope. The quartic binding-energy slope gives a relative error of 1.24 × 10⁻⁸ against −3GM²/(5R), inside 2 × 10⁻⁸ at this third-order step size.

For the six diagnostic paths compare N = 64, 128 and 256. Require at least fourfold reduction in successive changes of P, R, U and Ω, allowing margin against the third-order factor of eight. The 128 to 256 caps are 0.03 MPa, 1 m and 10⁻⁶ relative for both energies. At each production midpoint the two reference pressures must agree within 0.05 MPa. The maximum measured difference there was 0.01793 MPa. To reproduce the extended study, evaluate `matchMass(path, massKilograms, 170.e9, resolution)` for the same six paths at 512 and 1024 as well. Use `fromCenter(path, 170.e9, resolution)` for the pressure ceiling. The table shows the largest absolute changes over the six solved paths. The energy columns are relative to the finer result.

| N | ΔP (Pa) | ΔT at center (K) | ΔR (m) | Relative ΔU | Relative ΔΩ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64 → 128 | 128912 | 0.003093 | 3.910 | 1.91 × 10⁻⁶ | 3.60 × 10⁻⁶ |
| 128 → 256 | 16878 | 0.000405 | 0.463 | 2.50 × 10⁻⁷ | 4.61 × 10⁻⁷ |
| 256 → 512 | 2219 | 0.000054 | 0.059 | 3.25 × 10⁻⁸ | 5.90 × 10⁻⁸ |
| 512 → 1024 | 281 | 0.000007 | 0.0074 | 4.09 × 10⁻⁹ | 7.40 × 10⁻⁹ |

Against N = 256 compare all production midpoints at equal q. The table gives maxima over all six controls. The phase columns are absolute errors in the component liquid fractions. The largest entropy discrepancy at the production points was 5.01 × 10⁻¹² J/(kg K).

| Shells | Pressure (MPa) | T (K) | Density (kg/m³) | u (J/kg) | Mass fraction | Volume fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 374.73 | 8.988 | 4.141 | 17135 | 0.005107 | 0.004879 |
| 64 | 26.38 | 0.633 | 0.292 | 1208 | 0.000361 | 0.000344 |
| 128 | 6.521 | 0.157 | 0.074 | 299 | 0.000090 | 0.000085 |

Use second-order midpoint budgets C/n² in production shell count n. The ceilings round up the measured error coefficients with margin for placement of transitions. For local properties take C = 200 GPa, 4000 K, 3000 kg/m³, 9 MJ/kg and 2.5 for either fraction. For the whole sphere use 130 GPa and 5 × 10⁶ m, with at least twofold error reduction on refinement. Relative coefficients for volume, U and Ω are 2.5, 1.5 and 0.4. The mass allowance of 4 × 10⁻¹⁵ covers binary64 products and summation. These are regression budgets for the stated resolutions. They do not establish uniform convergence of pointwise phase amounts across a jump.

On macOS arm64 release, a separate sweep of `solveRadial` at 4 through 512 shells by powers of two took 11.37 s with 3.10 MB peak resident memory for 72 attempts. At all eight resolutions each of the three M inputs was rejected and all six lower-mass diagnostics converged. The five-resolution reference sweep including 1024 took 19.79 s and 2.51 MB. These measurements cover the test processes with xmake-built CPU objects, excluding compilation and 3D initialization.
