# Independent integration of the year-zero isentrope

For the approved [S07 input](initial-planet.md), the independent spherical integration gives **160.08073 GPa at the center, 5240.049 K there and a radius of 6330.314 km**. The [default parameters](../@simulation/src/initial-planet/schema/Parameters.hpp) specify 0.85 M, 30/70 Fe and Mg₂SiO₄ by mass and a 2400 K potential temperature. Here M is the original Earth mass scale of 5.97217 × 10²⁴ kg. The center has 9.91927 GPa of margin to the [silicate ceiling](forsterite.md#range-and-purpose). The inner 4.93% of the mass reaches the continuation above 136 GPa, where physical uncertainties remain.

With four shells the [spherical part of S07](../@simulation/src/initial-equilibrium/fn/Solve.cpp) gives
**157.861746 GPa at the center and a radius of 6307.098 km**. After [vertex equilibration](../@simulation/src/initial-equilibrium/fn/Relax.cpp)
the 200-volume planet has an equivalent radius of **6309.825 km**. Its first tetrahedron recovers
**147.812647 GPa at 4950.310 K**. The first shell's half-mass point in the spherical calculation
is 150.835516 GPa at 5021.093 K. The motion solver uses the recovered material of every tetrahedron.

Use [the motion study](motion-reference.md) for the actual S07 distribution and S08 exchange.
Run `mise run test-integration --only initialReference` and
`.out/simulation/simulation-tests --only initialReference --verbose` for the
[separate spherical controls](../@simulation/test/initial-reference/InitialReferenceTests.cpp).
These start from `initialPlanet::Parameters{}` and use no seed, time step, display, 3D geometry or
world publication. Their midpoint comparison exercises S06 `hydrostatic::solveRadial`.
The historical sensitivity tables record the [S04 laws](thermodynamics.md) at `be625505`.
Extra digits expose numerical changes and carry no claim of experimental precision.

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

## Approved scenario and sensitivity

The first four rows use the [production default and three controls](../@simulation/test/initial-planet/ControlInputs.hpp). Vary the Fe fraction, potential temperature and mass separately. The default mass is 5.0763445 × 10²⁴ kg. A 10% decrease gives 4.56871005 × 10²⁴ kg. The last three rows use 0.88 M for comparison only. All rows use N = 1024.

| Mass | Fe | Potential T (K) | Central p (GPa) | Central T (K) | R (km) | U (10³¹ J) | Ω (10³² J) | Fraction above 136 GPa |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.85 M | 30% | 2400 | 160.08073 | 5240.049 | 6330.314 | 1.866243 | −1.693853 | 0.04928 |
| 0.85 M | 31% | 2400 | 161.93664 | 5284.346 | 6312.757 | 1.872818 | −1.698615 | 0.05414 |
| 0.85 M | 30% | 2500 | 158.57331 | 5204.141 | 6345.972 | 1.949060 | −1.690068 | 0.04563 |
| 0.765 M | 30% | 2400 | 145.60403 | 4898.910 | 6143.170 | 1.595107 | −1.412907 | 0.01429 |
| 0.88 M | 30% | 2400 | 165.24541 | 5363.519 | 6392.934 | 1.966815 | −1.798169 | 0.06291 |
| 0.88 M | 31% | 2400 | 167.18036 | 5409.915 | 6375.160 | 1.973973 | −1.803251 | 0.06806 |
| 0.88 M | 30% | 2500 | 163.59986 | 5324.115 | 6408.837 | 2.051645 | −1.794067 | 0.05891 |

At fixed mass, raising potential temperature lowers central pressure enough to lower the central coexistence temperature while increasing total internal energy. The center stays on the modeled melting curve. The actual fraction of each phase must still come from the entropy balance.

The default profile below samples the center and the lower-pressure side of each boundary. Fe is liquid throughout. The Fe column uses total volume. The final two columns use the mass and volume of silicate respectively.

| q | p (GPa) | T (K) | ρ (kg/m³) | u (MJ/kg) | Fe volume fraction | Silicate liquid mass fraction | Silicate liquid volume fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 160.080732 | 5240.049 | 6232.107 | 7.236946 | 0.168652 | 0.518498 | 0.528555 |
| 0.03686095 | 140.179993 | 4773.999 | 6017.154 | 6.376766 | 0.167127 | 0.809147 | 0.807327 |
| 0.03772697 | 139.873920 | 4768.475 | 6014.382 | 6.366040 | 0.167125 | 0.812385 | 0.810418 |
| 0.04928378 | 136 | 4732.524 | 5983.269 | 6.246789 | 0.167300 | 0.812575 | 0.810385 |
| 0.84123291 | 14.556438 | 2839.967 | 3928.767 | 1.907989 | 0.156803 | 1 | 1 |

### Coverage at interfaces

The [isobar checks](../@simulation/test/initial-reference/Compare.cpp) compare both sides at equal pressure. For the default, each cell below gives the result 1 MPa below and 1 MPa above the indicated pressure, in that order. The 136 GPa row tracks the pressure range of the model. It introduces no additional phase.

| Boundary (GPa) | Temperature (K) | Silicate liquid mass fraction | Change with increasing pressure |
| ---: | ---: | ---: | --- |
| 14.556438 | 2839.942 / 2840.001 | 1 / 0.999989 | First solid periclase |
| 136 | 4732.515 / 4732.533 | 0.812576 / 0.812575 | Model continuation |
| 139.873920 | 4768.465 / 4768.493 | 0.812385 / 0.812375 | Entry into solidus coexistence |
| 140.179993 | 4773.981 / 4774.022 | 0.809157 / 0.809283 | Change of coexisting solid |

- **Silicate.** At 140179993053.6 Pa ± 1 Pa on the 2400 K path, the two 30/70 densities are 6017.15442 and 6017.33617 kg/m³. The silicate liquid mass fractions are 0.80914656 and 0.80929824. Half the volume and joules of each 1 kg state together give 0.000166189003664 m³ and 6377117.624 J. Recovery places that inventory at the [solidus intersection](forsterite.md#solid-transition-at-melting-onset) with a liquid fraction between the two limits. The same check passes with 31% Fe. The 2500 K path crosses that pressure at 4935.434 K above onset and its midpoint inventory recovers on a smooth branch. The mathematical interface has zero mass in the radial integral. A finite sample carries two independent constraints, volume and energy. Pressure and an interior specific entropy alone cannot specify its phase amounts.
- **Iron.** The three [Fe intersections](iron.md) at 5.36028253, 7.34533884 and 79.68363932 GPa have excluded temperatures away from the hot paths. At each pressure and ±2 Pa the hot solution survives independent inversion and volume and energy recovery. The 30/70, 2400 K temperatures at the three pressures are 2586.260, 2646.681 and 4115.107 K.
- **Free surface.** Bisect the pressure at which the entropy at the common upper temperature reaches s₀, between 1000 and 5000 Pa. Both components are then liquid. The limits are 1506.608 Pa for either 2400 K case and 3126.082 Pa for 2500 K. Test rejection 0.1 Pa below each and recovery 0.1 Pa above. For the seven profiles the [pressure-band bound](thermal-limits.md#how-much-material-could-the-surface-approximation-affect) using the respective computed radius gives less than 9.1 × 10¹⁶ kg at 2400 K and 1.9 × 10¹⁷ kg at 2500 K below these guards, conditional on spherical balance through that band. No vapor or missing surface mass is modeled. At 128 shells the last occupied midpoint of the default profile is at q = 0.98837256, 0.996620 GPa and 2437.753 K. The outer face has 0 Pa and no material temperature.

### Finite sample after exchange

The following S04 regressions retain their original inventories from the uniform-shell start. Point identifiers and seed values describe those fixtures. The current column distribution changes the initial thermodynamic states.

The historical [point regression](../@simulation/test/mixture/SolidusIntersection.cpp) retains a fixed sample from the earlier uniform S07 defaults, eight shells, one refinement and the S08 exchange at seed 72057594037927978, amplitude 0.01 and length 3000000 m. Point 353 in layer 2 holds 1.6527180092269252 × 10²⁰ kg Fe and 3.8954765646839978 × 10²⁰ kg Mg₂SiO₄ in 92261043008569520 m³ with 3.5326422144683074 × 10²⁷ J. On `0faef89a`, the two-state solve gave volume residuals of +680315351536 and −20071412287872 m³ at consecutive binary64 pressures 140179993053.6026 and 140179993053.60263 Pa. No two-state choice there conserves both inputs.

Check the [three-state solution](mixture.md#two-solids-and-a-melt) independently. Use the analytic [Gibbs potentials](forsterite.md#common-potential) with decimal coefficients, bisect the derivative in residual periclase amount on [0,1] and solve melt minus bridgmanite Gibbs energy along the post-perovskite line by secants starting at 4600 and 4900 K. At 35 and 55 decimal digits the crossing rounds to 140179993053.60367 Pa and 4773.99907381382 K. At fixed p and T differentiate each minimized potential by centered differences for v and s. Halve steps of 1 Pa and 10⁻⁷ K twice. Derived u changes by less than 10⁻⁹ J/kg. The table gives the endpoints per kilogram of silicate.

| Endpoint | v (m³/kg) | u (J/kg) | s (J/(kg K)) | Liquid mass fraction |
| --- | ---: | ---: | ---: | ---: |
| A, post-perovskite and periclase | 0.0001898224167107904 | 6607530.147849 | 297.89626085 | 0 |
| B, bridgmanite and periclase | 0.0001917414873688398 | 6407227.147915 | 312.28929078 | 0 |
| C, melt and residual periclase | 0.0001977649331015075 | 7154379.819446 | 645.66163290 | 0.81281156655448 |

Use the unchanged S04 liquid Fe contribution of 15301454095528614 m³ and 4570193.951639858 J/kg. Subtract the Fe totals and divide by silicate kilograms to obtain `v*` and `u*`. Solve `(v*,u*) − A = b(B − A) + c(C − A)` directly. The determinant is 2.6403530192 m³ J/kg². The weights (1 − b − c, b, c) are (0.001052687764, 0.032398433023, 0.966548879213). The liquid fraction is 0.785622108665. This checks the silicate and the split independently of the enthalpy section. It reuses the Fe law and supplies no independent material calibration.

In a separate numerical sweep, take all triples of nonnegative integer weights totaling 128, normalized to one, for 1 kg of pure silicate. Repeat with total 32 for 0.3 kg Fe and 0.7 kg silicate. Form each volume and energy at the common intersection, recover, then request the recovered pressure, temperature and liquid fraction with the input joules. All 8385 and 561 cases respectively passed on macOS arm64 at `7fddc05e`. The largest absolute liquid fraction error was below 5 × 10⁻¹⁵. The regression allows 10⁻¹² on the edges for binary64 cancellation, tests the next energy outside each limit at half the melt endpoint share, and rejects an equal-volume control with multiple possible splits.

The [repeated-query controls](../@simulation/test/mixture/IntersectionReplay.cpp) include point 353 at seed 72057594037927978 and amplitude 0.0098771923669136209 and point 442 at seed 10290349555262773106 and amplitude 0.0099989269757371629, with the same geometry and length. Divide the published liquid kilograms by the component kilograms and request that fraction with the conserved energy at the recovered pressure and temperature. Check the original volume within 32 binary64 epsilons and energy within 16. The first inventory resolves on the lower-pressure two-state curve. Point 442 also tests the higher-pressure curve at amplitude 0.014529073925030358.

At `7fddc05e`, repeat the query twice for 513 equally spaced fractions from zero to the liquid fraction of C. At each fraction take the two solid limits and their mean specific energy, multiplying each component's energy by its mass before summation. Use 1 kg with 0%, 30% and 99% Fe, then 5.548194573910923 × 10²⁰ kg with 30% Fe. All 6156 cases passed. The largest absolute fraction error was 1.03 × 10⁻¹³ or less. At 99% Fe a small silicate mass makes the recovered fraction more sensitive to rounding of the total energy. These are numerical tests of the existing laws.

Using xmake release objects on one thread, the mean of 100 recoveries of point 353 changed from 7.364 ms per rejection at `0faef89a` to 0.206 ms per success at `fe0523b4`. Peak resident memory was 2.11 and 2.10 MB respectively. Repeating the point measurement at `7fddc05e` gave 0.132 ms and 2.10 MB. For a control prepare the same radial state and geometry once, recover the original inventories and repeat proposal, exchange, balance verification and recovery of all 1760 points for each seed 0, 42 and 43. Across three alternating runs at `0faef89a` and `fe0523b4`, median process user time changed from 3.28 to 3.34 s and median peak resident memory from 5.69 to 5.75 MB, respectively. Including seed 72057594037927978 in a separate run gave 7040 successful post-exchange recoveries. These measurements exclude the engine, graphics and independent gravity verification.

## Spatial error on the selected grid

### S07 spherical distribution

The radial refinement series used [RadialCheck.cpp](../@engine/test/motion-reference/RadialCheck.cpp)
at `ccdcbc8b` with `.out/engine/derivean-motion-reference-tests 200`. It solved each resolution
independently with the stated default mass, fractions, temperature, zero empty margin and 20 surface
triangles before 3D relaxation was added. The current study checks the nominal four-shell profile
directly from the actual S07 initialization against the same pressure integral. The table
uses signed differences relative to the N = 1024 pressure integral, taking the magnitude for each
binding energy before computing the percentage difference. Ω here is the radial binding estimate.
Use [the S05 energy of the actual polyhedron](planet-reference.md) for a moving inventory.

| S07 shells | Central pressure error MPa | Radius error m | U error % | Binding magnitude error % |
| ---: | ---: | ---: | ---: | ---: |
| 4 | −2218.985 | −23216.84 | −1.27265 | −0.40699 |
| 8 | −635.669 | −6767.11 | −0.52670 | −0.13167 |
| 16 | −151.571 | −3997.47 | −0.11097 | −0.03118 |
| 32 | −39.616 | −1765.77 | −0.02877 | −0.00836 |

At four shells the 21 S07 iterations produce a different pressure and energy for each part of the radial
column. The 42 S06 sweeps belong to a separate control. Run `.out/engine/derivean-motion-reference-tests 200`
for S07 and `.out/engine/derivean-planet-reference-tests 200 10` for the half-mass values.
The first face in each layer gives the following recovered pressures. The two sets of 3D values
refer to the same material owners just after column distribution at `980a9e2e` and after relaxation
at `455d2b41`. This changes their actual occupied volumes and energies. Other faces in a relaxed
layer can have different pressures. Check against `pressurePascalsByPoint` as in
[the S07 verification](../@simulation/src/initial-planet/fn/VerifyEquilibrium.cpp).

| Layer | Half-mass pressure GPa | Owners on the 200 mesh | Before relaxation GPa | After relaxation GPa |
| ---: | ---: | --- | --- | --- |
| 0 | 150.835516 | 0 | 151.169679 | 147.812647 |
| 1 | 127.838355 | 20, 21, 22 | 140.100429, 132.469606, 123.817448 | 142.120882, 132.444454, 122.440677 |
| 2 | 85.570991 | 80, 81, 82 | 102.527954, 90.095968, 76.858123 | 99.749353, 89.608172, 75.658971 |
| 3 | 27.620894 | 140, 141, 142 | 46.984228, 31.197600, 15.520451 | 43.896004, 30.826055, 15.323414 |

### S06 midpoint control and historical uniform-shell start

This older distribution used the same pressure throughout each shell. It gave a central pressure of
155.523100 GPa and an equivalent radius of 6295.579 km. Repeating the separate S06 solve with the
same inputs reproduced the four-, eight- and sixteen-shell errors below. At four shells, compare each
midpoint with the N = 256 reference at precisely the same q. Each pair is S06 / reference. The last column uses the mass of silicate alone. The phase amounts of the first shell are sensitive to the 4.40 GPa difference in pressure. The outermost midpoint still lies deeper than the disappearance of solid periclase. No occupied midpoint resolves the fully molten exterior in this discretization.

| q | Pressure (GPa) | T (K) | Density (kg/m³) | u (MJ/kg) | Silicate liquid mass fraction |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0078125 | 148.540 / 152.942 | 4967.303 / 5070.680 | 6106.627 / 6154.257 | 6.728245 / 6.919287 | 0.682506 / 0.618329 |
| 0.0703125 | 125.787 / 129.696 | 4634.520 / 4672.601 | 5898.280 / 5931.341 | 5.931733 / 6.052438 | 0.813369 / 0.813012 |
| 0.2734375 | 84.013 / 86.997 | 4170.801 / 4208.175 | 5486.825 / 5520.985 | 4.617932 / 4.714339 | 0.823702 / 0.822393 |
| 0.7109375 | 27.246 / 28.087 | 3206.322 / 3226.861 | 4423.796 / 4451.350 | 2.487374 / 2.526083 | 0.911087 / 0.907511 |

Solve the S06 control anew for each shell count. Against N = 1024 the absolute errors of the spherical solution are as follows. Energy differences use the corresponding reference magnitude.

| Shells | Central pressure (MPa) | Radius (m) | U (%) | Ω (%) |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 4557.632 | 34735.50 | 3.08671 | 0.84150 |
| 8 | 1503.160 | 3893.01 | 1.55004 | 0.31794 |
| 16 | 348.190 | 4086.22 | 0.32225 | 0.07204 |
| 64 | 24.428 | 868.04 | 0.02381 | 0.00534 |
| 128 | 6.043 | 194.27 | 0.00587 | 0.00133 |
| 512 | 0.393 | 10.40 | 0.00039 | 0.00009 |

The radius error grows slightly from eight to sixteen shells because volume errors cancel differently. Interpolate cumulative reference volume 4πr³/3 linearly in enclosed mass at each face and subtract successive values. In units of 10¹⁸ m³, the positive and negative volume errors at eight shells sum separately to +0.740 and −2.699. At sixteen shells the sums shrink to +0.167 and −2.224, yet the net deficit grows from 1.959 to 2.056. Repeating at N = 512 changes each sum by less than 0.001 in these units.

## Rejection at the original Earth mass

The integrated mass rises across the sampled 100, 120, 136, 150, 160 and 170 GPa trials on each path. The endpoint results at N = 1024 agree with N = 256 within 1.7 × 10⁻⁸ relative in mass. The sampled trend does not prove global uniqueness.

| Fe mass fraction | Potential T (K) | s₀ (J/(kg K)) | Mass at 170 GPa (10²⁴ kg) | Fraction of M | Central T (K) | Silicate liquid mass fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.30 | 2400 | 1064.179581 | 5.419464 | 0.907453 | 5477.617 | 0.388935 |
| 0.31 | 2400 | 1078.063199 | 5.351376 | 0.896052 | 5477.617 | 0.385345 |
| 0.30 | 2500 | 1127.598455 | 5.482059 | 0.917934 | 5477.617 | 0.582438 |

At M the [S06 iteration](initial-planet.md#coverage-of-the-original-earth-mass-input) rejects all three paths at four and 64 shells. Check the first shell's q interval, the Mg₂SiO₄ key, pressure above coverage, unsupported-state error and unavailable local temperature. The rejected trial pressure, rejected shell mass and difference between the table mass and M each describe different quantities. None measures the mass above 170 GPa in a converged planet.

Coarse discretization can conceal the failure. For example, at two shells the 2500 K input converges at 169.909 GPa. The [S07 coverage check](initial-planet.md#checking-pressure-coverage-before-publication) rejects it on refinement. A single shell fails in preparation.

**Sensitivity to missing compression data only.** To size a possible extension, let ρ₁₆₀ and ρ₁₇₀ be the two supported densities on the path. In the mechanical equations alone, beyond 170 GPa try ρ = ρ₁₇₀ + k (ρ₁₇₀ − ρ₁₆₀)(p/GPa − 170)/10 for k = 0, 1, 2. Split the integration at 170 GPa. Starting from 185 GPa, subtract 172 GPa times (computed mass/M − 1) until relative mass error is below 10⁻⁹. The factor approximates the inverse mass slope near 170 GPa. Repeating at N = 128 and 256 changed P by less than 0.022 MPa. The temperature column merely extends the 160–170 GPa coexistence slope of 23.9493 K/GPa. No thermodynamic solution, phase inventory, energy or physical uncertainty interval follows from these assumptions.

| Fe and potential T | Conditional P (GPa) | Conditional T scale (K) | Radius inside 170 GPa contour (km) | Enclosed mass (10²³ kg) |
| --- | ---: | ---: | ---: | ---: |
| 30%, 2400 K | 185.47–187.13 | 5848–5888 | 1659–1686 | 1.213–1.303 |
| 31%, 2400 K | 187.52–189.66 | 5897–5948 | 1754–1786 | 1.444–1.564 |
| 30%, 2500 K | 183.45–184.67 | 5800–5829 | 1562–1584 | 1.002–1.066 |

The [S04 calibration](forsterite.md#verification-and-limits) already depends on assumptions below its pressure ceiling. The [evidence](initial-evidence.md) distinguishes a model comparison from independent experimental validation. In particular the 136 GPa eutectic of 5420 ± 180 K in [Yao, Figs. 5.2 and 5.7](credits.md#condensed-magnesium-silicate) exceeds S04 onset near 4700 K. An equilibrium melt fraction at greater pressure remains poorly constrained.

## Numerical checks and cost

For 10²² kg at uniform 4000 kg/m³, the exact [sphere](credits.md#hydrostatic-controls) gives R = 841945.15048 m. At N = 256 the mass, radius and U for constant u = 1 MJ/kg agree within 10⁻¹² relative. These integrals reduce to constant reduced quantities and a quadratic energy slope. The quartic binding-energy slope gives a relative error of 1.24 × 10⁻⁸ against −3GM²/(5R), inside 2 × 10⁻⁸ at this third-order step size.

For all seven supported profiles compare N = 64, 128 and 256. Require at least fourfold reduction in successive changes of P, R, U and Ω, allowing margin against the third-order factor of eight. The 128 to 256 caps are 0.03 MPa, 1 m and 10⁻⁶ relative for both energies. At each production midpoint the two reference pressures must agree within 0.05 MPa. The maximum measured difference there was 0.01793 MPa. To reproduce the extended study, evaluate `matchMass(path, massKilograms, 170.e9, resolution)` for the same seven profiles at 512 and 1024 as well. Use `fromCenter(path, 170.e9, resolution)` for the pressure ceiling. The table shows the largest absolute changes over the seven solved profiles. The energy columns are relative to the finer result.

| N | ΔP (Pa) | ΔT at center (K) | ΔR (m) | Relative ΔU | Relative ΔΩ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64 → 128 | 128912 | 0.003093 | 3.910 | 1.91 × 10⁻⁶ | 3.60 × 10⁻⁶ |
| 128 → 256 | 16878 | 0.000405 | 0.463 | 2.50 × 10⁻⁷ | 4.61 × 10⁻⁷ |
| 256 → 512 | 2219 | 0.000054 | 0.059 | 3.25 × 10⁻⁸ | 5.90 × 10⁻⁸ |
| 512 → 1024 | 281 | 0.000007 | 0.0074 | 4.09 × 10⁻⁹ | 7.40 × 10⁻⁹ |

Against N = 256 compare all S06 midpoints at equal q. The table gives maxima over all seven profiles. The phase columns are absolute errors in the component liquid fractions. The largest entropy discrepancy at the production points was 5.01 × 10⁻¹² J/(kg K).

| Shells | Pressure (MPa) | T (K) | Density (kg/m³) | u (J/kg) | Mass fraction | Volume fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 4687.85 | 111.368 | 51.543 | 208144 | 0.066963 | 0.063787 |
| 8 | 1564.14 | 37.458 | 17.275 | 71129 | 0.021593 | 0.020598 |
| 16 | 374.73 | 8.988 | 4.141 | 17135 | 0.005107 | 0.004879 |
| 64 | 26.38 | 0.633 | 0.292 | 1208 | 0.000361 | 0.000344 |
| 128 | 6.521 | 0.157 | 0.074 | 299 | 0.000090 | 0.000085 |

Use second-order midpoint budgets C/n² in S06 shell count n. The ceilings round up the measured error coefficients with margin for placement of transitions. For local properties take C = 200 GPa, 4000 K, 3000 kg/m³, 9 MJ/kg and 2.5 for either fraction. For the whole sphere use 130 GPa and 5 × 10⁶ m, with at least twofold error reduction from 16 to 64 and 64 to 128 shells. At four and eight shells enforce the same C/n² limits without assuming monotonic reduction. Relative coefficients for volume, U and Ω are 2.5, 1.5 and 0.4. The mass allowance of 4 × 10⁻¹⁵ covers binary64 products and summation. These are regression budgets for the stated resolutions. They do not establish uniform convergence of pointwise phase amounts across a jump.

On macOS arm64 release, `mise run test-integration --only initialReference` took 8.98 s for 19,645 checks including incremental build. The separate verbose process took 8.85 s and 3.41 MB peak resident memory. Before adding the 10% mass decrease and the four- and eight-shell comparisons, the same task took 7.70 s for 15,998 checks at `e2a36041`.

A separate sweep of `solveRadial` at 4 through 512 shells by powers of two took 14.72 s with 3.24 MB peak resident memory for 80 attempts. At all eight resolutions each of the three M inputs was rejected and all seven lower-mass profiles converged. The five-resolution reference sweep including 1024 took 23.37 s and 2.46 MB. These measurements cover the test processes with xmake-built CPU objects, excluding compilation and 3D initialization.
