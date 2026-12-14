# An isolated pulsating gas sphere

The [standalone reference](../@simulation/test/motion-reference/MotionReferenceMain.cpp) tests the S10 mechanical step with a synthetic compressible material. There is no seed, surface projection, clock controller or game setting. The S01 inputs contain tetrahedra, masses, energies and momenta. The [material callback](../@simulation/test/motion-reference/ReferenceGas.cpp) reads the current fields. Only the test that reads the results knows the analytical trajectory.

From the repository root, configure the [simulation module](../@simulation/mise.toml) and run the non-default binary. The same executable starts with the [two-layer control](motion-layers.md).

```sh
mise -C @simulation run configure
(cd @simulation && XMAKE_CONFIGDIR="$PWD/../.out/simulation/xmake" xmake build -y -j2 simulation-motion-reference)
/usr/bin/time -l .out/simulation/simulation-motion-reference
```

## Physical control

Use SI units. The [S10 case](https://github.com/marek-hanzal/derivean/issues/474) specifies M = 10²² kg, ρ₀ = 4,000 kg/m³, initially zero internal velocity and the ideal gas relation p = (γ − 1)ρu with γ = 5/3 and specific internal energy u in J/kg. [Grosheintz-Laval and Käppeli (2019), Eq. 2.3](https://arxiv.org/pdf/1807.04074#page=3) gives this closure. Set the temperature scale with a constant heat capacity at fixed volume of 1,000 J/(kg K) and the entropy zero at 1 K and 1 kg/m³. These arbitrary choices cancel in pressure and adiabatic sound speed. There are no condensed phases. Require finite positive density, energy, pressure and sound speed.

For an isolated smooth inviscid flow take [Mullen, Hanawa and Gammie (2021), §2.1, Eqs. 1–11](https://arxiv.org/pdf/2012.01340#page=3). Combining continuity with momentum gives the material acceleration −∇p/ρ + **g**. Subtract the kinetic-energy equation from the total fluid energy equation. A material mass then obeys du = −p d(1/ρ). Thus p/ρ^γ is constant along each trajectory and the squared sound speed at fixed entropy is γp/ρ. The initial pressure varies with radius at uniform density. The entropy consequently varies across the body. The constant-entropy reconstruction in [Grosheintz-Laval and Käppeli, §§2.1.2–3, Eqs. 2.12 and 2.18](https://arxiv.org/pdf/1807.04074#page=6) would impose an incompatible equilibrium here. The field also changes as matter moves. The pressure vanishes at the smooth boundary, whose outside is vacuum.

The [S05 constant](credits.md#physical-constants-and-blackbody-color) is G = 6.67430 × 10⁻¹¹ m³/(kg s²). The measured standard uncertainty of 0.00015 × 10⁻¹¹ in the [CODATA table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) would enter all predictions together. Keep G fixed for numerical comparisons. Define

- R₀ = (3M/(4πρ₀))^(1/3) in m, k = GM/R₀³ in s⁻² and v₀ = R₀√k in m/s.
- p₀(r) = b ρ₀ k (R₀² − r²)/2 in Pa. Only the initial energy depends on b.
- B = 3GM²/(5R₀) in J. The smooth binding energy is −B from the [uniform sphere integral](gravity-spheres.md#smooth-references).

Under a uniform expansion **x** = a **x**₀, a material volume scales by a³. Hence ρ = ρ₀/a³, p = p₀/a⁵ and the pressure acceleration is bk **x**₀/a³. The [uniform sphere theorem, Newton, Book I, Proposition LXXIII](https://17centurymaths.com/contents/newton/book1s12.pdf#page=5) gives **g** = −k **x**₀/a². Together these give a″ = k(b/a³ − 1/a²), starting at a = 1, a′ = 0. Multiplication by 2a′ and integration yields

```text
(a′)²/k + b/a² − 2/a = b − 2.
```

For 0 < b < 2 set d = 2 − b, e = b − 1 and solve E − e sin(E) = √k d^(3/2) t on the first cycle. Direct differentiation gives

```text
a  = (1 − e cos(E))/d
a′ = √(k d) e sin(E)/(1 − e cos(E)).
```

These expressions satisfy the integral, initial conditions and acceleration, including the continuous limit at the turns. The angle equation has derivative at least 0.9 in the three runs. [The evaluator](../@simulation/test/motion-reference/ExactMotion.hpp) bisects [0,2π] 64 times. Exact real arithmetic would leave less than 4 × 10⁻¹⁹ rad. Binary64 rounding dominates. Over 129 equally spaced times through the cycle, allow 2 × 10⁻¹⁴ for the dimensionless integral and turning scale, about 90 binary64 spacings at one for the arithmetic and trigonometric evaluations. The zero-speed check allows 10⁻¹⁰ m/s or about 10⁻¹³ v₀. No rounded numbers below enter the comparisons.

| b | First nontrivial turning time in s | Equal-volume radius in m |
| --- | ---: | ---: |
| 1 | None | 841945.150480315 |
| 0.9 | 2575.03823999714 | 688864.214029348 |
| 1.1 | 3479.43675154683 | 1029044.07280927 |

A turn occurs at E = π with a = b/(2 − b). The equilibrium case has constant a. The test claims neither stability against arbitrary perturbations nor applicability through shocks, phase changes or loss of the vacuum boundary. The gas is a verification of the equations. Experimental checks of S04 materials have separate coverage.

## What the three-dimensional input resolves

The [initial conditions](../@simulation/test/motion-reference/SphereConditions.hpp) and [ideal gas](../@simulation/test/motion-reference/ReferenceGas.hpp) are independent of the analytical evaluator. The [initial inventory](../@simulation/test/motion-reference/SphereInventory.cpp) uses the [equal-volume S06 triangulation](hydrostatic-geometry.md) and divides each radial frustum into three tetrahedra. With F angular faces and L layers this gives F(3L − 2) points. The smallest run uses F = 20 and L = 2. This gives a central vertex, a complete interior ring of directions and a moving exterior with 20 triangles. A single radial layer would leave no intermediate nodes. The S06 antipodal line order selects the common diagonals only at construction. The mechanical degrees of freedom have no imposed radial alignment, pairing or time-dependent symmetry.

A finite flat-faced mesh cannot exactly match both the spherical surface and the enclosed mass at uniform density. For 0 ≤ q ≤ 1 the nested similar polyhedron at scale q encloses q³ of the mass, exactly as does the smooth surface at radius qR₀. Preserve two properties of the initial quadratic profile under projection onto that mesh.

1. Within each angular sector the underlying polynomial varies with squared Euclidean radius so its gradient is radial.
2. On each plane section q of that sector, the mean is p₀(qR₀) for **every** q. The section areas scale as q² and the plane spacing is proportional to dq. This preserves the spherical energy integral in every shell.

For the three outer vertices **y**ᵢ of the sector let D = mean(|**y**|²) on their triangle. Its three equally weighted edge midpoints integrate squared radius exactly. In triangle barycentric coordinates the mean squared weight is 1/6 and the mean product of distinct weights is 1/12, both recovered by those midpoints. Then the mean squared radius at q is q²D. The unique quadratic meeting the two conditions above assigns each tetrahedron the following integral using [Powell and Abel, Eq. 3.3](https://arxiv.org/pdf/1412.4941#page=15).

```text
mean(r²) = (|Σ xᵢ|² + Σ |xᵢ|²)/20
U = V b ρ₀ v₀² (1 − mean(r²)/D) / (2(γ − 1)).
```

D is a property of the initial mesh. Its difference from R₀² is a projection error. On the 20-face mesh D/R₀² is about 1.0111. The polynomial can be negative near protruding corners. Only the volume averages enter S01, and the fixture rejects any nonpositive mean. There is no negative gas trace or pressure correction during motion. Independently, integrating p₀/(γ − 1) against 4πr² dr from 0 to qR₀ gives bB(5q³ − 3q⁵)/4. Compare this and the enclosed mass at every shell. The 10⁻¹³ whole-inventory allowance covers 320 positive additions and initial geometric rounding. The initial 10⁻¹⁴ mass check uses a compensated sum. Once the step starts, there is no shell constraint or projection.

The pressure on the occupied side is sampled separately from the zero external traction. A tetrahedron touching the free boundary by a face carries its interior mean pressure. Check its initial value independently by computing D from the full sector volume mean multiplied by 5/3, and sampling the outer tetrahedron at the four points **c** + (**x**ᵢ − **c**)/√5 for centroid **c**. Their equally weighted mean and variance reproduce the tetrahedral first and second moments. Then compare the occupied trace to its initial average under adiabatic dilation. The distinction between initial shape error and subsequent residual velocity follows the question in [Reinhardt and Stadel (2017), §2 and Fig. 2](https://arxiv.org/pdf/1701.08296#page=4). Their SPH velocity cutoff for a granite impact is inapplicable.

## Independent observations

The [reader](../@simulation/test/motion-reference/SphereReading.cpp) uses S01 corner traces, independently of the mechanics velocity reconstruction. Uniform mass in each tetrahedron stays uniform under affine deformation. For affine f and g, Eq. 3.3 above gives mean(fg) = mean(f) mean(g) + Σ(fᵢ − mean(f))(gᵢ − mean(g))/20. Integrate |**v**|²/2 and **x** × **v** with that identity, including motion within each tetrahedron. Angular momentum is about the fixed initial center. The kinetic energy includes translation. Compare to the smooth values

```text
U = bB/(2a²)      K = 3M(R₀ a′)²/10 + M |V|²/2      W = −B/a
```

where **V** is the imposed uniform velocity. Only the S05 endpoint energy of the actual field enters the measured sum. It includes self interactions once. Compare the energy difference over each observation interval and the cumulative difference against half the sum of absolute changes in U, K and W. The independent check allows 0.001 of that exchange, the [default relative resolution](../@simulation/src/planet-motion/schema/MotionLimits.hpp) of the mechanical step, plus 10⁻¹¹ B for subtraction and reduction of the much larger inventories. The step's own checks cover its internal subdivisions. Exact point and component identity is required. Angular momentum, momentum and center errors allow 10⁻¹⁰ of M R₀ v₀, M v₀ and R₀, respectively. This reserves roughly 450,000 binary64 spacings at the stated scales across point traces, reductions and repeated updates.

Differentiate the actual tetrahedral determinants with the three edge-velocity differences. Sum dV/dt and divide by 4πR² to obtain the speed of the equal-volume radius R. Find the first change of sign in that measured speed, interpolate the zero linearly and integrate that linear speed to the turn. The last sample must have reversed direction and moved back. At each observation the [profile comparison](../@simulation/test/motion-reference/SphereProfile.cpp) checks all corners relative to the measured center and bulk velocity, all mean pressures and the surface traces. It reports the peak error at vertices and exposed face centroids against the smooth radius separately from departures from a uniform dilation of the initial mesh. Report transverse speed and the initial pressure plus gravity residual independently.

## Resolution and acceptance scales

For b = 1, 0.9 and 1.1 use the same observation times 0, 150, …, 4,200 s. The clock of the test drives equal observation intervals that straddle both predicted turns. The mechanical law chooses its own substeps in each interval. Repeat with a cap at the smaller of 30 s and half the longest accepted substep of the first run. The 30 s cap keeps the first interval on a common time partition across the three meshes. For each b repeat the original run with **V** = (128, −96, 64) m/s. All input masses and internal energies remain fixed. Measure crossings in the original S01 partition with 200 km cells. After 4,200 s the imposed center displacement is (537.6, −403.2, 268.8) km. The [mechanical step](../@simulation/src/planet-motion-step/fn/DisplaceMatter.cpp) rebuilds its own [index](../@simulation/src/planet-motion-field/fn/MotionLayout.cpp) on the actual moving supports. Its bounds and cell width can change, so the count uses the initial planes fixed in space. Compare all corner positions and velocities after removing the measured center and bulk velocity, and all material pressures without a correction.

The tolerances below are numerical screening limits for these two 10% perturbations. They express the resolving power needed to tell the two signals apart and to distinguish them from the equilibrium control. No trajectory enters a force, a substep decision or a production parameter.

- The imposed acceleration at R₀ is 0.1 kR₀. Require the peak initial volume-average vector error below 0.03 kR₀ in all three cases. The perturbations give an excursion of 0.182 or 0.222 R₀ and a characteristic speed of 0.1 v₀. Require the radius and its speed within 0.05 R₀ and 0.03 v₀ throughout. The interpolated turn must be within one quarter of the excursion in position and 10% of the turn time. The 150 s bracket is 4.3–5.9% of those times.
- Initial facets already differ from the smooth radius. Test the vector displacement from each corner's actual initial position under the analytical dilation. Allow 0.08 R₀ and 0.05 v₀ including distortion. Errors from nonuniform deformation alone must stay under 0.04 R₀, and transverse speed under 0.025 v₀. At the central vertex no radial direction exists. Record the full velocity there and include it in the vector bound. In the smooth problem a 5% R₀ shift at the smallest scale a = 0.818 can change pressure by a factor (0.818/0.768)⁵ ≈ 1.37. Allow 40% for local mean pressures, including at the occupied boundary. A state with unchanged pressure after either full excursion would miss by more than 60%.
- The potential varies as 1/a and internal energy as 1/a². At a = 0.818 the radius allowance corresponds to about 0.08 B in potential energy or 0.09 B in internal energy. Require 0.07 B and 0.08 B, respectively. A speed error of 0.03 v₀ at 0.11 v₀ corresponds to 0.00375 B in kinetic energy. Allow 0.005 B including nonuniform motion. The separate interval conservation check uses the actual exchange.
- For time refinement require differences below 0.005 of R₀ and v₀, one twentieth of the velocity signal, and 0.025 of the equilibrium central pressure from the fifth power. For rigid translation the internal equations are unchanged. Require 10⁻⁹ of those length and velocity scales and 5 × 10⁻⁹ of the pressure scale. This reserves a factor ten beyond the bulk momentum and center budgets for reconstruction and conditioning near the boundary.

## Mesh sensitivity

Measurements below use `a40a3c81` on macOS arm64, Apple M3 Max, release. At 150 s compare angular refinement and radial refinement separately with exactly five accepted 30 s substeps in every case. An initial cap of 37.5 s gave four accepted substeps for 80 cells and five for 200 cells in equilibrium. That comparison failed the time partition check. The [driver](../@simulation/test/motion-reference/MotionReferenceMain.cpp) checks identical subdivision against the time-refined 80-cell trajectory for the same b. The inner trace column reports the highest occupied pressure on a free face initially. The smooth surface and the vacuum exterior have 0 Pa. Acceleration errors use cell averages. The last two columns give absolute errors of the equal-volume radius and the largest velocity vector error over all corners.

| b | F × L | Cells | Initial acceleration error (m/s²) | Initial raw surface error (m) | Initial inner trace (MPa) | Radius error at 150 s (m) | Velocity error at 150 s (m/s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 20 × 2 | 80 | 0.008790 | 153281 | 371.87 | 157.77 | 5.104 |
| 1 | 20 × 4 | 200 | 0.015232 | 153281 | 199.63 | 222.13 | 8.484 |
| 1 | 80 × 2 | 320 | 0.008468 | 38841 | 361.45 | 15.32 | 3.873 |
| 0.9 | 20 × 2 | 80 | 0.008845 | 153281 | 334.68 | 169.79 | 5.326 |
| 0.9 | 20 × 4 | 200 | 0.016136 | 153281 | 179.66 | 234.50 | 8.752 |
| 0.9 | 80 × 2 | 320 | 0.007501 | 38841 | 325.30 | 16.01 | 3.322 |
| 1.1 | 20 × 2 | 80 | 0.009147 | 153281 | 409.05 | 145.83 | 4.884 |
| 1.1 | 20 × 4 | 200 | 0.014330 | 153281 | 219.59 | 209.85 | 8.219 |
| 1.1 | 80 × 2 | 320 | 0.009435 | 38841 | 397.59 | 14.69 | 4.418 |

Increasing radial resolution at fixed coarse angular shape improves the boundary pressure trace and **increases** the peak acceleration error, radius error and corner velocity error in all three cases. Angular refinement reduces the absolute shape error by about a factor of four and the radius error by about ten. It also raises the equilibrium transverse speed at 150 s from 1.76 to 3.09 m/s. Neither test establishes monotone convergence of all pointwise fields. They cover the first interval only. The coarse 153 km vertex offset is comparable to the nominal contraction. Quoting the error of the equal-volume radius alone would miss this limitation.

To reproduce the sensitivity to the initial pressure projection, use the same 80-cell S06 mesh and replace mean(r²)/D at initialization with mean(q²) for q interpolated affinely within each sector. For vertex radii divided by the polyhedron circumradius, qᵢ, use ((Σ qᵢ)² + Σ qᵢ²)/20. This preserves the shell integral and gives a gradient normal to planar sections. Use the same `followSphere` and `measureProfile` functions for 28 observation intervals with a 150 s cap. The boundary quadrature above applies only to the radial polynomial.

In equilibrium the alternative projection raised peak transverse speed from 5.17 to 23.29 m/s over 4,200 s. Both runs took 56 steps of 75 s. At b = 0.9 the maximum velocity error rose from 13.90 to 29.37 m/s. In that case the mechanical solver also changed the step count from 76 to 77. All three velocity components evolve freely. The selected projection preserves the direction of the prescribed radial gradient.

## Motion over 4,200 seconds

The 80-cell trajectory has 29 samples. For each b the first run starts at rest. The finer time partition and the rigid translation each use exactly the same mesh. The table gives peak absolute errors over the initial run. The relative pressure error compares each occupied mean to its own adiabatic prediction. The last two columns isolate the nonspherical response, comparing actual displacement to dilation at the **measured** radius and velocity to the initial radial direction.

| b | Radius (m) | Radius speed (m/s) | Corner displacement (m) | Corner velocity (m/s) | Pressure | Deformation (m) | Transverse speed (m/s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 7648 | 5.45 | 13611 | 9.67 | 6.38% | 5072 | 5.17 |
| 0.9 | 7071 | 8.25 | 11322 | 13.90 | 6.82% | 3968 | 6.80 |
| 1.1 | 12522 | 5.05 | 20860 | 8.23 | 7.72% | 6349 | 4.54 |

Both perturbed runs reverse and move back before the last observation. In equilibrium the peak drift is 0.91% of R₀. The initial acceleration residual in the mesh table is already nonzero before integrating time. From rest, the largest equilibrium corner speed reaches 5.18 m/s at 150 s and peaks at 9.67 m/s within the observation window. Including the initial shape difference, the largest distance errors at the actual surface are 166.79, 154.46 and 205.19 km for b = 1, 0.9 and 1.1. The displacement column follows each corner from its own initial position.

| b | Longest step (s) | Accepted steps | Turn bracket (s) | Turn time (s) | Turn radius (m) |
| --- | ---: | ---: | --- | ---: | ---: |
| 0.9 | 75 | 76 | 2550–2700 | 2613.56 | 694067 |
| 0.9 | 30 | 140 | 2550–2700 | 2614.47 | 694174 |
| 1.1 | 75 | 56 | 3450–3600 | 3523.59 | 1038990 |
| 1.1 | 30 | 140 | 3450–3600 | 3523.49 | 1039083 |

The initial and time-refined equilibrium runs took 56 and 140 steps. Reducing the maximum step from 75 to 30 s moved the turns by less than a second. Both times stayed 38–45 s later than the smooth values. Time refinement alone does not remove this bias. Peak differences between time partitions were 117, 156 and 142 m at the corners, 0.565, 0.604 and 0.324 m/s in velocity and 1.350, 3.023 and 0.582 MPa in pressure for b = 1, 0.9 and 1.1 respectively.

In the 80-cell runs from rest, point 0 follows an interior tetrahedron centroid and point 3 the exposed face centroid in its sector. The values in each pair are at 1,500 s and 4,200 s. Negative speeds are inward. Pressures refer to the material side. The output also follows points 8 and 11 in a different direction. In the contraction run at 1,500 s the latter face had radial speed −84.03 m/s and pressure 567.38 MPa.

| b | Point | Distance to center (km) | Radial speed (m/s) | Pressure (MPa) |
| --- | ---: | --- | --- | --- |
| 0.9 | 0 | 267.17 → 281.20 | −30.87 → 24.38 | 2051.54 → 1583.89 |
| 0.9 | 3 | 711.71 → 751.30 | −84.47 → 75.15 | 564.08 → 428.44 |
| 1.1 | 0 | 326.72 → 360.74 | 31.91 → −15.75 | 915.12 → 559.01 |
| 1.1 | 3 | 871.26 → 963.20 | 82.15 → −37.05 | 250.67 → 150.56 |

Each translation changes more than 8,300 sampled corner cell assignments, counting shared corners once per owner and observation. Across the three pairs, internal position, velocity and pressure differ by at most 1.92 × 10⁻⁸ m, 1.78 × 10⁻¹¹ m/s and 6.66 × 10⁻⁵ Pa.

Across the nine complete runs the [independent balance](../@simulation/test/motion-reference/SphereTrajectory.cpp) found unchanged constituent inventories, momentum error at most 1.32 × 10⁹ kg m/s, angular momentum error at most 1.06 × 10¹⁵ kg m²/s and center error below 3.56 × 10⁻¹⁰ m. Peak interval energy residual was 1.385 × 10²² J or less. The largest ratio to interval exchange plus the subtraction floor was 0.000302. In the initial contraction run the signed residual after 4,200 s was −7.12 × 10²² J against 1.81 × 10²⁷ J of accumulated exchange.

## Cost and reproducibility

On the machine above the full binary including layers took 298.60 s wall time, 190.78 s user CPU and 0.99 s system CPU. Maximum resident set size was 22,069,248 bytes. The nine 4,200 s trajectories and six 150 s spatial comparisons together accepted 826 sphere substeps with no retries. This includes repeatedly constructing initial fields and retaining complete observations for the trajectory comparisons. It excludes compilation and the separate alternative projection diagnostic.

The 80-cell runs from rest took 10.58, 20.64 and 27.20 s for b = 1, 0.9 and 1.1. With the smaller time cap they took 25.63, 29.75 and 59.84 s. Concurrent work varied during this single measurement. The timings give the cost of the local test and cannot predict a planetary history. An isolated sphere run at `d967cc23` gave identical printed sphere diagnostics after removing wall times, including the pressure probes, turn estimates and balance errors. The test makes no claim of bitwise identity between different code revisions.
