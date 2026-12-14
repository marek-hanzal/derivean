# Hydrostatic balance on the occupied mesh

[`assessHydrostaticBalance`](../@simulation/src/hydrostatic-balance/fn/Balance.hpp) checks a single unpublished [S01 inventory](matter.md). This is an initialization check for an isolated, spherical, nonrotating hydrostatic model without atmosphere, tides or shear strength. It assumes the center-out conforming tetrahedra and corner order of [the mesh builder](../@simulation/src/hydrostatic-geometry/fn/HydrostaticGeometry.cpp). Later evolution may have arbitrary geometry and unbalanced forces. It never uses this reconstruction to reset matter or pressure.

Give the check the validated immutable fields, the shell index of every point and its pressure in Pa [recovered by S04](../@simulation/src/hydrostatic-material/fn/Material.cpp) from the same fields. The radial solution stays outside the function. Ideal incompressible test matter has no inverse for pressure and cannot supply this column from local data. The [analytical controls](credits.md#hydrostatic-controls) distinguish that case.

## Pressure on a shared face

The [pressure calculation](../@simulation/src/hydrostatic-balance/fn/PressureForces.cpp) uses each point's mass divided by its occupied volume for density ρ in kg/m³. Let V be the cumulative tetrahedral volume in m³ through one shell. Its equivalent radius in m is r = (3V/(4π))^(1/3). The material sample represents half the shell mass. The shell conversion distributes that mass uniformly by volume, so evaluate its radial coordinate at half the increment of V. These coordinates label the material samples. All areas and directions come from the actual corners.

For a face between shells, take the samples in the two tetrahedra touching the face. A minus sign denotes the inner one and a plus sign the outer one. If the interface coordinate is b, form

- w₋ = ρ₋ (b² − r₋²), w₊ = ρ₊ (r₊² − b²), both in kg/m.
- pᵦ = p₋ + (p₊ − p₋) w₋ / (w₋ + w₊).

This interpolation follows from [Seager et al. §2, equations 1–2](credits.md#hydrostatic-equilibrium). In a sphere dp = −(Gm/(2r³)) ρ d(r²). Approximate the continuous coefficient m/r³ as constant **between those two samples** and eliminate it using their pressure difference. The approximation is exact for uniform density and allows a density jump with continuous pressure. Rapid variation in mean enclosed density requires finer radial spacing. No gravitational force or potential enters the interpolation. The free boundary has p = 0 Pa. Each positive-volume sample must have positive pressure.

Within an angular column use a local affine coordinate t with zero on the inner triangle and one on the outer triangle. The central column has a single inner vertex at the origin. Write a and b for the equivalent inner and outer radii, s = (rₘ − a)/(b − a) for the radial position of the half-volume sample, and pₘ for its recovered pressure. Reconstruct the quadratic through the three pressures separately in each tetrahedron,

- p(t) = (1 − t) p₀ + t p₁ + C t(1 − t).
- C = [pₘ − (1 − s) p₀ − s p₁] / [s(1 − s)].

At the center impose dp/dt = 0, giving p₀ = p₁ + (pₘ − p₁)/(1 − s²). This avoids a division by radius. Require p₀ > pₘ > p₁ for occupied samples. The reconstructed values are temporary face quadrature data. They never enter a material state or a subsequent step.

On a triangular face with k outer vertices the area mean of t is k/3. At k = 1, t is a barycentric coordinate. The mean of t(1 − t) is ∫₀¹ 2t(1 − t)² dt = 1/6 by slicing the triangle parallel to the opposite edge. At k = 2 exchange t and 1 − t. The mean vanishes at k = 0 and k = 3. This integrates the polynomial exactly on each planar face. On a shared lateral face average the two estimates. Both sides of a radial interface already use the same pᵦ. Match the three corners in S01 canonical order, multiply the mean pressure once by the inward area vector and add opposite forces to the two neighbors. Reject an unpaired interior face. Vacuum contributes no traction.

## Local force test

With outward normal **n**, [Mullen, Hanawa and Gammie §2.1, equations 3, 6 and 11](credits.md#isolated-gravitational-field) at rest give

- **P**ᵢ = −∮ᵢ p **n** dA and **F**ᵢ = ∫ᵢ **g** dm in N.
- **g** = −∇Φ and U = ½ ∫ Φ dm in J.

[Gravity mechanics](gravity.md#mechanical-results) integrates over the original volumes once. It returns **F**ᵢ, the source handle for point readings and the gravitational energy including self interactions. Keep that energy separate from S04 internal energy. The check applies no force, heat or time step. A centroid reading would not in general equal **F**ᵢ/mᵢ.

Require eᵢ = |**P**ᵢ + **F**ᵢ| / |**F**ᵢ| ≤ ε on **every** tetrahedron. The caller specifies 0 < ε < 1. Each finite volume has its centroid away from the origin. Reject undefined load directions. The geometric bound on the angle between **P**ᵢ and −**F**ᵢ is arcsin ε, since **P**ᵢ lies inside the ball of radius ε |**F**ᵢ| about −**F**ᵢ. The relative difference in lengths is at most ε. Report both observed maxima independently, using atan2 of the cross-product length and dot product of unit vectors for the angle. A zero resultant over a whole shell cannot establish this condition.

Also report the maximum residual acceleration in m/s² and the mass-weighted root mean square √(Σᵢ |**P**ᵢ + **F**ᵢ|²/mᵢ / M) divided by GM/R². Here M and R come from the occupied points. [CODATA 2022](credits.md#physical-constants-and-blackbody-color) gives G = (6.67430 ± 0.00015) × 10⁻¹¹ m³ kg⁻¹ s⁻². S05 supplies the central value. Its uncertainty does not set the discretization budget. Failed checks return a reason and the measurements on a residual overrun.

When S05 cannot integrate a pair, [`gravityMechanicsWithDiagnostics`](../@simulation/src/gravity/fn/Gravity.hpp) carries both zero-based S01 indices through [`BalanceError`](../@simulation/src/hydrostatic-balance/schema/BalanceError.hpp) as `point` and `otherPoint`. The caller maps each one to its own mass interval, pressure and temperature. A self interaction repeats one index. A failure confined to one source provides only `point`. A global failure leaves both absent. Unresolved gravity has no force residual to report. The text-only S05 entry point retains the same reason.

## Resolution budget

These are numerical regression budgets for the specified controls. A faceted body with a projected spherical pressure is only approximately static. Even with exact material samples the normal to a planar shell face generally misses the direction toward the center of a tetrahedron.

An independent scale for that effect follows from the [uniform sphere](credits.md#hydrostatic-controls). Take four shells of equal radial thickness, R = 1 for the dimensionless calculation. In one angular column write **n** for the unit normal to the outermost face and h for its signed distance from the origin. Parallel triangular interfaces give the affine radial coordinate (**n**·**x**)/h. The uniform-sphere pressure is quadratic in that coordinate, exactly reproduced by the three-point interpolation. Its outward acceleration in units of GM/R² averages to **v** = **n** (**n**·**c**)/h² over a tetrahedron of centroid **c**. The smooth interior gravity in the same units averages to −**c**. Enumerating the actual [tetrahedra](../@simulation/src/hydrostatic-geometry/fn/HydrostaticGeometry.hpp) gives maxima of |**v** − **c**|/|**c**| of 0.318852, 0.160161 and 0.081089 for 20, 80 and 320 surface triangles. This calculation needs neither S04 nor S05.

Use 1/3 at 20 triangles, rounding the geometric scale up to a simple fraction. Halve the budget with each edge subdivision because the error in direction is first order in the angular spacing. This gives 1/6 and 1/12 on the two finer meshes. These are explicit choices for testing these resolutions, with no universal bound on other materials, shell spacings or geometric distortions. A stricter requested ε can reject a converged radial solution. Preserve that rejection and refine the relevant dimension.

## Reproduction and limits

Measurements on macOS arm64 at `c67371e8` use one release process per row, one worker, no seed or time advance. All inputs have 10²² kg, a 4 GPa initial estimate, 128 iterations available and radial relative tolerance 10⁻¹². Use `uniformCubeRootMass` in each layer. Fe has four shells. The mixed control at 2400 K assigns half the mass to pure Fe and the rest to 30/70 Fe/Mg₂SiO₄ by mass with equal shell counts in the two regions. The four-shell solutions took 8 sweeps for Fe at 1500 K and 9 for each 2400 K case. Eight mixed shells took 10.

1. Run [`solveRadial`](../@simulation/src/hydrostatic/fn/Radial.hpp) with `evaluateMaterial`. Pass each shell's components, volume and internal energy to `buildHydrostaticGeometry` with 0, 1 or 2 surface refinements and zero empty margin.
2. Build the S01 view with `makeMatterView(points, 1, layout)`. Use `recoverMaterialStates(*fields)` and pass only its pressure column, the original fields, the point mapping and ε to `assessHydrostaticBalance`. Require the resolution-specific limit at the call site.
3. Time the balance call separately. Total wall time and maximum resident memory from `/usr/bin/time -lp` include all preceding stages. These are single runs outside the frame loop and exclude graph scheduling and display. The 3,200-point pressure assembly alone took 1.38 ms in a separate run. S05 volume interactions dominate.

| Material | Points | Maximum e | Maximum length error | Maximum angle | Normalized root mean square | Balance s | Total s | Peak MB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fe 1500 K | 200 | 0.31858 | 0.13137 | 16.93° | 0.15489 | 0.700 | 0.82 | 4.16 |
| Fe 1500 K | 800 | 0.16026 | 0.04519 | 9.09° | 0.07196 | 2.967 | 3.47 | 6.24 |
| Fe 1500 K | 3,200 | 0.08116 | 0.01205 | 4.64° | 0.03505 | 19.690 | 21.62 | 14.55 |
| Fe 2400 K | 200 | 0.31873 | 0.13038 | 16.92° | 0.15525 | 0.713 | 0.86 | 4.15 |
| Fe 2400 K | 800 | 0.16034 | 0.04427 | 9.09° | 0.07213 | 2.943 | 3.54 | 6.31 |
| Fe 2400 K | 3,200 | 0.08120 | 0.01295 | 4.64° | 0.03515 | 20.039 | 22.37 | 14.48 |
| Mixed 2+2 | 200 | 0.31716 | 0.20247 | 16.42° | 0.18562 | 0.892 | 1.06 | 4.23 |
| Mixed 2+2 | 800 | 0.16118 | 0.11408 | 9.05° | 0.09000 | 3.443 | 4.13 | 6.36 |
| Mixed 4+4 | 7,040 | 0.08116 | 0.05135 | 4.64° | 0.04519 | 54.602 | 60.04 | 27.12 |

At 320 surface triangles, mixed 2+2 **fails** the 1/12 test at point 1916 with e = 0.103761 (21.49 s, 14.70 MB). Keeping the angular mesh and doubling the radial count yields the last row. For a separate local negative control, increase only the recovered pressure at zero-based point 100 of the 200-point 1500 K Fe case by 10% before the call. The same 1/3 test rejects e = 0.365323 at point 158. Shared faces transmit the change to neighboring points. A 5% perturbation here passes with normalized root mean square 0.15573. The coarse force budget alone cannot certify accurate pressure recovery.

## Separating the errors

**Radial and pressure reconstruction.** Compare recovered material pressure to [the radial solution](../@simulation/src/hydrostatic/fn/Radial.cpp) only after recovery. The largest point difference in the accepted rows was below 0.00052 Pa. This tests the projection and inverse at the chosen resolution. To isolate interpolation across the composition jump, evaluate pᵦ from the two neighbors on the first angular column. The radial boundary pressure is a comparison value. With 20 triangles, increasing radial resolution alone gives

| Shells | Radial boundary Pa | Reconstructed face Pa | Relative gap |
| --- | ---: | ---: | ---: |
| 2+2 | 828,982,099 | 846,716,408 | 0.021393 |
| 4+4 | 829,974,327 | 835,004,967 | 0.006061 |
| 8+8 | 830,242,819 | 831,576,438 | 0.001606 |

**Geometry.** Compare every shell's nearest face projection and farthest vertex to its equivalent radius. In the 1500 K case, R = 680,475.08 m. The outer range is 639,187.70–804,359.28 m, then 665,006.71–711,867.25 m, then 676,108.58–688,328.52 m. Maximum relative radius errors are 0.182055, 0.046133 and 0.011541. Only the finest of these errors is smaller than the 4.09% increase of R at 2400 K. For 3,200 points the binding energy from actual volumes was −5.89372734 × 10²⁷ J at 1500 K and −5.66707566 × 10²⁷ J at 2400 K. Differences from the spherical energies were 2.35 × 10⁻⁵ and 2.34 × 10⁻⁵ relative.

**Point field.** The quantity `maximumFieldDifferenceMetersPerSecondSquared` includes the effect of shape. Compare the S05 vector at the center to zero and at each equivalent shell radius along the two extreme geometric rays to −Gm/r² times the radial unit vector, using [Newton's shell theorems](credits.md#spherical-gravity-controls) with the actual cumulative mass. For 1500 K the largest sampled differences are 0.182233, 0.059666 and 0.017773 m/s². The maximum covers only these sampled positions.

For a separate estimate of field error on **the same shape**, sum [`shapeSample`](../@simulation/test/gravity-spheres/ShapeReference.cpp) over the shells at those nine positions using the [independent boundary integral](gravity-spheres.md#stored-shape-reference). Use `boundary` on each shell's contiguous extents with `Shape::solid` at the center and `Shape::shell` elsewhere. Use the first tetrahedron's mass/volume in each shell. Within-shell density variations were below 4 × 10⁻¹⁶ relative. Across the three 1500 K meshes the maximum absolute changes from four to eight panels were below 9 × 10⁻¹⁶ m/s². S05 differed from the eight-panel result by less than 4 × 10⁻¹⁵ m/s². Those near-roundoff differences concern this symmetric point study only.

**Volume forces across the interface.** On the mixed 200-point case take tetrahedra 22 and 80 sharing the first interface face at q = 0.5. Orient each target's four triangles outward. Apply [`integrateBoundary`](../@simulation/test/gravity-spheres/ShapeReference.cpp) to that target and each shell surface above. Its force uses a common density twice. Multiply each contribution by target density divided by source density before summing. The two independent four-panel loads in N are (7.06034, 5.46694, 6.45172) × 10¹⁹ and (1.22326, 1.68548, 1.97115) × 10¹⁹. From two to four panels the vectors changed by 3.69 × 10⁻⁷ and 2.66 × 10⁻⁷ relative to the finer lengths. S05 differed by 7.12 × 10⁻⁶ and 5.38 × 10⁻⁶. Using the independent loads in the local test gives 0.145040 and 0.288135, versus 0.145032 and 0.288129 with S05. This separates the solver discrepancy from the much larger finite-mesh residual. It checks neither a dynamic evolution nor the underlying material measurements.
