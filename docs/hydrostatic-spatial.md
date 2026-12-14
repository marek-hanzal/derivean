# Spatial hydrostatic controls

The [integration suite](../@simulation/test/hydrostatic-spatial/HydrostaticSpatialTests.cpp) takes the three [thermal inputs](../@simulation/test/hydrostatic-thermal/ThermalInput.hpp) at 10²² kg. Each body has four shells in total. The layered body has two shells in each of its two composition regions. Within each region, shell boundaries are equally spaced in the cube root of enclosed mass. The solver uses a 4 GPa initial estimate, a relative iteration tolerance of 10⁻¹² and at most 128 sweeps. Each of 20 triangular directions owns one central tetrahedron and three per subsequent shell. These isolated, stationary controls have no seed, atmosphere or evolution. See the [control scope](credits.md#hydrostatic-controls) and [limits of the material evidence](hydrostatic-evidence.md).

## Material recovery and pressure continuity

Pass shell kilograms, occupied m³ and internal joules to the mesh. Build an indexed [S01 inventory](matter.md) with an empty margin equal to the radial solution’s radius. Only the resulting material fields enter [S04 recovery](thermodynamics.md). The pressure and phase comparisons run afterwards. The full coverage query counts every tetrahedron once and measures the volume, each component inventory and internal energy. Binding energy stays separate. The first, second, third and last pressure readings below are the recovered half-mass states, in GPa.

| Input | First | Second | Third | Last | Liquid mass and volume shares within each component |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fe 1500 K | 3.608697 | 3.111570 | 2.163645 | 0.757037 | 0 |
| Fe 2400 K | 3.093361 | 2.664864 | 1.849747 | 0.645426 | 1 |
| Layered 2400 K | 2.531966 | 1.469664 | 0.576800 | 0.175420 | 1 |

A position query at the origin must hit the first shell. Its finite-volume state differs from the central pressure limit. At the middle and outer boundaries the test probes a triangle centroid scaled from the origin by 1 ± 10⁻⁶. The two points resolve adjacent materials or the last material and vacuum. The outer face carries exactly 0 Pa. No S04 evaluation is made in vacuum.

The layered input has 6.5 × 10²¹ kg Fe and 3.5 × 10²¹ kg Mg₂SiO₄. Pure Fe ends at q = 0.5. The outer region has mass fractions 0.3 and 0.7. At four shells the equal-volume interface radius is 561104.637 m, its pressure is 828982099 Pa and the adjacent half-mass densities are 6743.68 and 3236.95 kg/m³. The total measured volume is 2.29917839534 × 10¹⁸ m³. A local face can lie at a different radius.

For the pressure check, sum S01 volumes and kilograms by shell. With enclosed volume V and mass M below a shell of density ρ, write A = M − ρV. The equal-volume radius at volume v is (3v/(4π))^(1/3). Within the shell the enclosed mass is A + 4πρr³/3. Integrating [Seager et al. (2007), §2, equations 1–2](credits.md#hydrostatic-equilibrium) between radii a and b gives

```text
p(a) − p(b) = Gρ [ A (1/a − 1/b) + (2πρ/3)(b² − a²) ].
```

Omit the first term at the center where A = 0. Use the [S05 value of G](credits.md#physical-constants-and-blackbody-color), fixed at the nominal CODATA 2022 value. Infer each boundary from both adjacent recovered pressures, splitting the volume in half. This checks the spherical relation in Pa on the transferred inventory. The force test below uses the faceted geometry.

The relative 10⁻¹³ allowance for totals and enclosed mass and the 10⁻⁷ m radius allowance cover binary64 determinants, sums and cube roots over up to eight shells here. At each point require agreement within 0.05 Pa, 10⁻⁶ K, 10⁻⁸ kg/m³ and 10⁻¹⁰ in phase fractions. These regression budgets include the [inverse residuals](mixture.md) and rounding of the split. Allow 1 Pa per extrapolated boundary and 2 Pa for the difference between two estimates, including the fixed-point residual below 0.004 Pa at these pressures. Across the nine runs below, maximum absolute recovery errors were 0.000953 Pa and 7.28 × 10⁻¹¹ K or less. Relative errors in component masses, volume and internal energy were below 6 × 10⁻¹⁶.

## Separating the errors

1. **Radial discretization.** Compare against the [outward integration](../@simulation/test/hydrostatic-reference/ThermalReference.hpp) with 1024 steps per region. At fixed shell count the two angular meshes have identical radial radii and pressures. With 80 faces, doubling the shell count from four to eight reduces the surface radius errors from +32.08 to +8.51 m, +42.83 to +11.35 m and +91.67 to +25.33 m in table order. Central pressure errors change from −5.51 to −1.45 MPa, −7.49 to −1.97 MPa and −11.47 to −3.25 MPa. The layered interface error falls from +82.54 to +25.09 m.
2. **Geometry.** Along (2,3,6)/7 probe the origin, the middle shell boundary, R and 2R of the spherical solution. The middle boundary is q = 1/8 for uniform composition and q = 1/2 for the layered body. Compare the [S05 boundary integral](gravity-spheres.md#stored-shape-reference) on the S01 triangles with inward Gm/r² and the zero central limit from [Newton, Book I, section XII, propositions LXX–LXXI](credits.md#spherical-gravity-controls). Sum each constant-density layer with the inner surface reversed. The shape column below reports the maximum vector difference on this ray. The 0.12 and 0.013 m/s² budgets round up the measured discrepancies for these controls. Across all shell extremal radii, maximum relative deviations from equal-volume spheres are 18.21% and 4.62%. These are resolution errors even with exact integrated volume.
3. **Field solver.** Compare S05 with that same boundary integral on the same triangles. Four versus eight quadrature panels changed the vector by at most 1.93 × 10⁻¹² m/s². The eight-panel discrepancy from S05 was below 1.81 × 10⁻¹⁵ m/s². The respective [S05 comparison budgets](gravity-spheres.md#stored-shape-reference) are 10⁻¹¹ and 10⁻¹⁰ m/s². Agreement below the panel sensitivity does not establish that level of absolute accuracy.

## Local balance

[Mullen et al. (2021), §2.1, equations 3 and 6](credits.md#isolated-gravitational-field) give the stationary residual **F** = ∫ρ**g** dV − ∮p**n** dA for outward normal **n**. The first term is weight **W**. Require inward weight and outward pressure force at each tetrahedron. Test |**F**|/|**W**| both per tetrahedron and after summing vectors over each six-tetrahedron column across the middle boundary. Internal tractions cancel within each column. Opposite columns cannot cancel each other. RMS is the mass-weighted root mean square residual acceleration divided by GM/R². The angle is between the pressure force and reversed weight.

| Input | Shells × faces | Points | Sweeps | Shape (m/s²) | Worst tetrahedron | Angle (rad) | RMS | Worst column | Seconds | S01 bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fe 1500 K | 4 × 20 | 200 | 8 | 0.11539 | 0.31858 | 0.29543 | 0.15489 | 0.13216 | 0.824 | 41008 |
| | 4 × 80 | 800 | 8 | 0.01279 | 0.16026 | 0.15863 | 0.07196 | 0.04481 | 3.432 | 166688 |
| | 8 × 80 | 1760 | 8 | 0.01275 | 0.16020 | 0.15869 | 0.07316 | 0.04620 | 11.881 | 358304 |
| Fe 2400 K | 4 × 20 | 200 | 9 | 0.10616 | 0.31873 | 0.29536 | 0.15525 | 0.13145 | 0.991 | 41008 |
| | 4 × 80 | 800 | 9 | 0.01176 | 0.16034 | 0.15863 | 0.07213 | 0.04412 | 3.519 | 166688 |
| | 8 × 80 | 1760 | 10 | 0.01170 | 0.16021 | 0.15869 | 0.07333 | 0.04603 | 11.681 | 358304 |
| Layered 2400 K | 4 × 20 | 200 | 9 | 0.06050 | 0.31716 | 0.28662 | 0.18562 | 0.12494 | 1.713 | 42928 |
| | 4 × 80 | 800 | 9 | 0.00639 | 0.16118 | 0.15793 | 0.09000 | 0.03656 | 4.023 | 183040 |
| | 8 × 80 | 1760 | 10 | 0.00637 | 0.16027 | 0.15865 | 0.08809 | 0.03874 | 13.777 | 389632 |

Use relative local limits of 1/3 and 1/6 at 20 and 80 faces. Halving edge angles approximately halves the measured directional error. Columns average over the internal diagonals and meet half those limits. For relative residual ε < 1 the force triangle bounds the misalignment by asin(ε). These are resolution-specific regression budgets. The local imbalance is substantial and can drive motion. More shells improve the radial solution but leave the angular error and can increase the column residual. Binding energy differs from the spherical shell sum by at most 0.416% and 0.035%. The budgets of 0.5% and 0.04% cover the [S05 uniform-sphere shape errors](gravity-spheres.md#binding-energy) at these two resolutions and the measured solver residuals.

The separate study checks the gravitational load on column zero at the composition jump with 200 points. For each of its two frusta, evaluate −ρ ∮Φ **n** dA by [S05 face integration](gravity-spheres.md#stored-shape-reference) over eight exterior triangles. Retain the common face with each target density. Each source shell contributes its own density. The reference function uses one density twice, so pass the square root of the source and target density product. Two to four panels change the weight by 8.23 × 10⁻⁸ relative. S05 differs from the four-panel value of 2.80404189 × 10²⁰ N by 3.38 × 10⁻⁶ relative. Allow 2 × 10⁻⁷ for quadrature refinement and 5 × 10⁻⁶ for S05, covering both observed differences. This isolates gravity for that one column. Its error is far below the combined pressure and gravity residual.

For the negative control copy the 200-point cold Fe fields. Supply 15 kJ/kg of external heat at fixed volume to point 100. S04 gives 1525.702 K and 2.36972128 GPa, a 9.52% pressure increase. The changed inventory fails the original projection. Independently passing its recovered pressures to the balance calculation raises the maximum relative residual to 0.35867 at point 158. The 1/3 limit rejects it while the unchanged body passes.

## Reproduction

Run `mise run test-integration --only hydrostaticSpatial` from the root. The release binary with `--only hydrostaticSpatial --verbose` ran 5407 checks in 3.64 s at 5767168 bytes peak RSS on macOS arm64. The [resolution study](../@simulation/test/hydrostatic-spatial/ResolutionStudy.hpp) builds with the same xmake target. The runner skips it during ordinary CPU and integration runs. Select it explicitly from the repository root. The first command builds and runs the checks. The second repeats them with per-case measurements.

```sh
mise run test-integration --only hydrostaticSpatialStudy
.out/simulation/simulation-tests --only hydrostaticSpatialStudy --verbose
```

To check the runner integration, compare the two summaries. Both must count the same checks. The study emits no summary of its own. Only the verbose run prints the nine case measurements and the interface column integral.

With the production code at `71a3a941` the study passed 72449 checks in 53.59 s, peak RSS 12664832 bytes. Table times measure one run from radial solve through spatial checks, excluding the outward reference, the extra column integral and reporting. S01 bytes include owned material and index capacities. Timings can vary with concurrent builds. These runs cover static CPU controls on macOS arm64. They establish no Windows timing, evolution stability or real planet calibration.
