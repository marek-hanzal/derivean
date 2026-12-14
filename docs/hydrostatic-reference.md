# Independent checks of hydrostatic initialization

[Production calculation](hydrostatic.md) · [Physical evidence](hydrostatic-evidence.md) · [Analytical and numerical sources](credits.md#hydrostatic-controls)

All controls use a fixed mass and the [S05 nominal G](credits.md#physical-constants-and-blackbody-color) of 6.67430 × 10⁻¹¹ m³ kg⁻¹ s⁻². The CODATA standard uncertainty of 0.00015 in the mantissa belongs to the physical measurement. It contributes no numerical allowance when comparing two calculations with the same G. These tests run before any physical time step, with no seed, player or game planet.

## Outward integration

The [test reference](../@simulation/test/hydrostatic-reference/OutwardIntegration.hpp) shares the two S04 component laws, G and the specified inputs. It calls each [component](thermodynamics.md) at occupied pressure and temperature directly. For 1 kg of a nonreacting mixture, sum the component specific volumes and internal energies weighted by mass fraction. An unsupported sample or an unresolved pair of phases stops the reference. It has no production shell pressures, material callback, geometry, target radius or iteration state.

Starting with [Seager et al. §2, equations 1–3](credits.md#hydrostatic-equilibrium), put x = (m/M)^(1/3), y = r/x, v = 1/ρ and let u be internal energy per kg. Differentiating r = xy and m = Mx³ gives

```text
dy/dx = [3 M v/(4π y²) − y]/x       (m)
dp/dx = −3 G M² x/(4π y⁴)           (Pa)
dU/dx = 3 M x² u                     (J)
dΩ/dx = −3 G M² x⁴/y                 (J)
```

Ω accumulates the energy of bringing each dm into the potential of the already enclosed mass. U and Ω each start at zero. At a regular center, y(0) = (3 M v(0)/(4π))^(1/3), p = p₀ + O(x²) and y = y(0) + O(x²) on a smooth isotherm. All four initial derivatives vanish. At x = 1 the value of y is R.

Use [Ralston (1962), §4, equations 4.1 and 4.10–4.11](credits.md#hydrostatic-controls). Within each step of size h evaluate the vector slope first at the left endpoint, then at h/2 using the first slope, then at 3h/4 using the second. The update weights are 2/9, 1/3 and 4/9. All material samples are inside the free surface. The pressure there is a calculated residual. At the specified interior section restart the quadrature with the same y, p, U and Ω. Sample each side of a composition jump separately.

Shoot from p₀ = 8 GPa. After each full pass subtract the surface residual from p₀. Accept only |p(1)| < 10⁻⁴ Pa within 32 passes. This tolerance is below 4 × 10⁻¹⁴ of the tested central pressures. The correction is exact for pressure-independent density apart from numerical errors. For S04 it relies on modest changes in the integrated weight with p₀. The method is restricted to the smooth regions tested here. It cannot certify uniqueness, follow an unresolved phase transition or extend condensed matter through a pressure gap. Refinement checks the sampled domain. The [surface limits](thermal-limits.md) still apply to actual occupied material.

### Independent check of a discontinuity

In [hydrostaticReference](../@simulation/test/hydrostatic-reference/ReferenceTests.cpp) give each region 5 × 10²¹ kg. Choose inner and outer densities 8,000 and 4,000 kg/m³, and specific energies +300 and −100 kJ/kg. For inner mass A, densities ρᵢ and ρₒ, interface a and outer radius R, set C = 4πρₒ/3, D = A(1 − ρₒ/ρᵢ) and H = (R² − a²)/2. Direct volume addition gives a³ = 3A/(4πρᵢ), R³ = (M−D)/C. Integrating m = Cr³+D across the outer region gives

```text
p(a) = Gρₒ [CH + D(1/a − 1/R)]
p₀   = p(a) + Gρᵢ A/(2a)
Ω    = −3GA²/(5a) − 4πGρₒ [C(R⁵−a⁵)/5 + DH]
U    = 10²⁷ J
```

With 256 steps per region the radius error was 0.000190 m, both pressure errors about 1.04 Pa and the relative Ω error 4.09 × 10⁻⁹. Require 10⁻⁸ relative for integrated quantities. The largest region width is 0.794 in x, so its cubed step is about 3 × 10⁻⁸. The chosen budget checks the leading error coefficient on this case. Allow 10⁻¹² relative for the inner radius and U, which use constant y and exact quadratic quadrature up to accumulation roundoff. This single check supplies no universal bound.

## Material profiles

Each body has 10²² kg. The first two are pure Fe at 1,500 K and 2,400 K, with an interior comparison at q = 1/8. The third is at 2,400 K with pure Fe through q = 1/2, then 30% Fe and 70% Mg₂SiO₄ by mass. The two inventories are 6.5 × 10²¹ and 3.5 × 10²¹ kg. No density ordering determines this interface. The reference gives the following values at 1,024 steps per region.

| Profile | R (m) | Central p (Pa) | Central ρ (kg/m³) | Interior r (m) | Interior p (Pa) | U (J) | Ω (J) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cooler Fe | 680442.996031 | 3763998266.864 | 7721.202478 | 338610.980352 | 2814225734.265 | 9.45562020 × 10²⁷ | −5.89606523 × 10²⁷ |
| Hotter Fe | 708271.123489 | 3230112590.230 | 6917.377555 | 351509.068798 | 2411025678.200 | 1.91143889 × 10²⁸ | −5.67061412 × 10²⁷ |
| Two regions | 818677.257768 | 2865784745.580 | 6883.260254 | 561022.099549 | 830334656.247 | 1.73074488 × 10²⁸ | −5.30459756 × 10²⁷ |

The two limiting densities at q = 1/2 are 6,674.211413 and 3,270.525468 kg/m³ at one pressure. The [refinement study](../@simulation/test/hydrostatic-reference/ReferenceStudy.hpp) requires the 512→1,024 change to be below both one quarter of the 256→512 change and 10⁻⁹ of the finest magnitude. A smooth third-order result predicts a factor of eight. Largest observed changes across the three bodies follow.

| Steps per region | R (m) | Central p (Pa) | Central ρ (kg/m³) | Interior p (Pa) | U (J) | Ω (J) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 256→512 | 1.89 × 10⁻⁴ | 0.3523 | 3.34 × 10⁻⁸ | 0.667 | 2.12 × 10¹⁸ | 1.90 × 10¹⁹ |
| 512→1,024 | 2.36 × 10⁻⁵ | 0.0429 | 4.07 × 10⁻⁹ | 0.0833 | 2.65 × 10¹⁷ | 2.39 × 10¹⁸ |

### Production comparison

[hydrostaticThermal](../@simulation/test/hydrostatic-thermal/ThermalTests.cpp) runs the production solver with 4 and 16 shells and 128 reference steps per region. The [hydrostaticResolution integration suite](../@simulation/test/hydrostatic-reference/ResolutionTests.cpp) uses 1,024 reference steps and extends the comparison to 256 shells. Use `uniformCubeRootMass`, equally many shells in the two regions, an initial central estimate of 4 GPa, 128 sweeps at most and tolerance 10⁻¹². The first finite density approaches the central limit with refinement. Compare the hotter solution minus the cooler one to the signed difference independently obtained from S04. These are separate isotherms. No heat input is inferred from numerical iterates.

| Shells | ΔR (m) | Δ central pressure (MPa) | Δ first density (kg/m³) | Two-region interface (m) | Interface pressure (MPa) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | +27838.8701 | −535.86452 | −807.11343 | 561104.6375 | 828.98210 |
| 16 | +27828.8497 | −534.01754 | −804.03058 | 561028.7383 | 830.24282 |
| 64 | +27828.1729 | −533.89397 | −803.83778 | 561022.5228 | 830.32888 |
| 256 | +27828.1303 | −533.88620 | −803.82573 | 561022.1260 | 830.33429 |
| Reference | +27828.1275 | −533.88568 | −803.82492 | 561022.0995 | 830.33466 |

For four shells require each radius within 0.02% of its reference, volume within 0.07% (roughly triple the radius error), pressures and first density within 0.6%, and each signed energy within 0.1%. Require the **changes** within 0.1% of the radius signal and 0.6% of the pressure and density signals. These discretization budgets resolve the observed effects even on the coarsest grid. Multiply by (4/N)² for N shells, testing second-order midpoint convergence in smooth regions and the quadratic central limits. Adjacent densities approach the interface from half a cell away. Their 2% budget scales as 4/N. For the two-region body their values go from 6,743.68 and 3,236.95 to 6,675.96 and 3,269.99 kg/m³. Check exact continuity of reported face position, pressure and mass coordinate. For at most 16 shells allow 10⁻¹⁴ relative for products and summation of inventory, energy and volume at the actual sampled states.

For every quadrupling from 4 to 256 shells, independently require the errors in all three signed Fe changes to fall below one quarter of their previous magnitudes. This checks improvement even if both meshes satisfy their individual budgets. Second-order convergence predicts a factor of sixteen. The absolute errors in ΔR fell from 10.74 m to 0.722 m, 0.0454 m and 0.00284 m.

For N = 4 the last occupied pressures in the three profiles were 757.04, 645.43 and 175.42 MPa. At N = 256 they were 14.48, 12.33 and 2.86 MPa. Only the free face carries zero pressure. This calculation tests numerical accuracy with fixed laws. The [comparison with experiments](hydrostatic-evidence.md) addresses the separate uncertainty of density, thermal expansion and phases.

## Analytical controls and transfer into S01

[hydrostaticAnalytical](../@simulation/test/hydrostatic-analytical/AnalyticalTests.cpp) supplies the [test-only laws](../@simulation/test/hydrostatic-analytical/ControlMaterial.hpp) to `solveRadial`. Both use 10²² kg, a 128-iteration limit and a 10⁻¹¹ relative stopping tolerance. A positive nominal temperature of 1,000 K satisfies the input contract and has no effect on either law. The analytical radius enters only the comparison. At each outer face compare pressure and enclosed component kilograms. At each half-mass point in a uniform shell, r³ is the mean of the cubed face radii. Compare density there as well. Use central pressure, central density and total mass to normalize absolute profile errors near zero.

- At 4,000 kg/m³ the [uniform sphere](credits.md#hydrostatic-controls) gives R = 841,945.15048 m and central pressure 1,585,447,697.20 Pa. A single volume suffices for the mechanical solution. A separate two-volume check at q = 1/8 gives R/2 and 3/4 of central pressure. Eight equal steps in the cube root of q test the profile. Eight times the mass doubles R and quadruples central pressure. Allow 10⁻¹² of the analytical scales for the exact constant-density integral and rounded roots. The split check rounds the absolute budgets up to 1 μm and 0.002 Pa. Choose zero internal energy at this temperature. Pesch and van der Vegt §2.2.3, equation 12, explain why these inventories carry no recoverable pressure.
- For p = Kρ², K = 100 Pa·m⁶/kg², use [Chavanis D37–D39 and D41](credits.md#hydrostatic-controls). With z = πr/R, R = √(πK/(2G)), ρ₀ = πM/(4R³), ρ/ρ₀ = sin(z)/z and q = (sin z − z cos z)/π. At the center use the limit 1 for the density ratio. At fixed entropy the work per kg gives du = −p d(1/ρ) = K dρ. Choosing u(0) = 0 gives U = ∫p dV = GM²/(4R) by integrating sin²(z). Multiplying the pressure equation by 4πr³ and integrating by parts with zero boundary pressure gives Ω = −3∫p dV. Doubling M leaves R unchanged and doubles central density.

At 256 `refinedBoundaries` shells the polytropic radius is 1,533,956.37 m versus 1,534,112.03 m. Central pressure is 473,157,790.79 versus 473,191,900.83 Pa. The 2 × 10⁻⁴ target on the smooth scales resolves one part in 5,000 of the body, including both energies. The profile and radii at fixed shell count scale together. For mass scaling and different starting estimates allow ten times the iteration tolerance to cover both solves and residual amplification. In particular a common pressure rescaling by a factor f produces a density factor √f, a radius factor f^(−1/6) and thus a new pressure factor f^(2/3). Estimates of 0.2 and 5 times the nominal 1 GPa (uniform) or 0.5 GPa (polytrope) give the same physical boundary within this budget.

| Polytrope shells | Relative R error | Relative central p error | Iterations at 0.5 GPa |
| ---: | ---: | ---: | ---: |
| 16 | −8.46 × 10⁻³ | −1.74 × 10⁻² | 59 |
| 64 | −1.05 × 10⁻³ | −1.15 × 10⁻³ | 59 |
| 256 | −1.01 × 10⁻⁴ | −7.21 × 10⁻⁵ | 59 |
| 1,024 | −8.63 × 10⁻⁶ | −4.51 × 10⁻⁶ | 59 |

Require more than fourfold error reduction on quadrupling the count. The outer density vanishes in this model and the specific volume is singular in the continuum limit. This check avoids assuming exact second-order convergence at the surface.

[hydrostaticVolume](../@simulation/test/hydrostatic-analytical/ControlVolumes.cpp) uses 16 shells and 20 faces, hence 920 S01 tetrahedra per body. Recover ρ point by point from component kilograms and occupied geometry, then Kρ² for the polytrope. Compare to the representative pressure of the corresponding discrete shell using the documented point order. The largest relative discrepancy was 6.67 × 10⁻¹⁶, below 10⁻¹⁴ for rounded products, division and squaring. For accumulated mass, occupied volume and energy allow 2 × 10⁻¹² relative, covering the 2⁻⁴⁰ per-layer geometry limit and direct summation. The equal-volume radius agrees with the discrete radial solution to 10⁻¹² relative.

| Body | Radial and equal-volume radii (m) | Face-center distance (m) |
| --- | ---: | ---: |
| Uniform | 841945.1505 | 790860.6771 |
| Polytrope | 1521126.9354 | 1428833.5497 |

Increasing the empty margin from 1 to 1,000,000 m leaves cell width, occupied vertices, all masses and internal energies identical. Query the S01 index and test tetrahedral interiors along rays through all 20 exposed face centers on both meshes. Probe either side at 1 ± 10⁻⁸ times the center vector, a separation large compared to coordinate rounding and small compared to shell thickness. The face distances show the separate angular shape error. Pressure recovery alone cannot establish 3D force balance.

## Rejection and multiple equilibria

[hydrostaticRejection](../@simulation/test/hydrostatic-thermal/RejectionTests.cpp) distinguishes invalid inventories and profiles, unsupported material, unresolved coexistence at a given pressure, and iteration exhaustion. An outer layer at 7,000 K fails on q in [0.5, 1] after a supported inner calculation. The iteration-limit test uses four shells of pure Fe at 2,400 K with one sweep. Its mass and surface boundary pass, while its relative pressure and balance residuals are about 0.252 against 10⁻¹². Retrying the terminal iteration must return the failure again.

A [separate single-volume check](../@simulation/test/hydrostatic-thermal/BranchChecks.hpp) uses Fe at 2,145.6491614626616 K with mass M₀ = 1.9161664110798751 × 10²³ kg and no energy or phase constraint. This is a fixed discretization designed to expose two self-consistent roots. It provides no continuum stability claim. For specific volume v(p) from the Fe law, integrate the uniform sphere at the trial density. At half mass, the residual in Pa is

```text
R(p) = [3 M v(p)/(4π)]^(1/3)
F(p) = p − (1 − 2^(−2/3)) 2π G R(p)² / [3 v(p)²].
```

Bracket F independently on [9, 10] and [10, 11] GPa excluding 1 Pa on either side of the S04 melting pressure at 10 GPa. Check that the sampled liquid and solid states are pure. Bisect each sign change to a bracket narrower than 0.001 Pa. The search diagnoses roots in these intervals only. For a single surviving bracket, allow 0.05 Pa for the midpoint comparison, covering the bracket and several times the 10⁻¹² pressure residual at 11 GPa.

| Mass | Liquid root (GPa) | Solid root (GPa) | Required result |
| --- | ---: | ---: | --- |
| 0.95 M₀ | 9.427165871 | No bracket | Liquid |
| M₀ | 9.794630367 | 10.210402482 | Reject as ambiguous |
| 1.05 M₀ | No bracket | 10.586151749 | Solid |

Use 9.9 and 10.1 GPa as initial central estimates, then divide each by 1 − 2^(−2/3) to apply the same estimates at half mass. On `71a3a941` all four M₀ requests returned a body. The last two selected different phases with radii 1,823,280.10 and 1,804,428.55 m. On `bbfa4e969b` all four report the ambiguity, affected mass interval, temperature and pressure. At ±5% mass all eight solves agree with the single bracket to within 0.008 Pa.

## Reproduction and cost

The standard xmake CPU test target builds `hydrostaticResolution`. Both `mise run test-integration` and `mise run test` include it. From the repository root, run the focused integration and inspect the measurements with

```sh
mise run test-integration --only hydrostaticResolution
.out/simulation/simulation-tests --only hydrostaticResolution --verbose
```

The runner supplies the suite name, counter and failure handling. The integration checks the analytical error trend, the independent reference at three step counts, the production solutions against the same finest reference, and the change in heating errors. To include the other checks in this document, run

```sh
.out/simulation/simulation-tests --only hydrostaticResolution --only hydrostaticReference \
  --only hydrostaticAnalytical --only hydrostaticVolume --only hydrostaticThermal --only hydrostaticRejection
```

On Apple M3 Max, Apple Clang 21, release, with production code at `c4f5b41d`, the registered suite passed 201 checks in each of five single-worker runs. Printed numerical results agreed. Median process time was 0.89 s and peak resident memory was 3.10 MB, measured with `/usr/bin/time -l` on the verbose command. The earlier standalone study at `bbfa4e969b` ran 192 checks in 1.14 s with 2.69 MB peak resident memory. The registered suite reuses each 1,024-step result for both comparisons. The table gives median wall times per production radial solve, including allocation, phase checks and all iterations. These timings exclude the outward calculation, S01 conversion, 3D verification and rendering. Concurrent load varied.

| Body | 4 shells (ms) | 16 shells (ms) | 64 shells (ms) | 256 shells (ms) | Sweeps |
| --- | ---: | ---: | ---: | ---: | --- |
| Cooler Fe | 0.94 | 3.61 | 14.30 | 57.31 | 8 |
| Hotter Fe | 0.96 | 4.09 | 16.32 | 65.39 | 9 at 4 shells, then 10 |
| Two regions | 1.01 | 4.30 | 17.18 | 68.62 | 9 at 4 shells, then 10 |
