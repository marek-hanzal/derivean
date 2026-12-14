# Gravity of spheres, a cavity and two separated bodies

Run `mise run test-integration --only gravitySpheres` or `.out/simulation/simulation-tests --only gravitySpheres --verbose`. These deterministic controls exercise [the public gravity functions](gravity.md) on an [S01 inventory](matter.md). They need no seed, clock, motion, hydrostatic balance or player. The production inputs are the validated fields alone. The tests keep radius, center and surface triangles for comparison.

## Smooth references

For a uniform sphere let M = 10²² kg, ρ = 4,000 kg/m³ and R = (3M/(4πρ))^(1/3) = 841,945.150480 m. With the [nominal G](credits.md#physical-constants-and-blackbody-color) the surface acceleration is 0.94153858853 m/s². Its measurement uncertainty would scale the answers together. All comparisons below concern numerical accuracy at fixed G.

By [Newton’s shell theorems](credits.md#spherical-gravity-controls) a radius r encloses mass M min(1,(r/R)³). Multiplication by G/r² gives the inward acceleration, with limit zero at the center. Integrate inward from Φ(∞) = 0. For s = r/R the result in J/kg is −(GM/R)(3 − s²)/2 for s ≤ 1 and −GM/r outside. To assemble the body, bring in successive shells with energy −G M(r) dM(r)/r. Substituting dM = 4πρr² dr gives U = −3GM²/(5R) = −4.75634309161 × 10²⁷ J. Each pair enters once.

Subtract the field of a half-radius body at the same density. It removes M/8. In the cavity both linear accelerations cancel and Φ = −9GM/(8R) = −891,814.32968 J/kg. Outside, replace M by 7M/8. An acceleration of zero has no direction.

## Geometry

[SphereGeometry.hpp](../@simulation/test/gravity-spheres/SphereGeometry.hpp) constructs the 12 cyclic permutations of (0, ±1, ±φ) with φ² = φ + 1. Squared distances between distinct vertices are 4, 4φ² and 4(1 + φ²). Triples of neighbors give 20 faces. Normalize the vertices, split each edge at the normalized midpoint and replace each face by four triangles per refinement. Connect to the center for 20 × 4^level tetrahedra. If their total volume at unit circumradius is V, multiply every coordinate by R(4π/(3V))^(1/3). This makes R the equal-volume radius. No density correction or unoccupied mass is needed.

For the shell, take the same outer triangles and their half-scale copies. Partition each frustum into [three tetrahedra](matter.md#intersections-and-balances) using one lexicographic vertex order for the common diagonals. The inner volume is exactly 1/8 geometrically. Each point carries ρ times its own S01 volume, with zero momentum and zero assigned internal energy for the synthetic component. This synthetic density control makes no thermal claim.

The level 1 solid spans 0.977268R at the closest face plane through 1.046133R at the vertices. Use the fixed unit ray (2,3,6)/7 at 0, 0.5, 0.95, 1, 1.05 and 2 times R. The S01 read confirms that 0.95R and 1.05R bracket the material. R samples the nominal smooth surface. Shell probes use 0, 0.125, 0.25 and 2 times R. Repeat after translating every corner and probe by (3,−4,5) × 10⁶ m with masses held fixed. Separately change coverage from ±10⁶ m to ±10⁷ m with cell width R/2. The 2R probe crosses from outside coverage to inside. Require identical potential and vector after reindexing.

## Stored-shape reference

[ShapeReference.cpp](../@simulation/test/gravity-spheres/ShapeReference.cpp) integrates only the exposed faces of the stored tetrahedra, including cavity normals pointing into the hole. The reference assumes uniform density. Internal faces cancel. It shares the divergence identity with [the production kernel](credits.md#gravity-of-one-uniform-tetrahedron) and uses a separate numerical evaluation without its solid angles, source quadrature or pair solver.

For displacement **d** from probe to source, outward unit normal **n** and signed height h = **n**·**d**, write I = ∫face dS/|**d**| in m. Applying the divergence theorem to **d**/|**d**| and integrating ∇(1/|**d**|) component by component gives Φ = −Gρ Σ hI/2 and **g** = −Gρ Σ **n** I. The flux on an excised sphere tends to zero as its radius decreases. These signs follow from [negative potential](credits.md#isolated-gravitational-field) and ∇·(**d**/|**d**|) = 2/|**d**|.

For each oriented edge let **t** be its unit tangent, **a** the displacement to its first endpoint, b = |**a** × **t**| and p = **n**·(**a** × **t**). Fan the face about the projection of the probe. At edge coordinate s = **d**·**t** the radial parameter u runs from the projection to the edge. The signed area element is p u du ds. The squared distance is h² + u²(b²+s²−h²). Integrating u leaves p ds/(√(b²+s²)+|h|). With s = b sinh v this becomes p dv/(1 + |h|/(b cosh v)). A collinear edge has p = b = 0 and contributes zero. Sum the three oriented integrals, including negative areas when the projection is outside.

Use [seven-point Gauss–Legendre quadrature](credits.md#spherical-gravity-controls) on each equal panel. At a fixed mesh compare four and eight panels per edge. Over the radial study the largest changes were below 2 × 10⁻⁷ J/kg and 10⁻¹¹ m/s². The production comparisons allow ten times those budgets, including the translated runs. Smooth comparisons separately include shape error. The [per-probe budgets](../@simulation/test/gravity-spheres/RadialChecks.hpp) round the independently integrated level 1 discrepancies upward. The center uses 10⁻¹² m/s² absolute. The cavity allows 2 J/kg variation relative to the center, versus 1.53 J/kg from the faces. Compare nonzero directions with atan2 of the cross-product norm and dot product.

For an independent net force on A use **F** = −ρ ∫∂A **n** ΦB dS. For energy, dilate the source and target by the same factor λ at fixed density. Two volumes supply λ⁶ and the inverse distance supplies λ⁻¹. Thus the derivative at λ = 1 is 5U. Differentiating the two integration domains gives ρ ∫∂A (**n**·**x**) ΦA dS for the self energy derivative, since the identical terms cancel the factor ½. For mutual energy sum the two boundary integrals, each using the other body’s potential. Integrate each target triangle in barycentric coordinates with limits [0,1] and [0,1−u]. For the single sphere the 20 parent faces are congruent, so one parent with all its children supplies one twentieth of the total.

## Resolution study

The table gives production differences from smooth bodies along the fixed ray. Distinguish the difference of magnitudes from the norm of the vector difference. In particular a finite vector in the cavity is a shape error even when the solver integrates the stored material accurately.

| Solid / shell points | ΔΦ at R (J/kg) | Δ magnitude at R (m/s²) | Vector error at R (m/s²) | Angle at R (rad) | Cavity magnitude at R/4 (m/s²) | Cavity Φ(R/4) − Φ(0) (J/kg) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 / 60 | −2791.88 | −0.044568 | 0.075783 | 0.066709 | 0.00119688 | 16.0234 |
| 80 / 240 | −259.01 | −0.007658 | 0.008407 | 0.003700 | 0.00010452 | 1.53018 |
| 320 / 960 | −388.13 | −0.009496 | 0.010255 | 0.004133 | 0.00001901 | 0.26915 |
| 1280 / 3840 | −50.72 | −0.001545 | 0.002055 | 0.001440 | 0.00000446 | 0.06265 |
| 5120 / 15360 | −6.53 | −0.0000262 | 0.000260 | 0.000275 | 0.00000110 | 0.01540 |

These are five independent S01 resolutions, with 1 through 256 triangles per parent. The nominal surface can move from a face toward a vertex as the mesh changes. Local convergence need not be monotone. Over these radial probes the production residuals against the eight-panel shape calculation were below 7 × 10⁻⁹ J/kg and 4 × 10⁻¹⁵ m/s². At 2R the 80-point solid and 240-point shell gave 0.235397892 and 0.205974787 m/s², respectively. Their center accelerations were below 7 × 10⁻¹⁶ m/s².

| Solid points | Production U (10²⁷ J) | Boundary U (10²⁷ J) | Panels | Relative shape error | Relative solver error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | −4.73651595 | −4.73652554 | 8 | 0.00416655 | 2.02 × 10⁻⁶ |
| 80 | −4.75469249 | −4.75469669 | 8 | 0.00034615 | 8.83 × 10⁻⁷ |
| 320 | −4.75623083 | −4.75623101 | 2 | 0.00002356 | 3.80 × 10⁻⁸ |

For 80 points, 1, 2, 4 and 8 panels in each integral gave magnitudes 4.754697303, 4.754696765, 4.754696699 and 4.754696691 × 10²⁷ J. The suite compares one and two panels within 2 × 10⁻⁷ relative and uses two panels. Allow 5 × 10⁻⁶ relative for mechanics against this reference, covering quadrature uncertainty and the measured discrepancies at all three meshes. The 4 × 10⁻⁴ smooth budget includes the independently measured shape error. For 320 points the last panel doubling changed U by 1.48 × 10⁻⁸ relative, comparable to the reported residual. These estimates apply to the stated controls.

## Two iron spheres

[GravitySpheres.hpp](../@simulation/test/gravity-spheres/GravitySpheres.hpp) evaluates [pure iron](iron.md) at 1 GPa and 2100 K for 1 kg using S04. These are imposed, uniform conditions. The resulting density 6919.50198586 kg/m³ multiplies each actual tetrahedron volume. Multiply those kilograms by the specific internal energy to set the thermal inventory. Gravity leaves it unchanged. At a = 10⁶ m each equal-volume radius is a/2, each volume is 5.235987756 × 10¹⁷ m³ and each m = 3.623042768 × 10²¹ kg. Relative mass and volume budgets of 10⁻¹⁴ cover the compensated sum, cube root and determinant rounding. At these coordinates the centroid and density checks allow 10⁻⁸ m and 10⁻⁸ kg/m³ for coordinate subtraction and the remaining products. Every S04 inverse must recover p and T within 1 Pa and 10⁻⁶ K, about one part in 10⁹. Observed maxima were 7 × 10⁻⁵ Pa and 2.3 × 10⁻¹¹ K.

The first 20 tetrahedra are centered together at −a on X, the next 20 at +a. Rotating every corner by (x,y,z) ↦ (−y,x,z) preserves every radius and the volume element, hence the mass in every concentric interval. The test verifies this mapping per corner and unchanged point order, kilograms, internal joules and momentum. A third configuration turns only the positive group.

At the fixed probe (a,a,0) sum Gm **d**/|**d**|³ with **d** pointing to each center. For X the two displacements in units of a are (−2,−1,0) and (0,−1,0), giving −(Gm/a²)(2/(5√5),1+1/(5√5),0). Reflection across x=y exchanges X and Y in the result. The finite shape has the corresponding mirror symmetry. On X the smooth components are (−0.043256779,−0.263441133,0) m/s². Production gives (−0.043256340,−0.263197878,0) to this precision. At 160 points the Y component is −0.263430827 and at 10,240 points it is −0.263440983. At 40 points the shape accounts for 34.9 J/kg, 0.0002433 m/s² and 0.0001462 rad. The smooth budgets are 45 J/kg, 0.0003 m/s² and 0.0002 rad.

The smooth attraction is Gm²/(4a²) = 2.190244778 × 10²⁰ N. Summing each group of 20 actual volume forces gives opposite axial forces of magnitude 2.190177168 × 10²⁰ N for both X and Y. The boundary integral gives 2.190177169 × 10²⁰ N. Moving only +X to +Y shortens separation to √2 a and doubles the smooth force. Each horizontal component on the untouched group should now be √2 times the original magnitude. Production gives (3.09884472,3.09884472,0) × 10²⁰ N. The corresponding change in gravitational energy is −1.81485421 × 10²⁶ J, compared with −1.81485427 × 10²⁶ J from the independent mutual integral. This is external displacement work, separate from thermal energy.

At one versus two panels the mutual force changes by less than 10⁻¹⁰ relative. One panel suffices for the 2 × 10⁻⁶ relative budgets on force and displacement energy. Shape errors relative to smooth attraction are 3.09 × 10⁻⁵ on axis and 4.43 × 10⁻⁴ after the single move. Allow 4 × 10⁻⁵ and 5 × 10⁻⁴ respectively, combining both contributions for the force change. Net forces use absolute limits of 2 × 10⁷ N for the pairs and 2 × 10⁸ N for the 80-point solid. These cover binary64 accumulation of 20 or 80 forces with summed norms of order 5 × 10²¹ N and 7 × 10²¹ N. The largest measured residual was below 4 × 10⁵ N.

For an exact quarter turn the same corner slots, lengths and quadrature rules should give the same total energy and all 40 self energies. A relative 10⁻⁹ bound on this difference catches changes in integration geometry independently of absolute accuracy. The two totals were both −2.53191702208904 × 10²⁷ J. Across all 24 proper signed axis permutations the relative total variation was at most 2.23 × 10⁻¹⁶.

## Reproducing the study

The fast suite uses level 1 for the smooth controls and level 0 for the two-body checks. To repeat the larger measurements outside the suite on macOS arm64, use the xmake-built test object and release libraries from the repository root. [ResolutionStudy.hpp](../@simulation/test/gravity-spheres/ResolutionStudy.hpp) reports the production and reference energies in that order. The three iron rows per level are X, Y and the single move.

```sh
mise run test-core
build=.out/simulation/build
clang++ -std=c++23 -O3 -I@world/src -I@simulation/src -I@simulation/test -x c++ - -x none \
  "$build"/.objs/simulation-tests/macosx/arm64/release/test/gravity-spheres/ShapeReference.cpp.o \
  -L"$build"/macosx/arm64/release -lderivean-simulation -lderivean-world -o .out/simulation/sphere-study <<'CPP'
#include "gravity-spheres/ResolutionStudy.hpp"
int main() { return derivean::simulation::test::gravitySpheres::measureResolution(); }
CPP
.out/simulation/sphere-study
```

Measured on macOS arm64 with the production code at `f37bb616`, one thread, release build. Median of nine batches after warm-up. Each batch builds the field 1000 times from the same validated S01 fields, queries 100 times or evaluates mechanics once. Times exclude S01 validation and the independent integrals. The timing process peaked at 3.03 MB resident.

| Geometry | Assembly (µs) | One query (µs) | Mechanics (ms) |
| --- | ---: | ---: | ---: |
| 40 iron points, X | 0.281 | 5.40 | 50.44 |
| 40 iron points, Y | 0.283 | 5.40 | 49.41 |
| 40 iron points, one move | 0.283 | 5.39 | 50.10 |
| 80 solid points at R | 0.501 | 12.21 | 124.29 |
| 240 shell points at R/4 | 1.358 | 31.87 | unmeasured |

These checks cover prescribed static bodies in the Newtonian regime. They establish neither accuracy for arbitrary meshes nor a full-planet performance budget. They do not test equilibrium, changes of phase, time evolution, or Windows x64.
