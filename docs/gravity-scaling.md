# Gravity of extended three-dimensional bodies

[ScalingStudy.hpp](../@simulation/test/gravity-scaling/ScalingStudy.hpp) exercises a validated [S01 inventory](matter.md) on one CPU thread. Each row represents one prescribed static body. Compare solvers **within** a row. Changing the number of cells changes the matter distribution, even at fixed outer width. The stepped boundary also changes the occupied volume. There is no smooth-sphere target in this study. [Sphere controls](gravity-spheres.md) measure that shape error separately.

## Reproduce

From the repository root on macOS arm64, build the release archives once. The additional executable lives outside the fast tests and uses the same production objects.

```sh
mise run test-core
build=.out/simulation/build
clang++ -std=c++23 -O3 -Wall -Wextra -Wpedantic -Werror \
  -I@world/src -I@simulation/src -I@simulation/test -x c++ - \
  -L"$build"/macosx/arm64/release -lderivean-simulation -lderivean-world \
  -o .out/simulation/gravity-scaling <<'CPP'
#include "gravity-scaling/ScalingStudy.hpp"
int main(int count, char** arguments) {
    return derivean::simulation::test::gravityScaling::runStudy(count, arguments);
}
CPP
study=.out/simulation/gravity-scaling
"$study" cube 2 compare
```

Use an even number of cells per axis. Start with 2, 4, 6 or 8. The argument limit of 100 protects fixture arithmetic. Direct evaluation at that limit would require about 18 trillion distinct pairs.

- `field` warms and measures 1,000 assemblies and 200 calls at one exterior probe, reporting mean elapsed and process CPU seconds per call. Assembly starts from validated fields. Construction and validation of S01, printing and reference work are outside each timer.
- `production` also times one public [mechanics](gravity.md#mechanical-results) call. `direct` and `automatic` instead time one [internal traversal](gravity-tree.md) with counters. Use separate processes for peak resident memory in bytes via macOS `time -l`. This includes the executable, inputs, validation, index and results. The repeated-geometry table payload is a separate internal counter.
- `compare` runs direct then automatic on **one field handle**, checks every resultant, and integrates an independent reference for cubical cells. Its peak memory includes both results. `verify` adds the transformations below. On deformed cells only the complete direct comparison is available. The program rejects `deformed ... verify` explicitly. A failed operation or numerical check exits nonzero.
- For each successful traversal require N self energies and N(N−1)/2 distinct pairs, counting the directly visited and group-represented pairs together. Group interactions count node pairs. Reuse counts hits within direct visits. The full direct control and both deformed paths must report zero hits.

## Geometry and changes

[ScalingBody.hpp](../@simulation/test/gravity-scaling/ScalingBody.hpp) fills [−H,H]³, H = 864,000 m, with cells of width w = 2H/n. The six orderings of the coordinates inside one unit cube divide it along its body diagonal into six tetrahedra. Each monotone path from the low to the high corner visits the two intermediate vertices in one ordering. Reverse the intermediate slots for negative determinants. The resulting signed determinants are w³, the volumes w³/6 and shared faces use the same diagonals. The `sphere` option keeps whole cells with center distance at most H.

In dimensionless center coordinates **s** = **center**/H prescribe a uniform cell density

    ρ = 5400 − 720 |s|² + (640, −320, 160) · s     kg/m³.

This synthetic profile stays positive on the whole box. The gradients distinguish all three axes. Each tetrahedron holds its own ρ times the S01 volume in kg, one synthetic component, zero assigned internal energy and zero momentum. There is no material law, seed, equilibrium or time step here. The exterior probe is at H(2, 1/2, −1/4).

[ScalingInputs.hpp](../@simulation/test/gravity-scaling/ScalingInputs.hpp) changes one condition per run.

- Translate all corners and the probe by (3,−4,5) × 10⁶ m. Separately rotate them by the matrix with rows (1,2,2), (2,1,−2), (−2,2,−1), divided by three. The rows are orthonormal with positive determinant. Compare each new force and intrinsic couple against the rotated original. For n = 2, 4, 6 and 8 the rotated lattice corners are exact in binary64.
- Reverse the order of the entire inventory and map the outputs back. Also rebuild only the index with width 1.5w. Require the same source handle and exactly equal outputs through the public mechanics call after reindexing.
- Exchange all six component inventories between the first two adjacent cells mirrored across Z = 0. Keep geometry fixed. The two cells have the same radial distribution and different initial masses. Check total mass, the last cell's unchanged mass and position, its vector force change and the whole body's signed energy change. Check that the retained original field still returns the original probe. This external intervention leaves the assigned thermal inventory unchanged.
- For `deformed` displace every lattice corner (x,y,z) by (y²/(16H), z²/(32H), x²/(64H)) m before S01 validation. Keep the masses. Each displacement component varies along one axis only, so the tetrahedra in a cell share an affine transformation. The three secant slopes a,b,c have absolute bounds 1/8, 1/16 and 1/32. The determinant 1 + abc stays positive. The slopes vary by layer, shared vertices coincide and every cell has a distinct triple. This is a fixed geometric stress case for translated-pair reuse.

## Independent integrals

The [cube calculation](../@simulation/test/gravity-scaling/CubeReference.hpp) uses the [isolated Newtonian integral](credits.md#isolated-gravitational-field) at the [nominal G](credits.md#physical-constants-and-blackbody-color). It uses neither the tetrahedral field nor the interaction solver. Check six equal masses, corners, orientation and volume per cell. S01 excludes overlapping interiors. The occupied uniform cubes therefore describe the same inputs to rounding precision. Directly integrate the exterior point potential and vector over each cube.

For centers separated by w**D**, draw independent positions **x**, **y** relative to the centers in units w. The difference **v** = **y** − **x** has density ∏(1−|vᵢ|) on [−1,1]³, since the overlapping length of two unit intervals offset by vᵢ is 1−|vᵢ|. Put **r** = **D** + **v**. For cell masses A, B in kg, integrate

- −GAB E[1/|**r**|]/(2w) in J over every ordered pair including self.
- **F** = GAB E[**r**/|**r**|³]/w² in N on the first cell. Self force is zero by symmetry.
- **T** = w **D** × **F** / 2 in N·m about its center. Conditional on **v**, **x** has mean −**v**/2 by reflection of the overlap. In the cross product with the differential force, the term parallel to **r** drops out.

[Quadrature](../@simulation/test/gravity-scaling/CubeQuadrature.hpp) splits each component at zero. In an octant where **r** can vanish at a corner, use three pyramids ordered by the largest absolute component. Up to signs and permutation, **r** = t(1,u,v) with t,u,v in [0,1] and Jacobian t². This cancels the inverse-square singularity. For an axis with Dᵢ = 0 the density factor is 1−|rᵢ|, otherwise |rᵢ| in this corner region. Reflect whole integrals for negative center offsets and reuse only dimensionless kernels.

Apply the [Gauss–Legendre rule](credits.md#gravity-across-a-prescribed-displacement) on each parameter interval. On [−1,1] the five nodes are zero and ±√((35 ± 2√70)/63), with weights 128/225 and (322 ∓ 13√70)/900. These values follow by matching even moments through degree eight. Check all moments through degree nine on [0,1] within 10⁻¹⁴ for rounded nodes and summation. The signed bracket in [Seidov and Skvirsky, equation 32](credits.md#gravity-of-pairs-of-finite-volumes) gives U w/(GM²) = −0.941156322194830 for one cube. One, two and four panels per dimension give absolute differences 1.67 × 10⁻⁸, 1.51 × 10⁻¹⁰ and 4.22 × 10⁻¹⁴. Allow 10⁻¹¹ at four panels including summation. Compare two and four panels on the actual inventory before accepting the finer reference.

## Error measures

[Checks](../@simulation/test/gravity-scaling/ScalingChecks.hpp) compare vectors, including their signs. Use the maximum norm of the force difference divided by the peak reference force P. For intrinsic couples divide the maximum norm of the difference by Pw, allowing zero reference moments. The force norm ratio divides the Euclidean norm of all stacked differences by that of all reference forces. Use relative error for negative total energy. Compare each tetrahedron against direct. For the independent control combine the six tetrahedron resultants at each cube center with the centroid arms and intrinsic couples.

For an isolated body the [force and moment balances](credits.md#gravity-of-pairs-of-finite-volumes) are independent. Compute the mass center C from the returned centroids, verified against S01. Test absolute residuals of Σ **F**ᵢ and Σ [(**c**ᵢ−**C**) × **F**ᵢ + **τ**ᵢ] against 256 binary64 epsilons times Σ |**F**ᵢ| and Σ (|**c**ᵢ−**C**| |**F**ᵢ| + |**τ**ᵢ|). These are roundoff allowances for compensated sums of stored results including cross products and tree projections. No residual is subtracted.

The two-to-four panel limits are 10⁻⁸ for force, couple and energy and 10⁻⁹ for probe vector and potential. They cover the largest differences on these bodies with margin. The solver probe and self-energy comparisons allow 10⁻¹⁰ relative for roundoff and reference error. Check transformed application points to 10⁻⁸ m and F/m to 10⁻¹⁴ m/s² for ordinary coordinate and division rounding. For the three mechanical errors use a 10⁻⁴ regression budget at the scale above, matching the order of the [pair indicators](gravity-interaction.md#quadrature-and-rejection). This is an empirical aggregate check. The difference of two nearly equal answers can lose relative precision. For the distant response and signed energy change require agreement to 1% of the independently resolved **change**.

## Release measurements

Apple M3 Max, macOS arm64, Apple Clang 21.0.0, one process at a time for this study, one solver thread. Other builds and runs shared the machine. Times below are wall / process CPU. Resident memory is decimal MB. Treat small time differences as noise. S01 inputs and checks are identical between the two traversals of a comparison. The mechanical solver receives no camera or observation position.

### Before grouping

The first timing on `e8e0c692` used the [fixture](../@simulation/test/gravity-scaling/ScalingBody.hpp) from `42c07703` and the public API. The preliminary driver kept the input vector, timed 200 exterior calls without warm-up and one call to mechanics including formatting its total energy. The peak covers this whole process. The independent refinement correction landed before `ec8d7a93`. Its separate public measurements used the warmed study protocol above. Energies shown agreed at the displayed precision on both revisions.

| Cube N | Distinct pairs | Probe µs at e8e0c692 | Mechanics s at e8e0c692 | Peak MB | Mechanics s at ec8d7a93 | Energy 10²⁸ J |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 48 | 1,128 | 7.51 / 7.53 | 0.0716 / 0.0716 | 2.24 | 0.0878 / 0.0878 | −2.28863042268 |
| 384 | 73,536 | 43.20 / 43.21 | 0.957 / 0.957 | 2.62 | 0.964 / 0.964 | −2.19447836159 |
| 1,296 | 839,160 | 148.71 / 148.74 | 5.400 / 5.399 | 3.24 | 5.381 / 5.375 | −2.17893648583 |
| 3,072 | 4,717,056 | 357.10 / 357.13 | 21.253 / 21.247 | 4.44 | 21.555 / 21.541 | −2.17364337072 |

### Grouping alone

One paired run on `d099c8af` with zero reuse. “Peak” includes both traversals and, for undeformed cases, independent reference work. F and T denote the normalized maximum vector errors above, U the absolute relative energy discrepancy, all against direct on that same field. Later integration also changed the close-pair solver and tree arithmetic. Cross-revision time differences cannot isolate a single change.

| Shape, n | N | Direct s | Automatic s | Peak MB | F | T | U |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cube 2 | 48 | 0.080 / 0.080 | 0.080 / 0.080 | 2.38 | 0 | 0 | 0 |
| Cube 4 | 384 | 1.179 / 1.176 | 1.160 / 1.148 | 3.85 | 8.03e−9 | 1.64e−8 | 1.27e−10 |
| Cube 6 | 1,296 | 6.275 / 6.258 | 4.354 / 4.308 | 7.31 | 6.36e−9 | 1.45e−8 | 1.39e−10 |
| Cube 8 | 3,072 | 21.475 / 21.459 | 10.768 / 10.290 | 12.47 | 5.59e−9 | 1.11e−8 | 1.06e−10 |
| Sphere 6 | 816 | 2.803 / 2.802 | 2.248 / 2.247 | 5.41 | 8.84e−9 | 1.61e−8 | 1.53e−10 |
| Deformed 6 | 1,296 | 5.475 / 5.468 | 3.511 / 3.509 | 6.72 | 7.61e−9 | 1.63e−8 | 1.03e−10 |
| Deformed 8 | 3,072 | 20.261 / 20.232 | 8.936 / 8.936 | 12.48 | 5.82e−9 | 1.30e−8 | 8.26e−11 |

### Automatic with near reuse

Release code `ce79810e`, standalone study `422820fe`. Use the following after building the study above to reproduce the comparison rows and the separate transformation checks.

```sh
for size in 2 4 8; do /usr/bin/time -l "$study" cube "$size" compare; done
/usr/bin/time -l "$study" deformed 8 compare
for repetition in 1 2 3; do
    for shape in cube deformed sphere; do /usr/bin/time -l "$study" "$shape" 6 compare; done
done
"$study" cube 4 verify
"$study" sphere 4 verify
"$study" cube 6 verify
```

For n = 6 take the median of each time column from three fresh processes. Other sizes use one paired run. Speedup divides direct wall time by automatic wall time before rounding. Peak is the largest process high-water mark including both results and any reference work in `compare`. The table excludes the extra transformations in `verify`.

| Shape, n | N | Assembly µs | Probe µs | Direct s | Automatic s | Speedup | Peak MB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cube 2 | 48 | 0.99 / 0.99 | 17.06 / 16.79 | 0.071 / 0.071 | 0.070 / 0.070 | 1.02× | 2.49 |
| Cube 4 | 384 | 6.40 / 6.39 | 46.87 / 46.86 | 1.577 / 1.193 | 0.259 / 0.178 | 6.09× | 4.49 |
| Cube 6 | 1,296 | 8.47 / 8.42 | 154.16 / 154.16 | 7.655 / 6.709 | 0.917 / 0.860 | 8.35× | 8.06 |
| Cube 8 | 3,072 | 17.18 / 17.16 | 364.52 / 364.12 | 21.463 / 21.452 | 2.090 / 2.090 | 10.27× | 12.96 |
| Sphere 6 | 816 | 8.44 / 8.42 | 113.98 / 100.94 | 5.806 / 3.328 | 0.686 / 0.460 | 8.47× | 6.14 |
| Deformed 6 | 1,296 | 7.60 / 7.60 | 154.48 / 154.47 | 6.537 / 6.110 | 4.532 / 4.159 | 1.44× | 8.11 |
| Deformed 8 | 3,072 | 16.84 / 16.83 | 353.49 / 353.47 | 20.402 / 20.389 | 9.321 / 9.307 | 2.19× | 14.04 |

Load varied during the repeated runs. For n = 6 the wall time ranges for direct and automatic were 7.62–9.57 s and 0.90–2.24 s on the cube, 3.38–7.89 s and 0.45–1.34 s on the sphere, 6.21–17.18 s and 4.21–12.13 s on the deformed body. In the slowest deformed run process CPU times were 6.11 s and 4.20 s. The corresponding ratios of median **CPU** times were 7.81×, 7.23× and 1.47×. With 48 volumes both modes use the direct loop.

Automatic accounting follows the [group traversal](gravity-tree.md) and [near geometry](gravity-near.md) conventions. Each direct visit either evaluates the integral or reuses it. Add direct visits to represented pairs to recover the distinct count. The table excludes N additional self energies. Both deformed grids allocated all the buckets and recorded zero hits.

| Shape, n | Distinct | Direct visits | Group visits | Represented | Reused | Table bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cube 2 | 1,128 | 1,128 | 0 | 0 | 0 | 0 |
| Cube 4 | 73,536 | 49,776 | 628 | 23,760 | 18,252 | 546,624 |
| Cube 6 | 839,160 | 250,632 | 9,606 | 588,528 | 77,826 | 561,600 |
| Cube 8 | 4,717,056 | 709,392 | 37,877 | 4,007,664 | 204,600 | 536,640 |
| Sphere 6 | 332,520 | 146,328 | 4,078 | 186,192 | 46,950 | 561,600 |
| Deformed 6 | 839,160 | 285,552 | 9,354 | 553,608 | 0 | 641,472 |
| Deformed 8 | 4,717,056 | 811,272 | 36,466 | 3,905,784 | 0 | 641,472 |

Automatic relative to direct on the same ordered sources, with absolute net force and moment for automatic. Every repeated n = 6 row agreed on these printed measurements and counters.

| Shape, n | F | T | U | Net N | Net N·m |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cube 2 | 0 | 0 | 0 | 1.54e5 | 1.96e11 |
| Cube 4 | 8.03e−9 | 1.64e−8 | 1.27e−10 | 1.54e5 | 3.63e11 |
| Cube 6 | 6.36e−9 | 1.45e−8 | 1.39e−10 | 1.75e5 | 1.55e11 |
| Cube 8 | 5.59e−9 | 1.11e−8 | 1.06e−10 | 5.23e5 | 1.01e11 |
| Sphere 6 | 8.84e−9 | 1.61e−8 | 1.53e−10 | 1.05e5 | 7.79e10 |
| Deformed 6 | 7.61e−9 | 1.63e−8 | 1.03e−10 | 3.10e5 | 5.75e10 |
| Deformed 8 | 5.82e−9 | 1.30e−8 | 8.26e−11 | 3.43e5 | 6.53e10 |

Against the independent cube reference the largest normalized errors occur on the coarsest body. On these rows doubling the reference panels changed normalized force by at most 6.13 × 10⁻¹⁰, scaled moment by less than 4 × 10⁻¹³ and relative energy by less than 9 × 10⁻¹¹. The production probe agreed with the finer integral to within 2 × 10⁻⁹ J/kg, 10⁻¹⁴ m/s² and 10⁻¹⁴ rad. This check also includes the local pair integration error common to both mechanical traversals.

| Shape, n | F | T | U |
| --- | ---: | ---: | ---: |
| Cube 2 | 6.09e−6 | 1.15e−6 | 4.77e−8 |
| Cube 4 | 2.16e−6 | 4.48e−7 | 1.83e−8 |
| Cube 6 | 1.33e−6 | 2.63e−7 | 9.07e−9 |
| Cube 8 | 9.23e−7 | 1.79e−7 | 5.36e−9 |
| Sphere 6 | 1.85e−6 | 3.06e−7 | 1.16e−8 |

### Changes on the same inventory

`verify` passed on the 384- and 1,296-volume cubes and 192-volume stepped sphere. Translation preserved all measured forces, couples and energy exactly on these grids. Rebuilding the index and calling the public function reproduced every mechanical output and the probe exactly. Reversal changed F by at most 1.82 × 10⁻¹⁶ and T by less than 8 × 10⁻¹⁷, with identical total energy.

The table compares automatic with its rotated original in the same frame and reports the separate local exchange. The response error is the norm of the **difference of changes** divided by the independent change norm. This catches a stale distant result even when the change is tiny compared with the original force.

| Shape, n | Rotation F | Rotation T | Rotation U | Remote change N | Relative response error | Energy change J |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cube 4 | 1.33e−10 | 3.66e−11 | 2.00e−15 | 1.05471281e16 | 2.56e−7 | +4.03045003e22 |
| Cube 6 | 7.36e−10 | 2.49e−10 | 3.93e−13 | 2.86622412e14 | 2.51e−10 | +5.24779469e21 |
| Sphere 4 | 1.99e−15 | 8.78e−16 | 1.44e−16 | 3.02206995e16 | 1.30e−8 | +1.81584930e22 |

For the 1,296-volume cube, the independent change was 2.866224123312 × 10¹⁴ N and +5.247794814743 × 10²¹ J. The corresponding automatic numbers were 2.866224123641 × 10¹⁴ N and +5.247794687199 × 10²¹ J. The smallest remote signal in this set survived the new grouping. All three exchanges preserved the retained field, total kilograms and distant mass exactly.

### Cost of repeated local geometry

To isolate [near reuse](gravity-near.md) on `ce79810e`, link a separate timing control against the **same** release archives. Its test translation unit supplies an unconditional call to the original pair solver in place of the archive member for `repeatedInteraction`. The control keeps the production traversal and counters. The normal executable above is used for all accuracy checks.

```sh
build=.out/simulation/build
clang++ -std=c++23 -O3 -Wall -Wextra -Wpedantic -Werror \
  -I@world/src -I@simulation/src -I@simulation/test -x c++ - \
  -L"$build"/macosx/arm64/release -lderivean-simulation -lderivean-world \
  -o .out/simulation/tree-without-reuse <<'CPP'
#include "gravity-scaling/ScalingStudy.hpp"
#include "gravity-near/fn/RepeatedInteraction.hpp"
#include "gravity-interaction/fn/BodyInteraction.hpp"
namespace derivean::simulation::gravity {
std::expected<GravityInteraction, std::string> repeatedInteraction(
    RepeatedGeometry&, const GravityBody& first, const GravityBody& second,
    const world::MaterialVolume& firstExtent, const world::MaterialVolume& secondExtent) {
    return bodyInteraction(first, second, firstExtent, secondExtent);
}
}
int main(int count, char** arguments) {
    return derivean::simulation::test::gravityScaling::runStudy(count, arguments);
}
CPP
for shape in cube deformed; do
    /usr/bin/time -l "$study" "$shape" 6 direct
    /usr/bin/time -l .out/simulation/tree-without-reuse "$shape" 6 automatic
    /usr/bin/time -l "$study" "$shape" 6 automatic
done
```

One run per process. Memory is the process peak for the named method alone. Both tree variants made the same number of direct and group visits and agreed on the printed total energy. On the regular cube, 77,826 hits reduced elapsed time by a factor of 5.61 relative to the tree without reuse. On the deformed body the table allocated 641,472 bytes with zero hits. The 0.6% timing difference there is too small to distinguish from noise in this run.

| Shape, n | Direct s | Tree without reuse s | Automatic s | Peak MB in same order |
| --- | ---: | ---: | ---: | ---: |
| Cube 6 | 5.385 / 5.384 | 3.910 / 3.904 | 0.697 / 0.696 | 3.21 / 6.80 / 7.13 |
| Deformed 6 | 5.055 / 5.053 | 3.500 / 3.499 | 3.522 / 3.521 | 3.34 / 6.64 / 7.34 |

### Failure controls

On the 48-volume cube, separate fault injections into copies of the input or output rejected a negative component mass, one missing volume, a non-finite torque, a spurious 10²⁰ N·m couple, a zeroed nonzero mean acceleration, doubled binding energy and reuse of the unchanged result after the local exchange. The stale result predicted zero against a 9.16 × 10¹⁸ N change. The driver also rejected zero, negative, malformed and odd sizes, unknown shape and mode, and a request for the cubical verification on deformed cells.

The normal fast suite excludes these study headers. For standalone sanitizer checks, run `mise run sanitize`, rebuild the driver above against `build-asan` with `-O2 -g -fno-omit-frame-pointer -fsanitize=address,undefined` in place of `-O3` and against `build-tsan` with `-fsanitize=thread` instead. With leak detection disabled, both instrumented executables passed `cube 4 verify` and `deformed 4 compare` on `422820fe`.

### Scope

The `field` mode also ran at n = 16 and 24 on the cube. For 24,576 and 82,944 tetrahedra the mean assembly times were 135.0 / 135.0 µs and 452.5 / 452.4 µs. A single exterior probe took 2.995 / 2.994 ms and 10.374 / 10.369 ms. Peak process memory was 11.94 and 34.95 MB. These two runs excluded mechanics. The probe still visits every volume.

These static workloads represent one field evaluation during construction or an update. Even the regular 3,072-volume automatic case takes seconds on this thread. Neither timing nor accuracy here establishes an interactive planet budget. The deformed comparison isolates the additional solver discrepancy against direct, with no independent cubical solution for that geometry. No hydrostatic iteration, material evolution, large moving planet, multithread scaling, rendering or Windows measurement is included.
