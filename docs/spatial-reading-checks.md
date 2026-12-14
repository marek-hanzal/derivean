# Production spatial reading checks

[S09d #504](https://github.com/marek-hanzal/derivean/issues/504) exercises the [hybrid and control budgets accepted in S09c](spatial-accuracy.md#accepted-control-budgets) through the production `@world` read functions. The fixtures publish one immutable `MatterView` each. Every result remains tied to the source fields and revision. The fixtures represent static snapshots with explicit coordinates and coefficients. They need no seed, physical timestep or running game.

## Reproduce

From the repository root, build and run the standalone native test target without arguments.

```sh
(cd @app && xmake f -m release -y && xmake build -j 2 derivean-spatial-accuracy-tests)
.out/engine/derivean-spatial-accuracy-tests
```

The test target exercises point and oriented trace reads, clipped integrals and bounds, field validation, closed intersections, contacts, legacy consumers, shape detail and the spatial cut display. The S09c profile, shape and seed-42 groups remain part of the target. Open `.out/spatial-accuracy/index.html` to change the section of the sphere, layer and gap controls. The page consumes sections emitted by the test executable.

A point uses `readPosition(view, planetPositionMeters)`. Use its `sample` for local component densities, energy density, momentum density and velocity. `material` retains the owning inventory entry and its average properties. A point on a coincident boundary uses the S01 tie order. Pass an explicit direction to select an incident side. For boxes use `readVolume(view, planetBox)` or add an angular reference origin for the angular momentum integral. Inspect the occupied volume separately from the query volume. For bounds use `readRange(view, planetBox, request)` and inspect the quality, both enclosures, witness positions and strict comparison status. A closed box can touch an adjacent trace with zero integrated contribution.

## Peak and immutable source

The fixture places 24 tetrahedra in a 1 m cube. Four slabs separate the background, the ascending and descending sides of the peak, and the remaining background. The independent reference integrates the areas of the triangles omitted at the two ends of a crop. Component 1 rises with slope 40 kg/m⁴ from zero at X = 0.30 m to 2 kg/m³ at X = 0.35 m and falls to zero at X = 0.40 m. Its integral is `0.5 × 0.10 m × 2 kg/m³ × 1 m² = 0.10 kg`. An upward rounding allowance of four binary64 steps in each nonzero input mass keeps the stored zero-density traces nonnegative under exact validation. The test compares the result to the original triangle.

Whole, four equal, 100 equal and seven unequal crops each check constituent mass against the independent integral. Every crop is also checked separately. The global range must resolve the apex inside the query at the represented position. The read results and binary64 authority columns are compared before and after the acceptance reads, an index rebuild from 0.25 to 0.125 m and overlapping reads on both index instances. A separate commit of the same fixture in reverse input order must agree within the physical tolerances. The default point at the discontinuous apex must select the positive X trace at 3 kg/m³ in both input orders.

The [S09h peak check](../@engine/test/spatial-accuracy/PeakReadingAcceptance.cpp) runs as part of the executable above and reports lines beginning with `S09h peak`. It reads 5, 11 and 101 evenly spaced points along X at Y = 0.375 m and Z = 0.625 m, with the apex at X = 0.35 m and X = 0.62 m in otherwise equivalent controls. The point readings supply lower witnesses for the strict 1 kg/m³ threshold. A certified range over the stored affine field drives the activity decision independently of the observation count. On the same snapshot, the test separately tightens the adaptive readout's density error budget. It reports the certified bound, the error against the analytic triangle, and the query count and elapsed time for local and uniform evaluation.

The homogeneous control certifies a zero upper bound for the tracked constituent. With only point samples, the decision remains unresolved until one exceeds the threshold. Removing the gradients while keeping the tetrahedra and constituent totals leaves a field of owner averages. Its numerical enclosure describes those averages. When the representation error is unknown, the physical activity decision on the lost peak remains unresolved.

Component 2 jumps from 1 to 3 kg/m³ across the apex. A box ending exactly at the apex has the right trace in its closed bounds and only the left material in its mass. A zero-width plane there resolves both traces with zero volume. A strict comparison to 3 kg/m³ excludes equality. A point inside the known empty margin has no matter sample. An absent snapshot is rejected and an occupied range with an unsupported pressure law is unresolved. The translated variant puts the peak at local X = 0.62 m with its origin at `(6371000, −2352000, 1590000) m`. The allowed errors are the S09c budgets plus the binary64 coordinate spacing at that origin propagated through the 40 kg/m⁴ slope and the support extent. Against the initial integrated production read revision `ce7f9986`, the four origin partitions differed from 0.10 kg by at most 2.8 × 10⁻¹⁷ kg. The shifted apex read at 0.620000000112 m locally, the maximum was 1.999999992549 kg/m³, and the shifted partitions all returned 0.099999999254942 kg. The reindex changed 672 references to 4,224 while keeping the observed crop and authority bitwise identical. On `21a13dac`, committing the same tetrahedra and extensive totals through S01 with the uniform representation gives 1.5 kg/m³ at `(0.35, 0.37, 0.63) m`. The same point reads 2 kg/m³ with the affine field.

A separate fixture puts the apex and the component 2 jump on the exact index boundary X = 0.5 m at a cell width of 0.25 m. The plane itself has zero volume and 24 closed candidates. On each side, a 0.0625 m crop has 12 interior and 24 closed candidates. The touching owner appears only among the closed candidates. Closed ranges on the plane and on both crops see 1 and 3 kg/m³. Explicitly oriented points select the matching owners. The left crop has 0.0625 kg of component 2 and the right crop has 0.1875 kg.

## Rotation, signed and small integrals

The rotating box has local bounds `[-2, 2] × [-1, 1] × [-0.5, 0.5] m` and constant density 3 kg/m³. Its momentum density is `ρ ω × r`, with angular velocity 2 rad/s about local Z. Point samples at local `(±1, 0, 0) m` give `(0, ±2, 0) m/s`. The analytic axial inertia is `24 kg × (4 + 1) m² / 3 = 40 kg·m²`. It gives total linear momentum zero, angular momentum `(0, 0, 80) kg·m²/s` and resolved kinetic energy 80 J. See the rigid-body references in [geometry and numerical methods](credits.md#geometry-and-numerical-methods).

The crop integral of angular momentum comes from `readVolume` with its reference origin. The test independently integrates kinetic energy from production point samples. In each dimension, the three nodes are the interval midpoint and ±¾ of its half-width. Their respective weights are 11/27, 8/27 and 8/27. The symmetry and weighted second moment reproduce all terms through degree three on the interval. The tensor product integrates `ρ |v|²/2` for this constant-density affine velocity. This check covers the prescribed polynomial fixture. The volume API returns the signed internal energy separately.

The whole box and its opposite halves also check signed internal energy and momentum. A crop only `2⁻¹⁸ m` wide away from the spin axis keeps small linear and angular contributions, including negative off-axis terms. Reading the positive half about a point one metre above the axis origin adds 24 kg·m²/s along local X. The same checks repeat after translating the box and axis by `(6371000, −2352000, 1590000) m` and mapping its local Z axis to planet X by a cyclic permutation. For the measured run the small crop retains 7.15255737304688 × 10⁻⁷ kg, angular momentum `(−3.57628550773370 × 10⁻⁷, −1.34110450744629 × 10⁻⁷, 1.63913318829839 × 10⁻⁶) kg·m²/s` and kinetic energy 1.63913318829839 × 10⁻⁶ J. With the same extent and inventory totals in the S01 uniform representation on `21a13dac`, the negative X probe read velocity `(−1, −2, 0) m/s`. S09d preserves the intended zero X component. The independent rectangular integrals use `mean(x²) = midpoint(x)² + width(x)²/12`. Each linear and angular component uses a tolerance of 10⁻¹⁰ times its own integrated absolute contribution, in kg·m/s and kg·m²/s respectively. Local Z linear momentum is exactly zero because its density is identically zero.

## Numeric limits

A uniform tetrahedron with volume 4 m³ carries the smallest negative nonzero binary64 total internal energy. Its local energy density cannot be represented. The point response retains the owner and reports an unresolved sample with a reason, while a full volume query returns the assigned energy and a nearby vacuum point has no owner.

A nearly coplanar homogeneous tetrahedron has a cap with one eighth of its source volume. In both corner orders, the default integral uses analytic normalization and matches the explicit analytic read at 1.9402549011752 × 10⁻¹¹ m³ and 0.375 kg. Opposing signed contributions of ±2¹⁰⁰ preserve a residual of 1 in J and kg·m/s in either inventory order.

A lower eighth in height of the unit simplex keeps 169/512 of each uniform input. A contribution from one smallest subnormal total is too small to represent. Two equal contributions sum to 169/256 of that value and round to the smallest subnormal. This checks output rounding for component mass, negative internal energy and Y momentum. Each source in the momentum fixture has exactly 1 kg, so its aggregate velocity is representable before clipping. Separate reflected pairs check nonzero subnormal contributions on both sides. The unequal opposite pair has a nonzero remainder that rounds to zero. The equal pair rounds to one subnormal unit only after summation. A tip crop of normal inputs preserves a one-unit residual that would disappear if the two contributions rounded first.

## Homogeneous workload

The benchmark places 64 identical tetrahedra with a 1 m leg in a `4 × 4 × 4` lattice, 2 m apart. All use two components, signed internal energy and constant momentum. It reads the same 64 positions, interior boxes and cropped simplices in the same fixed permutation against local `main` at `21a13dac2a4057d1d0557d468aa01ebbe83a7413` and the S09d candidate. Each volume group has 64 candidates and 64 positive source contributions per pass. The interior box has volume `1/512 m³`. The cropped simplex removes a similar simplex with ¼-scale edges, leaving volume `(1 − 1/64)/6 m³`.

Each timing is the median of seven batches. Each point or box batch makes 64 passes over the 64 coordinates. Each index batch makes 64 rebuilds from 2 m to 0.5 m cells. An untimed pass checks every query against the homogeneous analytical result. The public calls tested are `readPosition(view, position)`, `readVolume(view, box)` and `rebuildIndex(view, layout)`. Both revisions evaluate identical inputs. The point benchmark consumes the owning density in S01 and the correctly rounded local density from `sample` in S09d. Retained bytes include object and vector capacities. They exclude allocator metadata, temporary buffers and query results. No archive-format change is exercised here. This local synthetic workload does not establish a planet-wide budget or timings on Windows.

### Measured cost

macOS arm64, Apple M3 Max, Apple clang 21.0.0, xmake release world libraries and the same benchmark translation unit compiled with `-std=c++23 -O2`. These are medians of seven paired process trials with the execution order reversed on alternating trials.

| Operation | Baseline `21a13dac` | Exact point candidate `c2dcbd3e` |
| --- | ---: | ---: |
| 2 m index, point | 92.906 ns | 153.127 ns |
| 2 m index, interior box | 1,201.304 ns | 1,209.808 ns |
| 2 m index, cropped simplex | 225.118 ns | 244.263 ns |
| 0.5 m index, point | 95.693 ns | 154.887 ns |
| 0.5 m index, interior box | 1,221.639 ns | 1,207.642 ns |
| 0.5 m index, cropped simplex | 402.049 ns | 409.861 ns |
| Rebuild 2 m to 0.5 m | 8.738 µs | 8.726 µs |
| Retained field bytes | 10,888 B | 10,936 B |
| 2 m index, 64 references | 1,128 B | 1,128 B |
| 0.5 m index, 512 references | 8,296 B | 8,296 B |

The point increase was approximately 59–60 ns per read. At 2 m the seven point trial medians were 91.807–96.232 ns at baseline and 150.584–155.853 ns in the candidate. At the same index width, the cropped simplex increased by 19.145 ns per read. The seven trial medians for that crop ranged from 216.594 to 230.642 ns at baseline and from 237.854 to 252.645 ns in the candidate. The remaining box and rebuild trial intervals overlapped. The homogeneous field has no gradient allocations. Its retained object grows by 48 B for the two sparse-field vector descriptors.

To repeat the before-and-after measurement, build `derivean-world` in release mode in each revision's checkout. From this checkout use the same [benchmark source](../@engine/test/spatial-accuracy/HomogeneousReadingCost.cpp) with a driver that returns `checkHomogeneousReadingCost() ? 0 : 1`. Compile both executables with the same compiler and flags, giving each executable only the headers and static world library from its revision. Run the two executables in alternating order and take the median across process trials.
