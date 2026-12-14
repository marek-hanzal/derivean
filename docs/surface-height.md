# Surface height and radial depth

## One reference per inventory

Measure [the reference](../@world/src/surface-height/fn/SurfaceHeight.hpp) once from each retained [S01 inventory](matter.md#committed-inventory). Use the same result for surface selection, sections, legends and readings of that revision. Identity follows the retained fields, including across a rebuild of the index. Separate worlds can share a revision number. An empty inventory has no center of mass or reference radius.

For tetrahedron i use its uniform centroid cᵢ, component mass sum mᵢ in kg and occupied volume vᵢ in m³. Accumulate the three first moments, mass and volume with [S01 compensated sums](matter.md#intersections-and-balances). The reference for the nonrotating body is a sphere with

- C = Σ(mᵢ cᵢ) / Σmᵢ in planet coordinates, in metres.
- R₀ = ∛(3 Σvᵢ / (4π)) in metres, as in the [S06 occupied shell measurement](hydrostatic-spatial.md). Empty margins, voids, index cells and the bounding sphere contribute no volume.

For a surface point p the radial direction is u = (p − C) / |p − C|. Height h = |p − C| − R₀(u) is signed, in metres. Here R₀ is the same in every direction. Zero marks the sphere. A negative height is compatible with a dry exposed floor. [MOLA EGDR SIS, Appendix B.1, pp. B-2–B-3](credits.md#surface-height) supports subtracting radial distances in the same direction. DeRivean uses individual surface positions and its own geometric reference, without the Martian equipotential, parameters or gridded medians.

When comparing revisions, report both C and R₀ and their changes. The change in h includes the change of distance to C and the subtraction of the change in R₀. A material motion requires tracking the material itself. A fixed planet coordinate can be occupied by different material or become empty.

## Ray and contact ownership

[Surface rays](../@world/src/surface-ray/fn/ReadSurfaceRay.cpp) take a finite planet position o in metres and any finite nonzero direction d. Neither C nor R₀ enters the intersection. For each S01 tetrahedron, enclose the line's intersection with its coordinate bounds by rounding subtraction and division outwards separately. Only positive or zero ray parameters can contribute. A surviving box only admits a candidate. The [S01 orientation predicate](matter.md#precision-and-reproducibility) tests the plane spanned by d and each independent coordinate axis through o. Reject a tetrahedron if all corners are strictly on one side, or if three are strictly on one side and the fourth lies on the plane. In the latter case the only possible contact is one vertex. This avoids clipping every central cone when the line passes through their common apex.

Clip the line o + t d to four half-spaces. For a face anchored at a, choose its cross product n toward the opposite vertex. Interior points satisfy n·(o − a) + t n·d ≥ 0. A positive slope gives a lower bound, a negative slope an upper bound. For zero slope accept the inside, reject the outside, and use [S01 point ownership](matter.md#precision-and-reproducibility) on a coincident face. The first nonzero inward normal component in X,Y,Z order must be positive. An isolated tangency spans no material and contributes no crossing.

Use the [same exact integer scaling](../@world/src/material-geometry/fn/ExactVector.hpp) for all coordinates of a tetrahedron, o and d. The common cubic scale cancels from each bound. Compare fractions with positive denominators by integer cross products. S01 forbids overlapping interiors. Merge intervals that share an endpoint before dropping negative endpoints. Thus an internal face through the ray origin cannot create an entry at zero. Every positive gap survives, even when two distances round to the same double. Crossing order in the returned vector is authoritative. [Boost.Multiprecision](credits.md#geometry-and-numerical-methods) evaluates the final displacement and position as exact rational expressions before conversion to metres. For a signed ratio, the difference between the leading bit indices of its magnitude and denominator gives either the true binary exponent or one more. Choose the smaller spacing, bounded below by 2⁻¹⁰⁷⁴ m. Double it if the quotient would need more than 53 bits. Divide the integers and compare twice the remainder with the divisor, rounding ties to even. Distance is the Euclidean length of the rounded displacement. A nonfinite result or a positive displacement rounded entirely to zero is an error.

A crossing identifies the point on the occupied side by its index in the retained fields. Use that point for material properties even when the rounded position would fall on the vacuum side under a fixed-position query. Both entries and exits have zero depth. Preserve all crossings for overhangs.

For a fixed position, `readRadialDepth` first applies S01 point ownership. A position assigned to vacuum has no depth, even if a ray picked the same coordinates on an exposed face. For a position assigned to matter, follow the outward radius. At C the caller must specify an outward direction. No depth query uses the measuring radius.

- A crossing at t = 0 gives zero depth in either direction of transition. At the underside of an overhang the ray enters matter at its origin. The distance to the later exit measures the overhang’s thickness along the ray. At an outward exit the ray starts on the boundary and immediately reaches vacuum.
- An interior point has depth equal to the distance to the first outward exit. A later body beyond a gap contributes nothing.
- At an isolated contact assigned to matter the ray meets vacuum immediately outward. Depth is zero whether the ray enters another body later or has no crossings.

## Reproduction and limits

Run `mise run test-core --only surfaceHeight` and `mise run test-integration --only surfaceHeight`. The [core cases](../@simulation/test/surface-height/SurfaceRayTests.cpp) include an overhang, a mass change at fixed volume, shared faces, edges, vertex contacts, adjacent representable positions and both input orders. An origin at Z = 10²⁰ m gives the same rounded distance on both sides of a single-spacing gap at 6,371,000.5 m. The two positions and their order must survive. Exact checks cover endpoint identity and midpoint rounding. The 10⁻¹⁴ m tolerance covers norms and sums on the unit cube.

The [dry basin](../@simulation/test/surface-height/SurfaceProjectionTests.cpp) has half-thickness clamp(3400 + |X|, 3800, 4940) m along Z, for |X| ≤ 5000 m. Mirror symmetry sets C at the origin. Extrude along Y by the volume of the 5000 m sphere divided by the XZ area from rectangles and trapezoids. Thirty equal-density tetrahedra carry three component keys. Cast from twice each position towards the origin and compare the selected point with a one-sided S01 section on the free face. The opposite side must be empty. Repeat with only the measuring radius increased by 200 m. Require identical positions, directions of travel across each boundary, distances and point owners in the same inventory.

| Site (X, Y, Z) in m | h at R₀ = 5000 m | h at R₀ = 5200 m |
| --- | ---: | ---: |
| Floor (0, 0, −3800) | −1200 m | −1400 m |
| Slope (1400, 0, −4800) | 0 m | −200 m |
| Rim (1920, 0, −4940) | +300 m | +100 m |

The rim is 1500 m above the floor. Depth is zero on the floor and 100 m at (0, 0, −3700) m. The point (0, 0, −4400) m is vacuum 600 m above the floor. Allow 10⁻¹⁰ m for the centroid, cube root and radial subtraction at 5 km, and 10⁻⁸ m² for clipped section areas of order 10⁴ m². These are arithmetic tolerances.

For [S06](hydrostatic-geometry.md) use four equal-volume shells, 10²⁴ kg each, aggregate sphere radius 6,371,000 m, no seed or time advance. Test refinements 0, 1 and 2 independently. Compare through-center rays with the stored outer triangle at its centroid, edge midpoint and vertex and with the antipodal exit. Allow 10⁻⁷ m for geometry and radius arithmetic at planetary scale. The full local sweep over the centroid, midpoint of the first edge and all three vertices of every outer face gave 2100 rays, two crossings each and at most 1.15 × 10⁻⁹ m position error. This measures the planar mesh. It does not bound its departure from a smooth surface.

### Single-query cost

Apple M3 Max, macOS arm64, Apple Clang 21 release. On the same four-shell controls, take the median of 51 batches of three calls, in µs per call. Cast from 2R(2,3,6)/7 along (−2,−3,−6). The offset ray starts at (R/2,0,2R) and travels along −Z. Measure depth at R(2,3,6)/28. Compare the first exact clipping implementation at `bd949f48` with the added plane rejection and integer rounding. The reference occupies 48 bytes and shares the fields. Peak resident size for the whole measurement process was 4.06 MB before and 3.96 MB after, including the three mesh constructions in sequence. Small timing and memory differences depend on local load and allocation.

| Points | Reference | Through center before | Through center after | Offset before | Offset after | Depth after |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 1.85 | 405 | 212 | 253 | 217 | 67 |
| 800 | 7.47 | 520 | 311 | 322 | 226 | 90 |
| 3200 | 30.68 | 1719 | 522 | 481 | 308 | 151 |

The CPU query scans the stored tetrahedra once and sorts only occupied intervals. Time scales with inventory size, exact integer widths and the number of intersections. These costs apply to individual selections and depth readings. They exclude rendering, thermodynamic recovery and gravity.
