# Surface height and radial depth

## One reference per inventory

Measure [the reference](../@world/src/surface-height/fn/SurfaceHeight.hpp) once from each retained [S01 inventory](matter.md#committed-inventory). Use the same result for surface selection, sections, legends and readings of that revision. Identity follows the retained fields, including across a rebuild of the index. Separate worlds can share a revision number. An empty inventory has no center of mass or reference radius.

For tetrahedron i use its uniform centroid cᵢ, component mass sum mᵢ in kg and occupied volume vᵢ in m³. Accumulate the three first moments, mass and volume with [S01 compensated sums](matter.md#intersections-and-balances). The reference for the nonrotating body is a sphere with

- C = Σ(mᵢ cᵢ) / Σmᵢ in planet coordinates, in metres.
- R₀ = ∛(3 Σvᵢ / (4π)) in metres, as in the [S06 occupied shell measurement](hydrostatic-spatial.md). Empty margins, voids, index cells and the bounding sphere contribute no volume.

For a surface point p the radial direction is u = (p − C) / |p − C|. Height h = |p − C| − R₀(u) is signed, in metres. Here R₀ is the same in every direction. Zero marks the sphere. A negative height is compatible with a dry exposed floor. [MOLA EGDR SIS, Appendix B.1, pp. B-2–B-3](credits.md#surface-height) supports subtracting radial distances in the same direction. DeRivean uses individual surface positions and its own geometric reference, without the Martian equipotential, parameters or gridded medians.

When comparing revisions, report both C and R₀ and their changes. The change in h includes the change of distance to C and the subtraction of the change in R₀. A material motion requires tracking the material itself. A fixed planet coordinate can be occupied by different material or become empty.

## Ray and contact ownership

[Surface rays](../@world/src/surface-ray/fn/ReadSurfaceRay.cpp) take a finite planet position o in metres and any finite nonzero direction d. Neither C nor R₀ enters the intersection. For each S01 tetrahedron, enclose the line's intersection with its coordinate bounds by rounding subtraction and division outwards separately. Only positive or zero ray parameters can contribute. A surviving box only admits a candidate.

Clip the line o + t d to four half-spaces. For a face anchored at a, choose its cross product n toward the opposite vertex. Interior points satisfy n·(o − a) + t n·d ≥ 0. A positive slope gives a lower bound, a negative slope an upper bound. For zero slope accept the inside, reject the outside, and use [S01 point ownership](matter.md#precision-and-reproducibility) on a coincident face. The first nonzero inward normal component in X,Y,Z order must be positive. An isolated tangency spans no material and contributes no crossing.

Use the [same exact integer scaling](../@world/src/material-geometry/fn/ExactVector.hpp) for all coordinates of a tetrahedron, o and d. The common cubic scale cancels from each bound. Compare fractions with positive denominators by integer cross products. S01 forbids overlapping interiors. Merge intervals that share an endpoint before dropping negative endpoints. Thus an internal face through the ray origin cannot create an entry at zero. Every positive gap survives, even when two distances round to the same double. Crossing order in the returned vector is authoritative. [Boost.Multiprecision](credits.md#geometry-and-numerical-methods) evaluates the final displacement and position as exact rational expressions before conversion to metres. Distance is the Euclidean length of the rounded displacement. A nonfinite result is an error.

A crossing identifies the point on the occupied side by its index in the retained fields. Use that point for material properties even when the rounded position would fall on the vacuum side under a fixed-position query. Both entries and exits have zero depth. Preserve all crossings for overhangs. For a fixed position, first use S01 ownership. Vacuum has no depth. In matter, depth is the distance to the first exit along the outward radius of the occupied run containing the position. A boundary with vacuum immediately outward has depth zero. At C the caller must specify an outward direction. No depth query uses the measuring radius.
