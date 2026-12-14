# Closed tetrahedron and box intersections

The [geometry API](../@world/src/material-geometry/fn/IntersectVolumeMomentsExact.hpp) takes the four corners of a nondegenerate tetrahedron, a closed axis-aligned box and an explicit origin `o`, all in planet-frame metres. Box axes may have zero width. The outputs describe the intersection of the geometry supplied as binary64 values. The routine reports invalid geometry, inverted intervals or nonfinite inputs as unavailable.

Each vertex is an extreme point of the closed intersection. Vertex order is unspecified. Empty support has an empty vertex list. Contacts along a face, an edge or a point retain their vertices and contribute zero volume and moments. All local coordinates use `r = position − o`. The output contains `V = ∫ dV` in m³, `M = ∫ r dV` in m⁴ and the symmetric matrix `Q = ∫ r rᵀ dV` in m⁵ in X, Y, Z order. Choose an origin near the support for use by downstream floating-point calculations.

## Geometry and integration

The [S01 exact arithmetic](matter.md#intersections-and-balances) represents binary64 inputs as dyadic rationals and subtracts the origin exactly. In a common integer frame, each tetrahedral face contributes an inward plane inequality. A box contributes planes where its bounds cut the source bounds. A corner of the bounded intersection is the solution of three independent tight plane equations. The algorithm solves those triples and retains a corner exactly when it satisfies every closed inequality. A complete set of incident planes identifies a corner that several triples produce. Equality is retained even when the intersection has no interior.

The full containment cases integrate the tetrahedron or the box directly. For a box with centre coordinate `cᵢ` and width `wᵢ` relative to the origin, the first moment is `Vcᵢ`. The diagonal second moment is `V(cᵢ² + wᵢ²/12)`, and off-diagonal entries are `Vcᵢcⱼ`. Direct one-dimensional integration over the interval on each axis gives these products.

For a partial clip, each boundary face consists of its incident vertices. Its cyclic order is evaluated in a projection that preserves distinct points in the face. The algorithm triangulates each face around a vertex and joins those triangles to a common apex chosen from the intersection vertices. Faces incident to that apex produce zero volume. Convexity ensures the resulting tetrahedra partition the support. A contact alone gives a zero scalar triple product for each piece.

For a tetrahedral piece with volume `v` and four local vertices `rₖ`, write `s = ∑ rₖ`. Its moment contributions are:

```text
V = v
M = v s / 4
Q = v (s sᵀ + ∑ rₖ rₖᵀ) / 20
```

The barycentric monomial integrals are `v/4` for one coordinate, `v/10` for its square and `v/20` for a product of distinct coordinates. See Powell and Abel, equations 3.2 and 3.3 and §4.3 in [the geometry credits](credits.md#geometry-and-numerical-methods).

## Precision and consumers

Affine field integrals and extrema can use the rational outputs directly, so the complete integral or exact vertex value is evaluated before conversion. For example, an affine momentum density `p(r) = a + B r` integrates to `Va + BM`. Its angular momentum about the supplied origin uses `M × a` and the contractions of `Q` with `B`. Field values, units and rounding belong to the owning reader.

The [binary64 API](../@world/src/material-geometry/fn/IntersectVolumeMoments.hpp) rounds moments and each coordinate once, using [round to nearest with ties to even](credits.md#geometry-and-numerical-methods). The rounded result is unavailable when a positive volume or positive diagonal second moment rounds to zero, or when an output needs a nonfinite value. A signed first or mixed second moment can round to zero. Each coordinate has a tight outward interval using the two adjacent binary64 values around the exact coordinate, or an exact singleton when it is representable. For a certified affine bound evaluated from those intervals, arithmetic on the coefficients and coordinate bounds must also enclose rounding error.

The [S01 scalar volume query](matter.md#intersections-and-balances) still provides the original volume-only path for homogeneous reads. The exact moment API does additional work to keep the true boundary for range queries and preserve the full integrals for affine reads.
