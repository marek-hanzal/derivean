# Terrain coverage in flight

[Coverage](../@engine/src/terrain-detail/schema/Coverage.hpp) is a read-only product of
one committed [stream source](voxel-stream.md). The source owns matter, its matching
material column and the exact run, revision and clock. A camera may change work requests
but cannot change this source. Distant Horizons (see [credits](credits.md)) motivates
keeping a cheaper complete representation available beyond the native footprint.

## Three-dimensional support and identity

[Exterior extraction](../@engine/src/terrain-boundary/fn/Exterior.cpp) starts with the
four faces of every changed S01 tetrahedron. Disjoint interiors make an identical pair
internal. For each remaining face, query closed candidates, reject contacts on the
wrong side with the S01 orientation predicate and subtract exactly coplanar contact
polygons using the existing rational world operations. Triangulate the exposed pieces
with outward winding. A gap of even one representable spacing remains open. This also
retains internal cavities, the underside of an overhang and all sides of detached pieces.
The depth test resolves occlusion. There is no radial visibility or distance cutoff
other than the flight projection. A distant triangle keeps its actual S04 owner.

A global region address consists of three signed indices and a level. Choose the smallest
side of the form 2 m × 2^level at least as large as every dimension of the source box.
Floor the midpoint divided by that side on each axis. The midpoint belongs to one cell,
and the entire support fits within one side of the cell centre on each axis. The centre
is the stable local origin. Actual triangle bounds govern visibility. Regions may overlap
in space, and each patch has exactly one owner. Triangle corners stay in planetary
binary64 metres. Changing the camera origin cannot renumber them.

[Revision planning](../@engine/src/terrain-revision/fn/PlanCoverage.cpp) compares source
extents in point order and invalidates changed addresses and contact candidates at
**both** endpoints. A split, disappearance or reordering can change point addresses.
A point number indexes only the source retained by that coverage. After rebuilding
affected fragments in canonical order, compare geometry and point bindings, S04 component
identities and phase volumes, and temperatures separately. Changing a binding invalidates
all three inputs. An unchanged binding permits retaining optical inputs during motion
when their values match exactly. An unchanged region retains its immutable handle.
Generation numbers describe changes along that run's accepted sequence. Cache by handle
across independently constructed sequences. A different run or a non-advancing revision
with a different source starts fresh. A repeated identical source shares every region.
There is no extrapolation between samples, including on pause.

The complete product budget is 16,384 source volumes and 262,144 boundary triangles.
The current 3,200-volume desktop initialization leaves headroom for fragmentation.
An exhausted or cancelled build returns an error. The stream can keep a previously
completed frame. A partial boundary is never published.

## Projected size

[Selection](../@engine/src/terrain-detail/fn/SelectDetail.cpp) requires the same
revision as the camera. It clips only the request polygons, using the repeated plane
clipping of Sutherland and Hodgman (1974). The complete mesh survives a missing tile.
Following Hoppe (1997, §4, [credits](credits.md)), use the view frustum and a projected
geometric scale. The following bounds use a pinhole camera and square drawable pixels.

Let `s = 0.125 m`, `f = heightPixels / (2 tan(verticalFieldOfView / 2))`, and let
`h` and `v` denote the tangents of the half horizontal and vertical fields of view.
At positive forward depth `z`, the maximum local stretch of `f (x, y) / z` inside the
frustum is bounded by `f sqrt(1 + h² + v²) / z`. Integrating over the visible part
of an edge bounds its length with the smallest depth along that part. Clip candidate
triangles at `s f sqrt(1 + h² + v²)` metres for one pixel. Expand all clipping planes
and tile slabs by the [one-way native face error](voxel-grid.md) of `sqrt(3) s`.
Sweep each convex patch independently through 4 m XYZ slabs. Empty space between
independent surfaces contributes no requests.

For each tile let `c` be its centre relative to the eye, `w` the unit forward vector,
`d = dot(c,w)`, `a = 2 m` and `m = d - a (|w.x| + |w.y| + |w.z|)`. Keep tiles
straddling the eye plane. For positive `m`, each world axis `eᵢ` has the upper bound

```text
edgePixels ≤ s f (length(d eᵢ − wᵢ c) + sqrt(2) a) / m²
```

Subtracting the endpoint projections gives the displayed numerator at the first
endpoint and the product of the two depths in the denominator. The numerator map
annihilates axis `i`. Its squared norm on a transverse displacement `u` is
`wᵢ² |u|² + dot(w,u)² ≤ |u|²`. A transverse square therefore adds at most
`sqrt(2) a`, and both depths are at least `m`. Drop a tile only when all three bounds
are below one pixel. This bounds edge resolution. It gives no guarantee of subpixel
brightness or silhouette change at a material transition. Thin matter can fall below
the [majority rule](voxel-grid.md). Distant coverage always retains the physical surface.

The separate local window uses a 1 px entry and 0.75 px exit threshold on the broad
bound, with a quarter-region dead band for movement. Its 27 regions follow the closest
visible patch to a point 2 m along the optical axis. Its retention cannot enlarge the
display request footprint on a second identical view. The limit is 131,072 distinct
addresses (3 MiB of payload). Sort and deduplicate at twice that count and again
before prioritization. This allows up to 3 MiB more for transient duplicate addresses,
excluding allocator overhead and capacity rounding. On overflow `surfaceTileBudgetExceeded` is set and
only the complete exterior and separate local window remain requested. Stream limits
on resident faces, bytes and tiles are independent.

## Native display tiles

[Surface tiles](../@engine/src/terrain-surface/fn/BuildSurfaceTile.cpp) own disjoint
32³ voxel boxes aligned at the global origin. Every cell mask and its exposure span
feed one native material choice. Missing cells say nothing about [collision](voxel-collision.md).
The full native query remains the authority for occupancy and physics.

The fast path proves that at most one tetrahedron intersects the complete tile and its
one-cell halo, with at most one separating plane. Classify each normalized S01 plane
at the two support extrema. Allow 128 binary64 epsilons times the absolute offset plus
the maximum coordinate sum for local coefficient conversion, translation and evaluation.
An ambiguous side counts as a cut. More than one possible interface or owner sends the
whole tile to S09b. An empty or completely interior halo has no exposed faces.

For one plane, central symmetry puts the half-volume cut at the cell centre. The
largest normalized normal component has magnitude one. Along that axis the outward
step changes signed distance by exactly one voxel width. Compute the last occupied
cell for every transverse column including the halo. Within the rounding guard use
the actual S01 intersection and the S09b half-volume tie rule. Compare adjacent columns
to recover the exposed face mask. All material weights then have one owner and may
share a normalized unit weight for texture selection. General tiles copy the actual
S09b exposure records, including contacts and mixtures.
