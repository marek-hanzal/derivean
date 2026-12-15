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

For a point `p` relative to the eye, forward vector `w`, depth `z = dot(p,w)`
and world axis `eᵢ`, define `Nᵢ(p) = length(z eᵢ − wᵢ p)`. The projection derivative
along that axis has magnitude `f Nᵢ(p) / z²`. A full edge of length `s` is subpixel
if `s f Nᵢ(p) < z²` everywhere along it. This also covers a clipped portion.

For a 4 m tile with centre `c`, let `d = dot(c,w)`, `a = 2 m` and
`m = d − a (|w.x| + |w.y| + |w.z|)`. Keep tiles with `m ≤ 0` or a centre derivative
that reaches the threshold. On a transverse displacement `u` the squared numerator
is `wᵢ² |u|² + dot(w,u)² ≤ |u|²`. The numerator ignores displacement along axis
`i`. The common minimum depth `m` thus permits immediate rejection when
`s f (maxᵢ Nᵢ(c) + sqrt(2) a) < m²`.

For remaining tiles, use all eight corners. Each numerator is a norm of a linear
map, hence convex. The affine tangent `d (2 z − d)` lies below `z²` by `(z − d)²`.
When `s f maxᵢ Nᵢ(p) < d (2 z − d)` at every corner, convex interpolation proves
the inequality everywhere inside the box. Keep equality. The scale includes a
relative guard of 10⁻⁸ for the 10⁻¹⁰ basis tolerance and arithmetic at planetary
origins. All clipping planes retain the full voxel diagonal padding. The bound
addresses edge length. Brightness and silhouette can still change at material
transitions. Thin matter can fall below the [majority rule](voxel-grid.md).
Distant coverage always retains the physical surface.

Only regions intersecting the one-pixel depth range need triangle clipping. The
local window and display tiles use the same clipped polygon. The 27 native regions
follow the closest visible patch to a point 2 m along the optical axis. Keep the
window until the focus moves more than 0.5 m past a face of its central region.
On thirteen alternating positions 5 mm either side of a region seam this prevents
twelve changes of window (108 additional region requests). The display tile set
and retirement at subpixel range are independent of earlier views.

The limit is 131,072 distinct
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

Each cell keeps a separate witness of positive occupied volume. S09b may borrow
an exposure from an adjacent discarded cell. That exposure alone cannot establish
a hit in the occupied cell. A unique owner uses its ordinal plus one. For a mixture,
[local connectivity](../@engine/src/voxel-grid/fn/ConnectedVolumePoints.cpp)
requires a chain of positive shared face areas clipped to this cell. A high bit
selects a list of the connected ordinals, in ascending order. Zero indicates no
proof. A list never adds another material to the cell.

## Page admission

[Admission](../@engine/src/terrain-stream/fn/AddSurface.cpp) prices each 2 × 2 × 2
group of tiles using the [shared layout](../@engine/src/terrain-surface/fn/SurfacePage.hpp).
A single exposure with identical ownership needs one slot. Otherwise reserve one per
exposed cell. Each slot needs nine floats. Each exceptional list adds its count and
one float per point. A page of up to 1,024 channels uses one 256-texel RGBA32F row.
Larger pages use whole 512-texel rows, at most 2,048. Through 2,048 slots one word
per face holds three 6-bit coordinates, a 3-bit direction and an 11-bit slot.
A 2,049th slot reprices **every** face on the page at 16 bytes. The entire change,
including any displaced neighbours, must fit before the worker commits it.

Each sweep considers at most 16,384 distinct tiles, including empty results.
One admitted set has 96 MiB of tile objects and vector capacities, 48 MiB of
instances and 68 MiB for instances plus atlases before native overlap removal.
An exhausted bound sets `budgetExceeded` and preserves exterior coverage.
The temporary worker map holds at most one node per tile, with at most one
additional record per affected page during eviction. A publication copies only
handles and totals, then orders handles by their global addresses. When accounting
for concurrent sets, count shared geometry once, along with each distinct wrapper.
These limits exclude native windows, frame attachments and allocator overhead.
The [renderer](voxel-render.md) owns device lifetime and the full residency check.

## CPU verification

From the repository root, `mise run test-engine` runs the deterministic controls.
Then `.out/engine/derivean-engine-tests --measure-terrain-detail` runs the longer
[seeded series](../@engine/test/terrain-detail/MeasureTerrainDetail.cpp).
These checks exercise CPU geometry and projected coordinates. [Stream](voxel-stream.md)
and [renderer](voxel-render.md) measurements cover publication and actual pixels.

- The boundary checks include a 3 m cube with a 1 m cavity, partial contact, an
  overhang, stacked and detached bodies, and a one-spacing gap. A 3.125 cm sheet
  retains all 12 exterior triangles while the native majority projection is empty.
- Compare 24 isolated planes at three origins (including −6,371,000 and +6,371,000 m)
  in both directions and four complex shapes against S09b. Every one of 42,401 face
  bits and the corresponding S04 owners matched. Mixed exposure weights matched too.
- A piecewise linear ridge and two detached bodies move 256 m per committed sample
  for six samples then return. Thirteen snapshots, pause and disappearance are checked
  against S01 rays from a fixed camera and during an orbit with 1×, 2× and 1× zoom.
  The expected signed screen displacement at 1440 × 900 is ±256 f / 8000 pixels
  per moving sample. No wall-clock speed is inferred from this control.
- At 448 m, 3456 × 2168 and 2× zoom, partitioning an aligned 256 × 256 × 0.125 m slab
  into 256 strips formerly changed 8,712 requests to zero. Counting distinct addresses
  gives the identical 8,712 addresses and priority order. At 1× both select zero. A
  40,000 × 40,000 viewport exercises actual overflow and retains a 2,000 m centre hit.

The seeded run uses Apple M3 Max, macOS 27.0.1 arm64, release, seed 42, refinement 1,
revision 1 and step 0/8. Choose point 565 at the centroid of the first exposed triangle
in address order. Look along the face with the camera right axis along its first edge,
eye (−4741199.832061915, −1776065.441685917, −3608619.276149482) m 1.5 m above
the face. The default field of view is 62° vertically. The 2× control halves the tangent
of its half angle. The entry control calls `beginFlight` on the radial view of that site.

At 2880 × 1800 a 12.5 cm transverse edge at image centre reaches 1 px at 187.23 m
of forward depth. At 3456 × 2168 the depth is 225.51 m. The conservative corner
bounds at 1× are 283.04 and 340.40 m respectively, before native displacement padding.
At 2× they become 430.44 and 518.11 m. The actual three world axes can retire earlier.

At 8,192 m directly above the face, looking down at 1440 × 900, nine rays across a
visible 8 × 8 km square agreed with S01 to within 9.83 × 10⁻¹¹ m. The local planar
patch covers the square. A horizontal view from the same eye put the centre-column
horizon at row 453.505293047 in both queries, within two 32-step bisection intervals
(4.20 × 10⁻⁷ px). Half a pixel below it the S01 crossing was 1,531,795.232 m away.
This horizon belongs to the actual faceted seed. It depends on the selected world grid.

The approach crosses 22 heights from 1.5 to 8,192 m at pitches 0, −0.55 and −π/2,
with two magnifications and four drawables. None of the 528 views exceeded selection
or page limits. In the window 26/132 views exceeded 4,096 requested tiles. On the
fullscreen drawable 37/132 did. At 448 m looking down in fullscreen, selection
requested zero tiles at 1× and 6,207 at 2×. The 1× peak was 11,528 at 224 m.

| Horizontal at 1.5 m | Window 2880 × 1800 | Fullscreen 3456 × 2168 |
| --- | ---: | ---: |
| Frustum corner bound only, tile count | 9,136 | 13,079 |
| Per-axis bound with a common minimum depth | 4,989 | 7,057 |
| After the corner test, requested and admitted | 4,774 | 6,792 |
| Native faces before the corner test | 4,661,543 | 6,583,674 |
| Native faces after | 4,466,185 | 6,340,561 |
| Display tile bytes after | 32,978,972 | 46,835,004 |
| Face and atlas bytes before native overlap removal | 22,493,220 | 31,862,596 |

The [admission control](../@engine/test/terrain-detail/CheckSurfaceAdmission.cpp)
visits rightward offsets 0, 0.03125, 0.0625 and 0.125 m and returns twice.
The following CPU counts are visible pixel centres on previously omitted tiles
at each return. They use actual S09b masks and the selected exterior. Colour,
GPU time and driver allocations require separate measurements.

| View | Height | Pitch | Zoom | Tiles admitted / requested | Visible pixels |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2880 × 1800 inclined control | 145 m along ray | π/4 | 1× | 6,745 / 6,745 | 2,359 |
| 3456 × 2168 inclined control | 145 m along ray | π/4 | 1× | 6,745 / 6,745 | 3,382 |
| 3456 × 2168 | 216 m | −1.4 | 1× | 12,692 / 12,692 | 12 |
| 3456 × 2168 | 56 m | −0.4 | 2× | 12,718 / 12,718 | 144 |
| 3456 × 2234 | 224 m | −1.4 | 1× | 12,728 / 12,728 | 878 |
| 3456 × 2234 | 56 m | −0.4 | 2× | 13,107 / 13,107 | 150 |

On the four seeded paths the old common-depth test and 512-wide atlas left
3,033 requests outside admission. Of those, 2,799 now fit and 234 are subpixel.
An independent endpoint projection checked all 2,601 tiles retired by the new
bound. For each of the 3 × 33² axial grid lines, the numerator stays constant,
so the nearest edge has the smallest product of endpoint depths. The largest
projected length was 0.999909268 px. The 216 m witness touches the left edge
of the viewport and has a 1.379730 px edge. At 56 m in fullscreen the first
omission measured 0.995699 px. The following tile measured 1.033622 px and
is the control. Peak admitted storage over the six returns was 90,213,052 B
for tiles and 61,228,516 B for pages.

In the initial CPU pass, preparing the 80 exterior triangles in 32 regions took
0.722 ms cold and 0.00013 ms for an identical source, retaining 15,552 bytes.
For the tile at (−37929600, −14208544, −28868960), the complete S09b geometry
took 7.2481 ms and 3,031,200 bytes. The single-plane display path produced 2,065
faces in 0.0157 ms and 12,576 bytes. The 8 km square movement control has 64
detached 960 × 960 × 10 m blocks at 1 km pitch. Moving 0, 1 or 64 blocks by 100 m
gave cold times of 0.8020, 0.8217 and 0.8070 ms and incremental times of 0.0103,
0.0313 and 0.7981 ms. The retained coverage was 117,440 bytes, with 64, 63 and
zero reused regions respectively. These are medians of 11 calls before the
addition of the two sparse list vectors.
