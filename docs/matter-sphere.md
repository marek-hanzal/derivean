# Matter in a sphere

[`readMatterSphere`](../@world/src/matter-sphere/fn/ReadMatterSphere.hpp) reads one committed [matter view](matter.md#spatial-index). The center is a finite planet-frame XYZ position in metres. The radius is finite and strictly positive in metres. Each exact axis endpoint must lie in the finite binary64 coordinate range. The inventory covers all the represented matter, so a valid query outside the index coverage can return an empty result.

The index searches a closed axis-aligned enclosure of the ball. For each upper coordinate it takes the next binary64 value toward positive infinity after adding the radius. It uses the reflected axis for the lower coordinate. At the finite limit an exact sum distinguishes an enclosure ending at that limit from an out-of-range query. This follows the rounding semantics of [IEEE 754](credits.md#geometry-and-numerical-methods), §4.3. The closed index search includes the last interior cell of a tetrahedron whose upper bound touches the query. A candidate's actual corner bounds must overlap the enclosure. Both result vectors are unique and ordered by point index in the supplied view.

The exact test compares the minimum squared distance to the closed tetrahedron with the squared radius. If the center belongs to the tetrahedron the distance is zero. The [filtered point predicate](matter.md#precision-and-reproducibility) can establish this directly. Otherwise the closest point lies on a face, an edge or a vertex. An interior face projection is tested on the exterior side of the face and must fall inside its triangle. An interior edge projection must fall strictly between its endpoints. This uses the feature decomposition of the squared-distance minimum in [Eberly](credits.md#geometry-and-numerical-methods), §§1–2. The implementation converts the stored binary64 values into center-relative integers on a common power-of-two scale. It compares distances by cross multiplication and keeps the sign of the comparison without an epsilon or a rounded distance. For a strict inequality, a neighbourhood of a tetrahedron interior point lies inside the ball and has positive volume. Equality is a touch of zero volume. Precision applies to the stored geometry, whose physical resolution comes from the source.

Candidates describe the search enclosure. Hits describe support in the ball. A hit includes the point index and whether the support has positive volume. For common area, orientation and one-sided traces, use [the contact read](../@world/src/matter-contact/fn/ReadMatterContacts.hpp) on the same view. Volume and material averages require integration over their support. A hit count carries no such measure.

## Focused measurements

On macOS arm64 (Apple M3 Max, release at `e494129d`), two processes per variant took medians over seven batches of 128 queries each, including result allocation. The interior, face and vacuum probes use one right tetrahedron of axis length 4,000 m at `(-2496000, 1872000, 2340000)` m with a 2,000 m index cell. Their local centers are `(1000, 1000, 1000)`, `(1000, 1000, -0.5)` and `(1000, 1000, -4)` m, all at radius 0.5 m. The two-bank probe uses [the control](../@engine/test/spatial-interaction/SphereChecks.cpp) with a 15.625 mm opening, the center at `(0.0625, 0.037109375, 0.0546875)` m relative to the same origin and radius 0.03125 m.

| Probe | Candidates / hits | Exact feature path (µs) | With the point predicate (µs) |
| --- | ---: | ---: | ---: |
| Interior | 1 / 1 | 1.95–1.96 | 0.109–0.113 |
| Face tangent | 1 / 1 | 4.46–4.47 | 4.46–4.48 |
| Vacuum | 0 / 0 | 0.036–0.038 | 0.037 |
| Open banks | 12 / 9 | 31.87 | 31.20–31.93 |

The two-bank test measured 872 bytes of index storage for the opening and 1,256 bytes with both faces touching. Its one index construction per fixture took 8.33 and 10.83 µs respectively. The 31.25 mm sphere reached both banks in both geometries. The shared area was exactly zero across the opening and 0.0125000000116 m² at the touching faces, with the latter measured on the stored plane. These measurements cover the stated fixtures.
