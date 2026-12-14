# Native voxel geometry

## Coordinates and ownership

The projection uses signed 64-bit XYZ indices anchored at the planet origin. Index `i` owns the interval `[i/8, (i+1)/8)` metres on its axis. A coordinate converts with `floor(8 × coordinate)`, so −0.01 m belongs to index −1 and −0.125 m is the included lower edge of the same voxel. A `VoxelBox` includes its lower index and excludes its upper index on each axis. A rebased camera or collider transforms these positions after the grid lookup. Its local origin has no effect on voxel identity.

The [geometry builder](../@engine/src/voxel-grid/fn/VoxelGrid.hpp) uses one immutable [S01 matter snapshot](matter.md). With no snapshot, construction returns an error. A committed empty inventory yields a valid output with known empty cells. Each box axis has a positive extent of at most 32 voxels. Streaming regions are 16³ voxels, or 2 m per side. The supported index range leaves one voxel of margin within ±2⁵³ so binary64 can represent every corner used in the query, including the halo.

The output keeps the source snapshot, the requested box, and an X-fast lookup that covers every cell in the box. The occupied records retain their positive material volume intersections, including interior voxels and minority material. Point indices refer to the retained snapshot. A zero lookup entry is empty in the projection. Space outside the box has no coverage from this output. A physical volume query can still read matter that the projection omits.

## Occupancy and faces

Fill a native cube when the sum of its material intersections reaches half of the 0.001953125 m³ cube. The source volumes have disjoint interiors. Add the contributions in point-index order with the same compensated sum as the physical volume reader. At computed half coverage, fill the cube. Treat values up to 32 binary64 epsilons of the cube volume (about 1.39 × 10⁻¹⁷ m³) below half as ties. This guard covers ordinary clipping roundoff for the symmetric control; it is a numerical choice in the projection. The original volumes retain their computed values.

A face is visible when its face-neighbour is unoccupied by the same rule. Prepare the requested box plus one voxel of halo from the same snapshot. Classify the requested box first and query halo occupancy only across an occupied voxel’s outward-facing box boundary. Either region can compute its faces first. The shared face between occupied voxels stays internal. The same rule applies at every signed height, including undersides and disconnected layers. Volumes used for both classifications are clipped with a lower corner anchored to each queried cube. Prepared regions select candidates and classify box corners before clipping.

For each visible voxel, group the true exterior area inside its physical cube by source point. Include aligned exterior triangles on the material side of the cube boundary. If the cube contains no exterior area, consider the neighbours across its exposed directions. A neighbour contributes only exterior matter reachable from the source cube through positive-area contacts inside the two cubes. This covers a digital step that falls inside material where the physical boundary extends into a discarded partial cell. An exterior patch can therefore inform more than one voxel's appearance. These per-voxel areas are weights for texture selection. Physical surface totals come from world geometry queries. All areas and voxel faces are independent of camera, draw order and collision support.

## Geometric error

For any point on a displayed face, the two cubes sharing that face contain a point inside matter and a point in unoccupied space. The segment between them stays inside the two cubes and meets the physical boundary. Both ends are within one cube diagonal of the displayed point, so its Euclidean distance to some physical boundary is at most √3 × 0.125 m ≈ 0.217 m. This is a one-way bound for retained faces. Thin features below majority coverage can disappear, and disjoint subvoxel details can merge.

For the control whose solid is below `z = x`, each voxel cut diagonally by the plane has half its volume inside and is filled. The top of column `i` is at `(i+1)/8 m`. At the specified centres `(2i+1)/16 m`, the true height and geometric top differ by +0.0625 m along Z in every column. This is the expected discretization error before comparing the renderer and collider. Those two consumers use the same integer geometry.

## CPU measurements

A release xmake test on macOS arm64 (Apple M3 Max) used the same committed matter in five 16³ regions. The following times are medians of 41 paired builds with alternating build order. The baseline eagerly classifies the entire halo at local integration commit `51426474`. Each pair produced identical occupancy, face masks, source volume contributions and exposed areas.

| Control region | Occupied voxels | Displayed faces | Retained geometry, bytes | Eager halo, ms | Queried as needed, ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Committed empty inventory | 0 | 0 | 16,544 | 0.040 | 0.028 |
| Unit prism below `z = x` | 288 | 328 | 64,672 | 0.609 | 0.587 |
| Two S01 cubes with an inclined layer | 1,024 | 640 | 176,288 | 10.450 | 10.348 |
| 1,024 m prism at planetary distance | 2,176 | 512 | 381,088 | 0.941 | 0.881 |
| 64 separated cubes, 384 tetrahedra | 448 | 1,920 | 114,848 | 24.831 | 23.650 |

The unit shapes occupy the 2 m region at the origin. Scale the unit prism by 1,024 and translate X and Z by 6,371,000 m for the coarse case. Its region starts at (6,371,128, 8, 6,371,128) m. For the dense case, use a 4 × 4 × 4 array of 0.25 m cubes, with 0.5 m pitch and a first lower corner at (0.0625, 0.0625, 0.0625) m. Six tetrahedra tile each cube. Retained bytes include object size and vector capacities. The dense benchmark process had peak resident memory of about 5.1 MiB, including its world data, transient queries and runtime. In a separate baseline timing, world preparation took 13.37 ms, occupancy 11.67 ms and face and exposure evaluation 1.31 ms per dense region. For the inclined layer these phases took 0.95, 10.00 and 0.51 ms. The workloads cover CPU projection only.

In the slope control, 24 independent S01 intersections across three origins differed from the analytic half volume by at most 2.17 × 10⁻¹⁹ m³. The projected column heights matched the +0.0625 m expectation across a split box and at planetary coordinates. For the connected-exposure control, a 0.01 m cap A covers a retained A voxel, and a detached 0.125 × 0.125 × 0.03125 m block B shares the discarded neighbour beyond a gap. The broad fallback counted 0.015625 m² of A and 0.046875 m² of B. Contact-restricted exposure gives the same A area and zero B area. A cap built from a different set of tetrahedra from the retained volume still contributes.

Two single-tetrahedron seam controls place voxel `(16, 4, 4)` immediately on opposite sides of the occupancy threshold. The analytic cut is the mean plane height over the voxel footprint minus its lower height, multiplied by the footprint area. The occupied fixture is 8.67 × 10⁻²⁰ m³ above the cutoff and the empty fixture is 1.13 × 10⁻¹⁸ m³ below it. Before anchoring the cut to the voxel, building as left and right regions produced an internal wall in the first case and a missing wall in the second. Both now agree with the combined box and the analytic classification.

On the same production inventory (seed 42, refinement 1, step 5 of 16, revision 6), the successive CPU build medians were 18.62 → 20.43 ms for the 27-region unlit view and 31.14 → 41.95 ms for the 12-region north-pole view. These nine paired trials compare the region-relative clipper after the exact orientation fix with the query-relative clipper using cached exact planes. Both preserved the voxel and face masks and exposure contributions at these sites. Before caching each plane, the query-relative clipper took 70.49 ms at the pole. In 41 paired trials on the earlier synthetic controls, the inclined layer took 14.97 → 16.27 ms and the dense 64-cube control 22.12 → 23.05 ms.
