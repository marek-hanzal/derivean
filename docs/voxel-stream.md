# Streaming local voxel regions

[RegionStream](../@engine/src/voxel-stream/service/RegionStream.hpp) owns one background worker. The desktop asks for a region window in priority order, supplies the current selection number, and reads immutable frames. [The camera bounds](voxel-view.md) determine the window. `regionsCovering` intersects those half-open planet bounds with the two metre regions and prioritizes region centres by distance to the focus, then by coordinate. Each region contains 16 native voxels along every axis. Regions use the same anchored axes as the [voxel grid](voxel-grid.md), including floor division west of the origin. A rotated view with up to four metres along each view axis touches at most five regions along any planet axis, allowing up to 125 regions per request.

## Publication

`sourceFrom` retains a single committed planet snapshot by aliasing its material column. Every frame carries its immutable S01 matter, matching S04 material column, run identity, matter revision, and exact S03 clock including mode and elapsed seconds. A separate selection number identifies the local inspection. Test targets can provide the same source contract and substitute the geometry and collision builders to control when work finishes.

A pending frame can report completed region counts and preparation timings. Consume a frame for rendering, picking and collision only once it carries its collision snapshot. The collision worker builds that snapshot from the same region geometry handles the frame publishes. A region whose build succeeded can hold known empty space. A failed geometry or collision build carries an error. When a previous complete image is retained during loading, its camera-dependent reading and exact sample still come from that complete image.

## Changes and reuse

An unchanged source, selection and set of coordinates retain the current request, including while orbiting within the window. If the same selection moves to a different window, an in-flight geometry build can continue when its coordinate is still requested. The collision build covers the whole window and is replaced when the window changes. Reject superseded results at the publication boundary even when their computation has already completed. Deactivation drops the request and its outstanding work. Reset also releases reusable geometry for that source.

The cache keeps up to 157 region products from one immutable source, with least recently used products evicted first. A return to a cached site reuses its geometry and rebuilds the combined collision snapshot for the new window. Every geometry build reads its one-voxel halo directly from the retained matter. The availability and order of neighbouring jobs cannot change its seam. A new source invalidates the region cache, so both sides of any affected edge are built again before a complete frame can describe the new revision. Cache and request limits count stream-owned working data. A caller retaining an immutable frame also retains that frame's products.

The worker measures geometry and collision build time with a monotonic wall clock. `firstReadyMilliseconds` records the first completed region in the current request. `completeMilliseconds` records a ready region window and its collision snapshot. `geometryMilliseconds` counts newly accepted grid builds and `reusedRegionCount` counts cache hits. GPU upload, visible image latency, frame times and process memory are measured separately in the [live checks](voxel-checks.md).

## Perspective flight

[TerrainStream](../@engine/src/terrain-stream/service/TerrainStream.hpp) accepts a captured planet snapshot and matching `FlightView`, including new commits at a stationary eye. Repeating the pair does no work. One worker builds the admitted exterior and one replaceable slot keeps the latest request. Before visibility selection the worker can take a newer view of that same snapshot. A newer physical source waits for the admitted exterior so continuous commits cannot starve the display. Restoration stops obsolete work, clears retained products and rejects late results and requests from the older run.

The [camera](voxel-view.md) supplies the live eye, basis and drawable viewport even while the first terrain is pending. `TerrainFrame::view` describes which geometry was prepared. Until the latest request completes, the live camera can see past that coverage. The displayed geometry, material, thermal signal and lighting always use one committed snapshot. A late appearance cannot move the eye or restore a previous viewport.

The worker retargets the [native window](voxel-collision.md) and publishes its requested region set under the same lock. The region stream accepts a completed collision snapshot only for that source and set, independent of priority order. Outside completed coverage, collision and native selection are unavailable. A display tile cannot establish clear space. Native scheduling projects the latest eye displacement one two-metre region along its dominant world axis. Visible regions closest to that target come first. After collision publication the worker prepares up to 32 adjoining regions in the travel direction. Reversing direction cancels obsolete speculation without invalidating the visible window.

On macOS, requested terrain, the corresponding collision window and flight appearance use [utility priority](credits.md#terrain-scheduling). Only speculative regions run at background priority. The native worker changes class outside its publication lock and restores utility priority before preparing the next requested region or collision snapshot. Windows retains the existing below-normal scheduling for both classes. Scheduling can change presentation latency. It cannot change which snapshot supplies a frame.

Surface selection supplies four-metre tiles in increasing distance order. The worker admits tiles in that order, reusing a proven match or building one tile at a time. It publishes the exterior before the first missing tile. It hands over immutable batches approximately every 16 ms, at completion or when yielding to a newer request. This interval controls batching only. It guarantees no particular latency. The visible exterior stays resident beneath the [render pages](voxel-render.md). Appearance preparation runs one job at a time.

A tile can share its handle directly within one source. Across revisions in one run, compare the closed one-voxel halo against S01 candidates at **both** endpoints. Every overlapping extent must keep its point ordinal and corners. A departure, arrival or reordered binding invalidates the geometric product. With proof of equality, each new tile wrapper binds its own source and shares the immutable mask, exposure weights and connected volume lists. Exposure ordinals must still name matching S01 extents and index the new S04 column. A shared mask alone proves nothing about the temperature or material. Empty tile results participate in the same validation.

```text
published frame n     → set n     → tile n     → source n     → S01 and S04 at n
                                         ↘
                                           SurfaceGeometry (cells, exposures and connected volumes)
                                         ↗
published frame n + 1 → set n + 1 → tile n + 1 → source n + 1 → S01 and S04 at n + 1
```

The geometry owns no snapshot. Dropping the last handle to the old wrapper can release its source while the new frame still uses the shared geometry. For a failed appearance build, the worker can retry the same input once. Until success the publication reports failure, retaining the previous complete terrain if available. A subsequent confirmed request may recover.

### Storage and measurements

- The native cache limits both region count and geometry capacity to 157 entries and 128 MiB. Visible products take precedence over speculative entries. The published window shares cache products.
- One admitted exterior has a 128 MiB storage limit. The [page admission contract](terrain-detail.md#page-admission) defines how the worker limits a display set and charges faces, atlas rows and connected volume lists. A farther cache hit cannot take the budget of a nearer missing tile. `flightSurface->budgetExceeded` indicates that selection or admission was limited. A settled frame can still rely on coarse coverage.
- Account separately for the preceding and building sets, the published set, the appearance job, the desktop image and any still-presented image. Each set charges the full tile cost for admission. When measuring simultaneously retained publications, count each wrapper once by address and each distinct geometry once at `storageBytes - sizeof(SurfaceTile)`. For six disjoint retained tile sets, the upper estimate is six times the per-set tile storage limit. This estimate excludes pending tile construction, exterior and native products, S01/S04 inputs, Jolt, renderer allocations, containers and allocator overhead. The stream builds one tile and the native worker one region or collision snapshot at a time. Limits on accepted products apply after each builder returns. Measure process peak memory independently.
- For a publication trace use seed 42, refinement 1 and 10 s steps. At 0 s, place a horizontal eye 1.5 m above the first exterior triangle centre. Move along its first edge at offsets 0, 0.125, 4, 8, 4 and 0 m, repeat, then observe the 10 s commit without moving. Poll every millisecond for the first current image and settled detail. Measure device transfers separately.
