#pragma once

#include "gpu/type/CompactPlanetCellSnapshot.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include <cstdint>
#include <unordered_map>

namespace derivean::engine::gpu {

// Collects an exact local spherical Delaunay triangulation patch covering Domain 3's +-16.384 km footprint
// around `surfaceAnchor` for spatially resolved surface initialization, GPU travel shifts, and replay (#107).
SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor
) noexcept;

// Collects the local Delaunay patch while deduplicating its ~35 unique planetary vertex values into
// `outVertexSnapshots` keyed by `(planetSnapshotEpoch, cellIndex)` so shift histories stay compact (#107).
SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatchAndCaptureVertices(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::uint64_t planetSnapshotEpoch,
    std::unordered_map<std::uint64_t, CompactPlanetCellSnapshot>& outVertexSnapshots
);

// Reconstructs a bit-identical SurfacePlanetSpatialPatch from immutable `planetGrid` geometry and
// previously captured epoch-keyed planetary vertex snapshots during evicted-region replay (#107).
SurfacePlanetSpatialPatch reconstructSurfacePlanetSpatialPatchFromSnapshots(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::uint64_t planetSnapshotEpoch,
    const std::unordered_map<std::uint64_t, CompactPlanetCellSnapshot>& vertexSnapshots
) noexcept;

} // namespace derivean::engine::gpu
