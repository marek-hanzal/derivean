#pragma once

#include "gpu/type/GpuSurfacePlanetDelaunayTriangle.hpp"
#include <array>
#include <cstdint>

namespace derivean::engine::gpu {

inline constexpr std::uint32_t kMaxSurfacePlanetPatchTriangles = 48U;

// Exact local Delaunay triangulation patch covering Domain 3's +-16.384 km footprint (plus shift margin)
// around a SurfaceAnchor so surface initialization, GPU travel shifts, and LRU-evicted replays evaluate
// the same continuous Delaunay planetary fields for bedrock, depth, enthalpy and momentum (#107, #233).
struct SurfacePlanetSpatialPatch {
    double planetRadiusMeters = 6371000.0;
    double referenceFluidDepthMeters = 2000.0;
    std::uint32_t triangleCount = 0U;
    std::array<GpuSurfacePlanetDelaunayTriangle, kMaxSurfacePlanetPatchTriangles> triangles{};
    bool hasSpatialSamples = false;
};

} // namespace derivean::engine::gpu
