#pragma once

#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/StaticSurfaceChunkSlice.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {

// Flat arena cache of static per-chunk regional surface geometry so camera rotation and panning only mesh
// newly visible chunks instead of rebuilding the entire visible chunk set every frame.
struct StaticSurfaceChunkCache {
    RegionalSurfaceGeometry arena;
    std::vector<StaticSurfaceChunkSlice> slices;
    std::unordered_map<std::uint64_t, std::uint32_t> sliceIndexByKey;
    std::vector<glm::vec4> missingChunksScratch;
    std::vector<StaticSurfaceChunkSlice> missingSlicesScratch;
    std::vector<std::uint32_t> resolvedSliceIndicesScratch;
    std::uint64_t cachedBaseRevision = 0U;
    glm::dvec3 cachedExplorerUp{};
    glm::dvec3 cachedExplorerEast{};
    double cachedRadiusMeters = 0.0;
    bool cachedHasRelief = false;
};

} // namespace derivean::render::world
