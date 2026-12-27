#pragma once

#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <cstddef>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

// Per-frame CPU surface chunk partitioning scratch buffers and remesh telemetry owned by PlanetSurfaceRenderer.
struct PlanetSurfaceGeometryState {
    std::vector<glm::vec4> visibleChunks;
    std::vector<glm::vec4> staticChunks;
    std::vector<glm::vec4> dynamicCandidates;
    std::vector<glm::vec4> staticFallbackChunks;
    std::vector<glm::vec4> volumetricCandidateChunks;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedStaticEntries;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedDynamicStaticOpaqueEntries;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedDynamicEntries;
    std::size_t lastRemeshedStaticChunkCount = 0U;
    std::size_t lastRemeshedDynamicChunkCount = 0U;
    double lastRemeshMilliseconds = 0.0;
};

} // namespace derivean::render::world
