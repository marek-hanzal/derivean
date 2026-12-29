#pragma once

#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "three-band-terrain/fn/PartitionThreeBandTiles.hpp"

#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

// Per-frame unified three-band tile partitioning, fluid candidate, and handoff scratch buffers owned by
// PlanetSurfaceRenderer.
struct PlanetSurfaceGeometryState {
    std::vector<glm::vec4> visibleChunks;
    ThreeBandPartitionState threeBandPartitionState{};
    ThreeBandPartitionResult threeBandPartition{};
    std::vector<glm::vec4> bandACandidateChunks;
    std::vector<glm::vec4> bandBEffectiveChunks;
    std::vector<engine::surfaceExplorer::SurfaceChunk> fluidCandidateChunks;
    std::vector<glm::ivec3> bandAOpaqueFluidExcludedBounds;
    std::vector<glm::ivec3> bandBOpaqueMoltenFluidExcludedBounds;
};

} // namespace derivean::render::world
