#pragma once

#include "three-band-terrain/fn/PartitionThreeBandTiles.hpp"

#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

// Per-frame unified three-band tile partitioning and handoff scratch buffers owned by PlanetSurfaceRenderer.
struct PlanetSurfaceGeometryState {
    std::vector<glm::vec4> visibleChunks;
    ThreeBandPartitionState threeBandPartitionState{};
    ThreeBandPartitionResult threeBandPartition{};
    std::vector<glm::vec4> bandACandidateChunks;
    std::vector<glm::vec4> bandBEffectiveChunks;
};

} // namespace derivean::render::world
