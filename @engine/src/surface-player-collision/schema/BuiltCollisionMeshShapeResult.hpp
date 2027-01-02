#pragma once

#include "surface-player-collision/fn/ExtractSurfaceNetsCollisionMesh.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <cstdint>
#include <memory>

namespace derivean::engine::surfaceExplorer {

// Completed off-thread Surface Nets + Jolt MeshShape build tagged with generation and revision for O(1) swap.
struct BuiltCollisionMeshShapeResult {
    std::uint64_t sessionGeneration = 0U;
    std::uint64_t fieldRevision = 0U;
    std::shared_ptr<const LocalSignedDistanceCollisionField> field;
    ExtractedCollisionShapeSummary extractedShape{};
};

} // namespace derivean::engine::surfaceExplorer
