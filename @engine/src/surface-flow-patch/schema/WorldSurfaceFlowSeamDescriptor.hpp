#pragma once

#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Cardinal border side of a canonical world surface-flow tile in its local cube-face lattice coordinates.
enum class TileBorderSide : std::uint8_t {
    West = 0U,
    East = 1U,
    North = 2U,
    South = 3U,
};

// Complete geometric and orientation mapping for one shared border seam between two neighboring canonical tiles,
// covering both same-face seams and rotated cross-cube-face seams across all twelve cube edges.
struct WorldSurfaceFlowSeamDescriptor {
    WorldSurfaceFlowSeamKey seamKey{};
    TileBorderSide firstTileBorderSide = TileBorderSide::East;
    TileBorderSide secondTileBorderSide = TileBorderSide::West;
    bool reverseSecondTileSlotOrder = false;
    bool crossesCubeFaceBoundary = false;
    glm::dvec3 firstToSecondNormalAxis{0.0, 0.0, 0.0};
};

} // namespace derivean::engine::surfaceFlowPatch
