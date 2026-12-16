#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <array>
#include <variant>

namespace derivean::engine::surfaceExplorer {

// Keep uniform tiles as columns until we know whether the whole patch is flat.
using SurfaceCollisionTile = std::variant<SurfaceVoxelColumn, JPH::RefConst<JPH::Shape>>;

[[nodiscard]] constexpr int computeSurfaceCollisionPatchReach(int chunkEdgeMeters) noexcept {
    int candidate = 1;
    while (static_cast<double>(candidate * chunkEdgeMeters) < surfaceCollisionTileMarginMeters) {
        ++candidate;
    }
    return candidate;
}

struct SurfaceCollisionPatch {
    static constexpr int reach = computeSurfaceCollisionPatchReach(smallestSurfaceChunkMeters);
    static_assert(reach >= 1);
    static_assert(static_cast<double>(reach* smallestSurfaceChunkMeters) >= surfaceCollisionTileMarginMeters);
    static_assert(computeSurfaceCollisionPatchReach(computeSmallestSurfaceChunkMeters(4)) == 1);
    static_assert(computeSurfaceCollisionPatchReach(computeSmallestSurfaceChunkMeters(8)) == 1);
    static constexpr int width = 2 * reach + 1;
    std::array<std::array<SurfaceCollisionTile, width>, width> tiles;
};

} // namespace derivean::engine::surfaceExplorer
