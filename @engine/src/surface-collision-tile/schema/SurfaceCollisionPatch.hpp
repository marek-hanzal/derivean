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

struct SurfaceCollisionPatch {
    static constexpr int reach = static_cast<int>(surfaceCollisionTileMarginMeters / smallestSurfaceChunkMeters);
    static_assert(reach * smallestSurfaceChunkMeters == surfaceCollisionTileMarginMeters);
    static constexpr int width = 2 * reach + 1;
    std::array<std::array<SurfaceCollisionTile, width>, width> tiles;
};

} // namespace derivean::engine::surfaceExplorer
