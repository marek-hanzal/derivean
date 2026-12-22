#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-collision-tile/schema/SurfaceCollisionPatch.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <array>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

namespace detail {

inline constexpr int surfaceCollisionTileWidth = static_cast<int>(cellsPerSurfaceChunkSide);
inline constexpr float surfaceCollisionCellMeters = 1.0f / static_cast<float>(surfaceCellsPerMeter);
using SurfaceCollisionTileColumns =
    std::array<std::array<SurfaceVoxelColumn, surfaceCollisionTileWidth + 2>, surfaceCollisionTileWidth + 2>;

struct DynamicCollisionOverlayOverlap {
    bool touchesLocalFlow = false;
    bool touchesLiveBolideCraters = false;
    bool touchesLiveSeismicEdits = false;
};

[[nodiscard]] DynamicCollisionOverlayOverlap detectDynamicCollisionOverlayOverlap(
    const SurfaceRelief& relief, const SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 minimumChartMeters,
    glm::dvec2 maximumChartMeters) noexcept;

[[nodiscard]] JPH::RefConst<JPH::Shape> buildMixedSurfaceCollisionTileShape(const SurfaceCollisionTileColumns& columns);

[[nodiscard]] JPH::RefConst<JPH::Shape> buildSingleSurfaceCollisionTileShape(const SurfaceCollisionTile& tile);

} // namespace detail
} // namespace derivean::engine::surfaceExplorer
