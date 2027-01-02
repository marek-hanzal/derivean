#pragma once

#include "surface-collision-tile/schema/SurfaceCollisionPatch.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <expected>
#include <glm/vec2.hpp>
#include <string>

namespace derivean::simulation::crustalImpacts {
struct RegionalImpactCraterSet;
}

namespace derivean::engine::surfaceExplorer {

struct SingleDelaunayTriangleRegion;
struct SurfaceExplorer;
struct SurfaceRelief;

[[nodiscard]] SurfaceCollisionTile readSurfaceCollisionTile(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 minimumCell,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters = nullptr,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle = nullptr);

// Rebuilds every tile flagged true in rebuildMask using a single deduplicated continuous corner-vertex grid across
// the dirty patch sub-box and indexed Jolt mesh shapes so multi-tile refreshes share exact boundary corner heights.
void rebuildSurfaceCollisionPatchTiles(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 firstTileCoordinates,
    const std::array<std::array<bool, SurfaceCollisionPatch::width>, SurfaceCollisionPatch::width>& rebuildMask,
    SurfaceCollisionPatch& patchInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters = nullptr,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle = nullptr);
[[nodiscard]] std::expected<JPH::RefConst<JPH::Shape>, std::string> tryBuildSurfaceCollisionPatch(
    const SurfaceCollisionPatch& patch, JPH::TempAllocator& allocator);
[[nodiscard]] std::expected<JPH::RefConst<JPH::Shape>, std::string> tryBuildSurfaceCollisionTile(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 minimumCell);
[[nodiscard]] JPH::RefConst<JPH::Shape> buildSurfaceCollisionPatch(const SurfaceCollisionPatch& patch,
                                                                   JPH::TempAllocator& allocator);
[[nodiscard]] JPH::RefConst<JPH::Shape> buildSurfaceCollisionTile(const SurfaceExplorer& explorer,
                                                                  const SurfaceRelief* relief, double radiusMeters,
                                                                  glm::ivec2 minimumCell);

} // namespace derivean::engine::surfaceExplorer
