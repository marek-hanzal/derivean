#pragma once

#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/fn/BuildSurfaceClutterArchetypeAtlas.hpp"
#include "surface-clutter/service/SurfaceClutterTileCache.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Collision/Shape/BoxShape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

// Builds a static compound Jolt BoxShape hierarchy covering the 3x3 neighborhood of 32 m macro clutter tiles around
// centerTile for boulders with uniformScaleMeters >= surfaceClutterCollisionMinimumRadiusMeters (0.80 m).
[[nodiscard]] inline JPH::RefConst<JPH::Shape> buildSurfaceClutterCollisionShape(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 centerTile,
    surfaceClutter::SurfaceClutterTileCache& cache, JPH::TempAllocator& allocator) {
    using namespace surfaceClutter;
    if (relief == nullptr || !relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells) ||
        !relief->planetaryCells->processFields.valid || !(radiusMeters > 0.0)) {
        return nullptr;
    }

    const PlanetarySurfaceRelief& planetary = *relief->planetaryCells;
    const SurfaceClutterArchetypeAtlas& archetypeAtlas = acquireSharedSurfaceClutterArchetypeAtlas();
    constexpr double macroTileSizeMeters = surfaceClutterTileSizesMeters[surfaceClutterMacroBoulderTier];
    constexpr int neighborhoodReach = surfaceClutterCollisionNeighborhoodReachTiles;
    const glm::dvec2 compoundOriginMeters = glm::dvec2(centerTile) * macroTileSizeMeters;

    JPH::StaticCompoundShapeSettings compoundSettings;
    std::uint32_t addedBoulderCount = 0U;

    for (int offsetZ = -neighborhoodReach; offsetZ <= neighborhoodReach; ++offsetZ) {
        for (int offsetX = -neighborhoodReach; offsetX <= neighborhoodReach; ++offsetX) {
            const SurfaceClutterTileKey tileKey{
                .tileIndexX = static_cast<std::int64_t>(centerTile.x + offsetX),
                .tileIndexZ = static_cast<std::int64_t>(centerTile.y + offsetZ),
                .tier = surfaceClutterMacroBoulderTier,
            };
            const auto tileData = cache.acquireTileSynchronously(explorer, planetary, radiusMeters, tileKey);
            if (tileData == nullptr || tileData->empty()) {
                continue;
            }
            for (const SurfaceClutterInstance& instance : tileData->instances) {
                if (static_cast<double>(instance.uniformScaleMeters) < surfaceClutterCollisionMinimumRadiusMeters ||
                    instance.archetypeIndex >= surfaceClutterArchetypeCount) {
                    continue;
                }
                const SurfaceClutterArchetypeLevelSlice& slice = archetypeAtlas.slices[instance.archetypeIndex][0U];
                const glm::vec3 halfExtents =
                    glm::max(0.85f * slice.localHalfExtentsUnit * instance.uniformScaleMeters, glm::vec3{0.10f});
                const auto boxResult =
                    JPH::BoxShapeSettings({halfExtents.x, halfExtents.y, halfExtents.z}, 0.02f).Create();
                if (boxResult.HasError()) {
                    throw std::runtime_error(boxResult.GetError().c_str());
                }
                const glm::quat unitOrientation = glm::normalize(instance.orientationChart);
                const JPH::Quat joltOrientation(unitOrientation.x, unitOrientation.y, unitOrientation.z,
                                                unitOrientation.w);
                const JPH::Vec3 relativePosition(
                    static_cast<float>(instance.chartPositionMeters.x - compoundOriginMeters.x),
                    static_cast<float>(instance.chartPositionMeters.y),
                    static_cast<float>(instance.chartPositionMeters.z - compoundOriginMeters.y));
                compoundSettings.AddShape(relativePosition, joltOrientation, boxResult.Get());
                ++addedBoulderCount;
            }
        }
    }

    if (addedBoulderCount == 0U) {
        return nullptr;
    }
    const auto compoundResult = compoundSettings.Create(allocator);
    if (compoundResult.HasError()) {
        throw std::runtime_error(compoundResult.GetError().c_str());
    }
    return compoundResult.Get();
}

} // namespace derivean::engine::surfaceExplorer
