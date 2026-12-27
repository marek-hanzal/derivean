#pragma once

#include "surface-collision-tile/fn/InternalSurfaceCollisionTileHelpers.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/fn/BuildVolumetricTerrainCollisionShape.hpp"
#include "surface-player-collision/fn/EvaluateLocalFlowCollisionInvalidation.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Jolt.h>
#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Body/BodyID.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <stdexcept>
#include <vector>

namespace derivean::engine::surfaceExplorer {

// 5x5 horizontal (8..12 m radius) x 5 vertical (8..12 m reach) 4 m LOD0 brick neighborhood around the walking player.
inline constexpr std::int32_t volumetricCollisionHorizontalReachBricks = 2;
inline constexpr std::int32_t volumetricCollisionVerticalReachBricks = 2;
inline constexpr std::size_t volumetricCollisionBrickCacheCapacity = 256U;
inline constexpr double volumetricCollisionOverlayProbeHalfExtentMeters =
    static_cast<double>((volumetricCollisionHorizontalReachBricks + 1) *
                        static_cast<std::int32_t>(surfaceVolumetricTerrain::volumetricMinimumBrickEdgeMeters));

struct VolumetricTerrainCollisionState {
    surfaceVolumetricTerrain::VolumetricTerrainBrickCache brickCache{volumetricCollisionBrickCacheCapacity};
    VolumetricBrickShapeCache brickShapeCache{};
    glm::ivec3 centerBrickCoordinates{0, 0, 0};
    surfaceVolumetricTerrain::VolumetricTerrainCacheRevision cacheRevision{};
    const PlanetarySurfaceRelief* planetaryCells = nullptr;
    std::uint64_t baseRevision = 0U;
    std::uint64_t chartReanchorEpoch = 1U;
    glm::dvec3 chartUp{};
    glm::dvec3 chartEast{};
    double chartRadiusMeters = 0.0;
    bool active = false;
    bool valid = false;
};

[[nodiscard]] inline bool hasVolumetricTerrainPlanet(const SurfaceRelief* relief) noexcept {
    return surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(relief);
}

[[nodiscard]] inline bool shouldUseVolumetricTerrainCollision(const SurfaceExplorer& explorer,
                                                              const SurfaceRelief* relief, double radiusMeters,
                                                              glm::dvec3 feetMeters) noexcept {
    if (explorer.flying || !surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(relief) ||
        !std::isfinite(radiusMeters) || !(radiusMeters > 0.0) || !std::isfinite(feetMeters.x) ||
        !std::isfinite(feetMeters.y) || !std::isfinite(feetMeters.z)) {
        return false;
    }

    const glm::dvec2 minimumChartMeters{feetMeters.x - volumetricCollisionOverlayProbeHalfExtentMeters,
                                        feetMeters.z - volumetricCollisionOverlayProbeHalfExtentMeters};
    const glm::dvec2 maximumChartMeters{feetMeters.x + volumetricCollisionOverlayProbeHalfExtentMeters,
                                        feetMeters.z + volumetricCollisionOverlayProbeHalfExtentMeters};
    const detail::DynamicCollisionOverlayOverlap overlap = detail::detectDynamicCollisionOverlayOverlap(
        *relief, explorer, radiusMeters, minimumChartMeters, maximumChartMeters);
    if (overlap.touchesLiveBolideCraters || overlap.touchesLiveSeismicEdits) {
        return false;
    }
    if (overlap.touchesLocalFlow) {
        const LocalSurfaceFlowSnapshot* activeFlow =
            (relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) ? relief->localFlow.get()
                                                                                        : nullptr;
        if (doesLocalSurfaceFlowAffectSolidCollision(explorer, relief, activeFlow, radiusMeters, feetMeters)) {
            return false;
        }
    }
    if (surfaceVolumetricTerrain::footprintTouchesConsolidatedSeaIce(explorer, *relief->planetaryCells, radiusMeters,
                                                                     minimumChartMeters, maximumChartMeters, 0.25)) {
        return false;
    }
    return true;
}

[[nodiscard]] inline glm::ivec3 computeVolumetricCollisionCenterBrick(glm::dvec3 feetMeters) noexcept {
    constexpr double brickEdgeMeters = static_cast<double>(surfaceVolumetricTerrain::volumetricMinimumBrickEdgeMeters);
    return glm::ivec3{
        static_cast<std::int32_t>(std::floor(feetMeters.x / brickEdgeMeters)),
        static_cast<std::int32_t>(std::floor(feetMeters.y / brickEdgeMeters)),
        static_cast<std::int32_t>(std::floor(feetMeters.z / brickEdgeMeters)),
    };
}

[[nodiscard]] inline std::vector<surfaceVolumetricTerrain::VolumetricTerrainBrickKey>
collectVolumetricCollisionBrickKeys(glm::ivec3 centerBrickCoordinates) {
    constexpr std::uint32_t brickEdgeUnsigned = surfaceVolumetricTerrain::volumetricMinimumBrickEdgeMeters;
    constexpr std::int32_t brickEdgeSigned = static_cast<std::int32_t>(brickEdgeUnsigned);
    constexpr std::size_t horizontalWidth = static_cast<std::size_t>(2 * volumetricCollisionHorizontalReachBricks + 1);
    constexpr std::size_t verticalWidth = static_cast<std::size_t>(2 * volumetricCollisionVerticalReachBricks + 1);

    std::vector<surfaceVolumetricTerrain::VolumetricTerrainBrickKey> brickKeys;
    brickKeys.reserve(horizontalWidth * horizontalWidth * verticalWidth);
    for (std::int32_t southOffset = -volumetricCollisionHorizontalReachBricks;
         southOffset <= volumetricCollisionHorizontalReachBricks; ++southOffset) {
        const std::int32_t originSouthMeters = (centerBrickCoordinates.z + southOffset) * brickEdgeSigned;
        for (std::int32_t eastOffset = -volumetricCollisionHorizontalReachBricks;
             eastOffset <= volumetricCollisionHorizontalReachBricks; ++eastOffset) {
            const std::int32_t originEastMeters = (centerBrickCoordinates.x + eastOffset) * brickEdgeSigned;
            for (std::int32_t elevationOffset = -volumetricCollisionVerticalReachBricks;
                 elevationOffset <= volumetricCollisionVerticalReachBricks; ++elevationOffset) {
                const std::int32_t originElevationMeters =
                    (centerBrickCoordinates.y + elevationOffset) * brickEdgeSigned;
                brickKeys.push_back(surfaceVolumetricTerrain::VolumetricTerrainBrickKey{
                    .originEastMeters = originEastMeters,
                    .originElevationMeters = originElevationMeters,
                    .originSouthMeters = originSouthMeters,
                    .brickEdgeMeters = brickEdgeUnsigned,
                    .coarseEdgesMask = 0U,
                });
            }
        }
    }
    return brickKeys;
}

inline void refreshVolumetricTerrainCollisionBody(VolumetricTerrainCollisionState& state, JPH::PhysicsSystem& world,
                                                  JPH::TempAllocator& allocator, JPH::BodyID& terrainBody,
                                                  std::uint64_t& completedTerrainRebuildCount, bool& invalidated,
                                                  const SurfaceExplorer& explorer, const SurfaceRelief& relief,
                                                  double radiusMeters, glm::dvec3 feetMeters) {
    const PlanetarySurfaceRelief& planetary = *relief.planetaryCells;
    const glm::ivec3 centerBrickCoordinates = computeVolumetricCollisionCenterBrick(feetMeters);
    const bool frameOrPlanetChanged = invalidated || !state.valid || state.planetaryCells != &planetary ||
                                      state.baseRevision != relief.baseRevision || state.chartUp != explorer.up ||
                                      state.chartEast != explorer.east || state.chartRadiusMeters != radiusMeters;
    if (frameOrPlanetChanged) {
        ++state.chartReanchorEpoch;
        state.brickShapeCache.clear();
    }

    const surfaceVolumetricTerrain::VolumetricTerrainCacheRevision nextCacheRevision{
        .sourceMatterRevision = planetary.sourceMatterRevision,
        .sourceCrustalSurfaceRevision = planetary.sourceCrustalSurfaceRevision,
        .chartReanchorEpoch = state.chartReanchorEpoch,
    };
    if (state.active && !frameOrPlanetChanged && state.centerBrickCoordinates == centerBrickCoordinates &&
        state.cacheRevision == nextCacheRevision) {
        return;
    }
    if (state.cacheRevision != nextCacheRevision) {
        state.brickShapeCache.clear();
    }

    const std::vector<surfaceVolumetricTerrain::VolumetricTerrainBrickKey> requestedBrickKeys =
        collectVolumetricCollisionBrickKeys(centerBrickCoordinates);
    const auto residentBricks =
        state.brickCache.requestVisibleBricks(explorer, planetary, radiusMeters, nextCacheRevision, requestedBrickKeys,
                                              nullptr, static_cast<std::uint32_t>(requestedBrickKeys.size()));

    constexpr double brickEdgeMeters = static_cast<double>(surfaceVolumetricTerrain::volumetricMinimumBrickEdgeMeters);
    const glm::dvec3 bodyOriginMeters{
        static_cast<double>(centerBrickCoordinates.x) * brickEdgeMeters,
        static_cast<double>(centerBrickCoordinates.y) * brickEdgeMeters,
        static_cast<double>(centerBrickCoordinates.z) * brickEdgeMeters,
    };
    const VolumetricTerrainCollisionShapeResult shapeResult = buildVolumetricTerrainCollisionShape(
        residentBricks, bodyOriginMeters, state.brickShapeCache, volumetricCollisionBrickCacheCapacity, allocator);

    JPH::BodyID nextBody{};
    if (shapeResult.shape) {
        const JPH::BodyCreationSettings bodySettings(
            shapeResult.shape,
            JPH::RVec3{shapeResult.bodyOriginMeters.x, shapeResult.bodyOriginMeters.y, shapeResult.bodyOriginMeters.z},
            JPH::Quat::sIdentity(), JPH::EMotionType::Static, 0);
        nextBody = world.GetBodyInterface().CreateAndAddBody(bodySettings, JPH::EActivation::DontActivate);
        if (nextBody.IsInvalid()) {
            throw std::runtime_error("Jolt volumetric terrain collision body capacity exhausted");
        }
    }

    if (!terrainBody.IsInvalid()) {
        auto& bodyInterface = world.GetBodyInterface();
        bodyInterface.RemoveBody(terrainBody);
        bodyInterface.DestroyBody(terrainBody);
    }
    terrainBody = nextBody;
    state.centerBrickCoordinates = centerBrickCoordinates;
    state.cacheRevision = nextCacheRevision;
    state.planetaryCells = &planetary;
    state.baseRevision = relief.baseRevision;
    state.chartUp = explorer.up;
    state.chartEast = explorer.east;
    state.chartRadiusMeters = radiusMeters;
    state.active = true;
    state.valid = true;
    invalidated = false;
    ++completedTerrainRebuildCount;
    world.OptimizeBroadPhase();
}

inline void deactivateVolumetricTerrainCollisionBody(VolumetricTerrainCollisionState& state, JPH::PhysicsSystem& world,
                                                     JPH::BodyID& terrainBody, bool& invalidated) noexcept {
    if (!state.active) {
        return;
    }
    if (!terrainBody.IsInvalid()) {
        auto& bodyInterface = world.GetBodyInterface();
        bodyInterface.RemoveBody(terrainBody);
        bodyInterface.DestroyBody(terrainBody);
        terrainBody = JPH::BodyID{};
    }
    state.brickShapeCache.clear();
    state.active = false;
    state.valid = false;
    invalidated = true;
}

} // namespace derivean::engine::surfaceExplorer
