#pragma once

#include "surface-clutter/fn/ComputeSurfaceClutterRevision.hpp"
#include "surface-player-collision/fn/BuildSurfaceClutterCollisionShape.hpp"

#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/PhysicsSystem.h>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

struct SurfaceClutterCollisionState {
    JPH::BodyID body{};
    glm::ivec2 centerTile{};
    surfaceClutter::SurfaceClutterTileCache cache{64U};
    std::uint64_t clutterRevision = 0U;
    std::uint64_t planetSeed = 0U;
    glm::dvec3 chartUp{};
    glm::dvec3 chartEast{};
    double chartRadiusMeters = 0.0;
    bool hasRelief = false;
    bool initialized = false;

    void destroyBody(JPH::PhysicsSystem& world) noexcept {
        if (body.IsInvalid()) {
            return;
        }
        auto& bodyInterface = world.GetBodyInterface();
        bodyInterface.RemoveBody(body);
        bodyInterface.DestroyBody(body);
        body = JPH::BodyID{};
    }

    [[nodiscard]] bool matchesFrame(bool reliefPresent, std::uint64_t observedClutterRevision,
                                    std::uint64_t observedPlanetSeed, const SurfaceExplorer& explorer,
                                    double radiusMeters) const noexcept {
        return initialized && hasRelief == reliefPresent && clutterRevision == observedClutterRevision &&
               planetSeed == observedPlanetSeed && chartUp == explorer.up && chartEast == explorer.east &&
               chartRadiusMeters == radiusMeters;
    }

    void recordFrame(glm::ivec2 observedTile, bool reliefPresent, std::uint64_t observedClutterRevision,
                     std::uint64_t observedPlanetSeed, const SurfaceExplorer& explorer, double radiusMeters) noexcept {
        centerTile = observedTile;
        hasRelief = reliefPresent;
        clutterRevision = observedClutterRevision;
        planetSeed = observedPlanetSeed;
        chartUp = explorer.up;
        chartEast = explorer.east;
        chartRadiusMeters = radiusMeters;
        initialized = true;
    }
};

inline void refreshSurfaceClutterCollisionBody(JPH::PhysicsSystem& world, JPH::TempAllocator& allocator,
                                               SurfaceClutterCollisionState& state, const SurfaceExplorer& explorer,
                                               const SurfaceRelief* relief, double radiusMeters, glm::dvec3 feetMeters,
                                               bool invalidated) {
    using namespace surfaceClutter;
    constexpr double macroTileSizeMeters = surfaceClutterTileSizesMeters[surfaceClutterMacroBoulderTier];
    const bool reliefPresent = relief != nullptr && relief->planetaryCells != nullptr;
    const std::uint64_t observedPlanetSeed = reliefPresent ? relief->planetaryCells->planetSeed : 0U;
    const glm::ivec2 observedTile =
        glm::ivec2(glm::floor(glm::dvec2{feetMeters.x, feetMeters.z} / macroTileSizeMeters));
    std::uint64_t observedClutterRevision = 0U;
    if (reliefPresent) {
        observedClutterRevision = computeSurfaceClutterBaseRevision(*relief);
        if (doesLocalSurfaceFlowAffectClutter(relief->localFlow.get())) {
            constexpr int reach = surfaceClutterCollisionNeighborhoodReachTiles;
            const glm::dvec2 neighborhoodMin = glm::dvec2(observedTile - glm::ivec2{reach}) * macroTileSizeMeters - 4.0;
            const glm::dvec2 neighborhoodMax =
                glm::dvec2(observedTile + glm::ivec2{reach + 1}) * macroTileSizeMeters + 4.0;
            if (chartBoundsOverlapLocalSurfaceFlow(*relief->localFlow, explorer, radiusMeters, neighborhoodMin,
                                                   neighborhoodMax)) {
                observedClutterRevision = surfaceClutter::detail::mixSurfaceClutterRevisionValue(
                    observedClutterRevision, computeSurfaceClutterLavaRevision(*relief->localFlow));
                if (observedClutterRevision == 0U) {
                    observedClutterRevision = 1U;
                }
            }
        }
    }
    const bool frameMatches = !invalidated && state.matchesFrame(reliefPresent, observedClutterRevision,
                                                                 observedPlanetSeed, explorer, radiusMeters);
    if (frameMatches && observedTile == state.centerTile) {
        return;
    }
    if (!frameMatches &&
        (!state.initialized || state.planetSeed != observedPlanetSeed || state.chartUp != explorer.up ||
         state.chartEast != explorer.east || state.chartRadiusMeters != radiusMeters)) {
        state.cache.invalidate();
    }

    const JPH::RefConst<JPH::Shape> compoundShape =
        buildSurfaceClutterCollisionShape(explorer, relief, radiusMeters, observedTile, state.cache, allocator);
    const bool previouslyActive = !state.body.IsInvalid();
    bool shouldOptimizeBroadPhase = previouslyActive;

    struct BroadPhaseOptimizationGuard {
        JPH::PhysicsSystem& physicsWorld;
        bool& shouldOptimize;

        ~BroadPhaseOptimizationGuard() noexcept {
            if (shouldOptimize) {
                physicsWorld.OptimizeBroadPhase();
            }
        }
    };

    const BroadPhaseOptimizationGuard broadPhaseGuard{world, shouldOptimizeBroadPhase};

    state.destroyBody(world);
    if (compoundShape != nullptr) {
        const JPH::RVec3 bodyOrigin{static_cast<double>(observedTile.x) * macroTileSizeMeters, 0.0,
                                    static_cast<double>(observedTile.y) * macroTileSizeMeters};
        const JPH::BodyCreationSettings bodySettings(compoundShape, bodyOrigin, JPH::Quat::sIdentity(),
                                                     JPH::EMotionType::Static, 0);
        const JPH::BodyID createdBody =
            world.GetBodyInterface().CreateAndAddBody(bodySettings, JPH::EActivation::DontActivate);
        if (createdBody.IsInvalid()) {
            state.initialized = false;
            throw std::runtime_error("Jolt surface-clutter collision body capacity exhausted");
        }
        state.body = createdBody;
        shouldOptimizeBroadPhase = true;
    }
    state.recordFrame(observedTile, reliefPresent, observedClutterRevision, observedPlanetSeed, explorer, radiusMeters);
}

} // namespace derivean::engine::surfaceExplorer
