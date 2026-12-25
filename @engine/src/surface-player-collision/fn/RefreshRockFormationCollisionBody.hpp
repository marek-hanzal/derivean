#pragma once

#include "surface-player-collision/fn/BuildRockFormationCollisionShape.hpp"

#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/PhysicsSystem.h>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

struct RockFormationCollisionState {
    JPH::BodyID body{};
    glm::ivec2 centerTile{};
    surfaceRockFormations::RockFormationMeshCache cache{};
    std::uint64_t currentBaseRevision = 0U;
    std::uint64_t currentPlanetSeed = 0U;
    std::uint64_t currentSourceRunIdentity = 0U;
    glm::dvec3 chartUp{};
    glm::dvec3 chartEast{};
    double chartRadiusMeters = 0.0;
    bool hasRelief = false;
    bool initialized = false;
};

inline void destroyRockFormationCollisionBody(JPH::PhysicsSystem& world, RockFormationCollisionState& state) noexcept {
    if (!state.body.IsInvalid()) {
        auto& bodies = world.GetBodyInterface();
        bodies.RemoveBody(state.body);
        bodies.DestroyBody(state.body);
        state.body = JPH::BodyID{};
    }
}

inline void refreshRockFormationCollisionBody(JPH::PhysicsSystem& world, JPH::TempAllocator& allocator,
                                              RockFormationCollisionState& state, const SurfaceExplorer& explorer,
                                              const SurfaceRelief* relief, double radiusMeters, glm::dvec3 feetMeters,
                                              bool invalidated) {
    using namespace surfaceRockFormations;
    const bool hasRelief = relief != nullptr && relief->planetaryCells != nullptr;
    const std::uint64_t baseRevision = relief != nullptr ? relief->baseRevision : 0U;
    const std::uint64_t planetSeed = hasRelief ? relief->planetaryCells->planetSeed : 0U;
    const std::uint64_t sourceRunIdentity =
        hasRelief ? (relief->planetaryCells->sourceRunIdentity != 0U ? relief->planetaryCells->sourceRunIdentity
                                                                     : relief->sourceRunIdentity)
                  : 0U;
    const glm::ivec2 currentTile =
        glm::ivec2(glm::floor(glm::dvec2{feetMeters.x, feetMeters.z} / rockFormationTileSizeMeters));
    const bool sameFrame = !invalidated && state.initialized && state.hasRelief == hasRelief &&
                           state.currentBaseRevision == baseRevision && state.currentPlanetSeed == planetSeed &&
                           state.currentSourceRunIdentity == sourceRunIdentity && state.chartUp == explorer.up &&
                           state.chartEast == explorer.east && state.chartRadiusMeters == radiusMeters;
    if (sameFrame && currentTile == state.centerTile) {
        return;
    }
    if (!sameFrame) {
        state.cache.invalidate();
    }

    const JPH::RefConst<JPH::Shape> shape =
        buildRockFormationCollisionShape(explorer, relief, radiusMeters, currentTile, state.cache, allocator);
    const bool hadBody = !state.body.IsInvalid();
    destroyRockFormationCollisionBody(world, state);
    if (shape != nullptr) {
        const JPH::BodyCreationSettings settings(shape,
                                                 {static_cast<double>(currentTile.x) * rockFormationTileSizeMeters, 0.0,
                                                  static_cast<double>(currentTile.y) * rockFormationTileSizeMeters},
                                                 JPH::Quat::sIdentity(), JPH::EMotionType::Static, 0);
        const JPH::BodyID createdBody =
            world.GetBodyInterface().CreateAndAddBody(settings, JPH::EActivation::DontActivate);
        if (createdBody.IsInvalid()) {
            throw std::runtime_error("Jolt rock-formation collision body capacity exhausted");
        }
        state.body = createdBody;
    }
    state.centerTile = currentTile;
    state.currentBaseRevision = baseRevision;
    state.currentPlanetSeed = planetSeed;
    state.currentSourceRunIdentity = sourceRunIdentity;
    state.hasRelief = hasRelief;
    state.chartUp = explorer.up;
    state.chartEast = explorer.east;
    state.chartRadiusMeters = radiusMeters;
    state.initialized = true;
    if (hadBody || shape != nullptr) {
        world.OptimizeBroadPhase();
    }
}

} // namespace derivean::engine::surfaceExplorer
