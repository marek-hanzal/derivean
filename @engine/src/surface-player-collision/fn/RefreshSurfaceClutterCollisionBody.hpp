#pragma once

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
    std::uint64_t baseRevision = 0U;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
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

    [[nodiscard]] bool matchesFrame(bool reliefPresent, std::uint64_t observedBaseRevision,
                                    std::uint64_t observedPlanetSeed, std::uint64_t observedRunIdentity,
                                    const SurfaceExplorer& explorer, double radiusMeters) const noexcept {
        return initialized && hasRelief == reliefPresent && baseRevision == observedBaseRevision &&
               planetSeed == observedPlanetSeed && sourceRunIdentity == observedRunIdentity && chartUp == explorer.up &&
               chartEast == explorer.east && chartRadiusMeters == radiusMeters;
    }

    void recordFrame(glm::ivec2 observedTile, bool reliefPresent, std::uint64_t observedBaseRevision,
                     std::uint64_t observedPlanetSeed, std::uint64_t observedRunIdentity,
                     const SurfaceExplorer& explorer, double radiusMeters) noexcept {
        centerTile = observedTile;
        hasRelief = reliefPresent;
        baseRevision = observedBaseRevision;
        planetSeed = observedPlanetSeed;
        sourceRunIdentity = observedRunIdentity;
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
    const std::uint64_t observedBaseRevision = relief != nullptr ? relief->baseRevision : 0U;
    const std::uint64_t observedPlanetSeed = reliefPresent ? relief->planetaryCells->planetSeed : 0U;
    const std::uint64_t observedRunIdentity =
        reliefPresent ? (relief->planetaryCells->sourceRunIdentity != 0U ? relief->planetaryCells->sourceRunIdentity
                                                                         : relief->sourceRunIdentity)
                      : 0U;
    const glm::ivec2 observedTile =
        glm::ivec2(glm::floor(glm::dvec2{feetMeters.x, feetMeters.z} / macroTileSizeMeters));
    const bool frameMatches =
        !invalidated && state.matchesFrame(reliefPresent, observedBaseRevision, observedPlanetSeed, observedRunIdentity,
                                           explorer, radiusMeters);
    if (frameMatches && observedTile == state.centerTile) {
        return;
    }
    if (!frameMatches) {
        state.cache.invalidate();
    }

    const JPH::RefConst<JPH::Shape> compoundShape =
        buildSurfaceClutterCollisionShape(explorer, relief, radiusMeters, observedTile, state.cache, allocator);
    const bool previouslyActive = !state.body.IsInvalid();
    state.destroyBody(world);
    if (compoundShape != nullptr) {
        const JPH::RVec3 bodyOrigin{static_cast<double>(observedTile.x) * macroTileSizeMeters, 0.0,
                                    static_cast<double>(observedTile.y) * macroTileSizeMeters};
        const JPH::BodyCreationSettings bodySettings(compoundShape, bodyOrigin, JPH::Quat::sIdentity(),
                                                     JPH::EMotionType::Static, 0);
        const JPH::BodyID createdBody =
            world.GetBodyInterface().CreateAndAddBody(bodySettings, JPH::EActivation::DontActivate);
        if (createdBody.IsInvalid()) {
            throw std::runtime_error("Jolt surface-clutter collision body capacity exhausted");
        }
        state.body = createdBody;
    }
    state.recordFrame(observedTile, reliefPresent, observedBaseRevision, observedPlanetSeed, observedRunIdentity,
                      explorer, radiusMeters);
    if (previouslyActive || compoundShape != nullptr) {
        world.OptimizeBroadPhase();
    }
}

} // namespace derivean::engine::surfaceExplorer
