#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include "jolt/service/JoltLibrary.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/RefreshSurfaceCollisionPatchBody.hpp"
#include "surface-player-collision/fn/RefreshVolumetricTerrainCollisionBody.hpp"
#include "surface-player-collision/fn/RefreshVolumetricWaterSurfaceCollisionBody.hpp"
#include "surface-player-collision/fn/StepJoltSurfaceCharacter.hpp"
#include "surface-player-collision/schema/VolumetricWaterSurfaceCollisionState.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Character/CharacterVirtual.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <cstdint>
#include <memory>

namespace derivean::engine::surfaceExplorer {

struct SurfacePlayerCollision::Resources {
    std::shared_ptr<jolt::JoltLibrary> joltLibrary;
    TerrainLayers layers;
    JPH::TempAllocatorImplWithMallocFallback allocator{1024 * 1024};
    JPH::PhysicsSystem world;
    JPH::Ref<JPH::CharacterVirtual> character;
    JPH::BodyID terrainBody;
    JPH::BodyID waterSurfaceBody;
    SurfaceCollisionPatchState patchState;
    VolumetricTerrainCollisionState volumetricState;
    VolumetricWaterSurfaceCollisionState waterSurfaceState;
    std::uint64_t completedTerrainRebuildCount = 0U;
    bool invalidated = true;

    Resources() : joltLibrary(jolt::acquireSharedJoltLibrary()) {
        world.Init(64, 0, 64, 64, layers, layers, layers);
        character = createJoltSurfaceCharacter(world);
    }

    ~Resources() {
        removeTerrain();
    }

    void removeTerrain() {
        auto& bodies = world.GetBodyInterface();
        if (!terrainBody.IsInvalid()) {
            bodies.RemoveBody(terrainBody);
            bodies.DestroyBody(terrainBody);
            terrainBody = JPH::BodyID{};
        }
        if (!waterSurfaceBody.IsInvalid()) {
            bodies.RemoveBody(waterSurfaceBody);
            bodies.DestroyBody(waterSurfaceBody);
            waterSurfaceBody = JPH::BodyID{};
        }
    }
};

SurfacePlayerCollision::SurfacePlayerCollision() : resources_(std::make_unique<Resources>()) {
}

SurfacePlayerCollision::~SurfacePlayerCollision() = default;

void SurfacePlayerCollision::invalidateTerrain() noexcept {
    resources_->invalidated = true;
    resources_->patchState.valid = false;
    resources_->volumetricState.valid = false;
    resources_->waterSurfaceState.valid = false;
    resources_->volumetricState.brickCache.invalidate();
    resources_->volumetricState.brickShapeCache.clear();
}

void SurfacePlayerCollision::deactivateVolumetricTerrainCollision() noexcept {
    deactivateVolumetricTerrainCollisionBody(resources_->volumetricState, resources_->world, resources_->terrainBody,
                                             resources_->invalidated);
    deactivateVolumetricWaterSurfaceCollisionBody(resources_->waterSurfaceState, resources_->world,
                                                  resources_->waterSurfaceBody);
}

bool SurfacePlayerCollision::hasActiveVolumetricTerrainCollision() const noexcept {
    return resources_->volumetricState.active;
}

std::uint64_t SurfacePlayerCollision::terrainRebuildCount() const noexcept {
    return resources_->completedTerrainRebuildCount;
}

SurfacePlayerCollisionResult SurfacePlayerCollision::move(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                          double radiusMeters, glm::dvec3 feetMeters,
                                                          glm::dvec3 horizontalMetersPerSecond,
                                                          double flightPitchMetersPerSecond,
                                                          double verticalMetersPerSecond, bool jumping,
                                                          double gravityMetersPerSecondSquared, double seconds) {
    auto& resources = *resources_;
    if (explorer.flying && hasVolumetricTerrainPlanet(relief)) {
        deactivateVolumetricTerrainCollision();
        return SurfacePlayerCollisionResult{
            .feetMeters = {feetMeters.x + horizontalMetersPerSecond.x * seconds,
                           feetMeters.y + (verticalMetersPerSecond + flightPitchMetersPerSecond) * seconds,
                           feetMeters.z + horizontalMetersPerSecond.z * seconds},
            .verticalMetersPerSecond = 0.0,
            .onGround = false,
            .startedOnGround = false,
            .impactSpeedMetersPerSecond = 0.0,
            .hitCeiling = false,
        };
    }
    if (shouldUseVolumetricTerrainCollision(explorer, relief, radiusMeters, feetMeters)) {
        resources.patchState.valid = false;
        const bool terrainRebuilt = refreshVolumetricTerrainCollisionBody(
            resources.volumetricState, resources.world, resources.allocator, resources.terrainBody,
            resources.invalidated, explorer, *relief, radiusMeters, feetMeters);
        const bool waterSurfaceRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
            resources.waterSurfaceState, resources.world, resources.waterSurfaceBody, explorer, *relief, radiusMeters,
            feetMeters);
        if (terrainRebuilt || waterSurfaceRebuilt) {
            ++resources.completedTerrainRebuildCount;
            resources.world.OptimizeBroadPhase();
        }
    } else {
        deactivateVolumetricTerrainCollision();
        refreshSurfaceCollisionPatchBody(resources.patchState, resources.world, resources.allocator,
                                         resources.terrainBody, resources.completedTerrainRebuildCount,
                                         resources.invalidated, explorer, relief, radiusMeters, feetMeters);
    }
    constexpr double maximumGroundedAltitudeMeters = maximumWalkingStepHeightMeters + surfacePlayerSkinMeters;
    const bool wasGrounded = explorer.grounded && (explorer.altitudeMeters <= maximumGroundedAltitudeMeters ||
                                                   (!explorer.flying && explorer.radialVelocityMetersPerSecond <= 0.0));
    return stepJoltSurfaceCharacter(*resources.character, resources.allocator, explorer.flying, wasGrounded, feetMeters,
                                    horizontalMetersPerSecond, flightPitchMetersPerSecond, verticalMetersPerSecond,
                                    jumping, gravityMetersPerSecondSquared, seconds);
}

} // namespace derivean::engine::surfaceExplorer
