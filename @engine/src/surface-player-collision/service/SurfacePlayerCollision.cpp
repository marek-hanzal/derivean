#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include "jolt/service/JoltLibrary.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/RefreshLocalSignedDistanceCollisionBody.hpp"
#include "surface-player-collision/fn/RefreshSurfaceCollisionPatchBody.hpp"
#include "surface-player-collision/fn/StepJoltSurfaceCharacter.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Character/CharacterVirtual.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <cstdint>
#include <memory>
#include <utility>

namespace derivean::engine::surfaceExplorer {

struct SurfacePlayerCollision::Resources {
    std::shared_ptr<jolt::JoltLibrary> joltLibrary;
    TerrainLayers layers;
    JPH::TempAllocatorImplWithMallocFallback allocator{1024 * 1024};
    JPH::PhysicsSystem world;
    JPH::Ref<JPH::CharacterVirtual> character;
    JPH::BodyID terrainBody;
    SurfaceCollisionPatchState patchState;
    LocalSignedDistanceCollisionBodyState signedDistanceState;
    std::shared_ptr<const LocalSignedDistanceCollisionField> pendingSignedDistanceField;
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
    }
};

SurfacePlayerCollision::SurfacePlayerCollision() : resources_(std::make_unique<Resources>()) {
}

SurfacePlayerCollision::~SurfacePlayerCollision() = default;

void SurfacePlayerCollision::invalidateTerrain() noexcept {
    resources_->pendingSignedDistanceField.reset();
    deactivateLocalSignedDistanceCollisionBody(resources_->signedDistanceState, resources_->world,
                                               resources_->terrainBody, resources_->invalidated);
    resources_->invalidated = true;
    resources_->patchState.valid = false;
}

void SurfacePlayerCollision::setLocalSignedDistanceField(
    std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept {
    resources_->pendingSignedDistanceField = std::move(field);
}

std::shared_ptr<const LocalSignedDistanceCollisionField> SurfacePlayerCollision::localSignedDistanceField()
    const noexcept {
    return resources_->pendingSignedDistanceField;
}

void SurfacePlayerCollision::deactivateVolumetricTerrainCollision() noexcept {
    deactivateLocalSignedDistanceCollisionBody(resources_->signedDistanceState, resources_->world,
                                               resources_->terrainBody, resources_->invalidated);
}

bool SurfacePlayerCollision::hasActiveVolumetricTerrainCollision() const noexcept {
    return resources_->signedDistanceState.active;
}

std::uint64_t SurfacePlayerCollision::terrainRebuildCount() const noexcept {
    return resources_->completedTerrainRebuildCount;
}

SurfacePlayerCollisionResult SurfacePlayerCollision::move(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::dvec3 feetMeters,
    glm::dvec3 horizontalMetersPerSecond, double flightPitchMetersPerSecond, double verticalMetersPerSecond,
    bool jumping, double gravityMetersPerSecondSquared, double seconds, core::WorkQueue* workQueue) {
    static_cast<void>(workQueue);
    auto& resources = *resources_;
    bool usingSignedDistanceCollision = false;
    if (canUseLocalSignedDistanceCollisionField(explorer, relief, resources.pendingSignedDistanceField, radiusMeters,
                                                feetMeters)) {
        bool rebuiltSignedDistanceBody = false;
        if (refreshLocalSignedDistanceCollisionBody(resources.signedDistanceState, resources.world,
                                                    resources.terrainBody, resources.invalidated,
                                                    resources.pendingSignedDistanceField, rebuiltSignedDistanceBody)) {
            usingSignedDistanceCollision = true;
            resources.patchState.valid = false;
            if (rebuiltSignedDistanceBody) {
                ++resources.completedTerrainRebuildCount;
                resources.world.OptimizeBroadPhase();
            }
        }
    }
    if (!usingSignedDistanceCollision) {
        deactivateLocalSignedDistanceCollisionBody(resources.signedDistanceState, resources.world,
                                                   resources.terrainBody, resources.invalidated);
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
