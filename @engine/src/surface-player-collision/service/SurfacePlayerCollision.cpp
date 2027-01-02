// Cohesive Jolt CharacterVirtual & async volumetric collision owner (302 lines): coordinates off-thread Surface Nets
// MeshShape builds, generation-safe O(1) JoltBodyPool SlotMap swaps, retained reprojection, and 2.5D CPU fallback.
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include "jolt/schema/JoltBodyHandle.hpp"
#include "jolt/service/JoltBodyPool.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/RefreshLocalSignedDistanceCollisionBody.hpp"
#include "surface-player-collision/fn/RefreshSurfaceCollisionPatchBody.hpp"
#include "surface-player-collision/fn/ResolveLocalSignedDistanceDepenetration.hpp"
#include "surface-player-collision/fn/StepJoltSurfaceCharacter.hpp"
#include "surface-player-collision/schema/BuiltCollisionMeshShapeResult.hpp"
#include "surface-player-collision/service/AsyncCollisionMeshShapeBuilder.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Character/CharacterVirtual.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <cstdint>
#include <memory>
#include <optional>
#include <utility>

namespace derivean::engine::surfaceExplorer {

struct SurfacePlayerCollision::Resources {
    std::shared_ptr<jolt::JoltLibrary> joltLibrary;
    TerrainLayers layers;
    JPH::TempAllocatorImplWithMallocFallback allocator{1024 * 1024};
    JPH::PhysicsSystem world;
    JPH::Ref<JPH::CharacterVirtual> character;
    jolt::JoltBodyPool bodyPool;
    jolt::JoltBodyHandle terrainBodyHandle{};
    SurfaceCollisionPatchState patchState;
    LocalSignedDistanceCollisionBodyState signedDistanceState;
    std::shared_ptr<const LocalSignedDistanceCollisionField> pendingSignedDistanceField;
    std::shared_ptr<const LocalSignedDistanceCollisionField> lastValidSignedDistanceField;
    std::optional<BuiltCollisionMeshShapeResult> readyCompiledShape;
    AsyncCollisionMeshShapeBuilder asyncMeshShapeBuilder;
    std::uint64_t completedTerrainRebuildCount = 0U;
    std::uint64_t swappedAsyncMeshShapeBodies = 0U;
    std::uint64_t synchronousColdStartWaitCount = 0U;
    std::uint64_t deferredSwapWhileBuildingCount = 0U;
    bool authoritativeGpuCollisionMode = false;
    bool invalidated = true;

    explicit Resources(core::WorkQueue* dedicatedAsyncWorkQueue)
        : joltLibrary(jolt::acquireSharedJoltLibrary()), asyncMeshShapeBuilder(joltLibrary, dedicatedAsyncWorkQueue) {
        world.Init(64, 0, 64, 64, layers, layers, layers);
        character = createJoltSurfaceCharacter(world);
    }

    ~Resources() {
        asyncMeshShapeBuilder.shutdown();
        readyCompiledShape.reset();
        removeTerrain();
    }

    void removeTerrain() noexcept {
        bodyPool.destroyAllBodies(world);
        terrainBodyHandle = jolt::JoltBodyHandle{};
    }
};

SurfacePlayerCollision::SurfacePlayerCollision(core::WorkQueue* dedicatedAsyncWorkQueue)
    : resources_(std::make_unique<Resources>(dedicatedAsyncWorkQueue)) {
}

SurfacePlayerCollision::~SurfacePlayerCollision() = default;

void SurfacePlayerCollision::invalidateTerrain() noexcept {
    static_cast<void>(resources_->asyncMeshShapeBuilder.invalidateSession());
    resources_->readyCompiledShape.reset();
    resources_->pendingSignedDistanceField.reset();
    resources_->lastValidSignedDistanceField.reset();
    deactivateLocalSignedDistanceCollisionBody(resources_->signedDistanceState, resources_->world, resources_->bodyPool,
                                               resources_->terrainBodyHandle, resources_->invalidated);
    resources_->invalidated = true;
    resources_->patchState.valid = false;
}

void SurfacePlayerCollision::setAuthoritativeGpuCollisionMode(bool enabled) noexcept {
    resources_->authoritativeGpuCollisionMode = enabled;
}

bool SurfacePlayerCollision::authoritativeGpuCollisionMode() const noexcept {
    return resources_->authoritativeGpuCollisionMode;
}

void SurfacePlayerCollision::setLocalSignedDistanceField(
    std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept {
    if (field != nullptr) {
        if (field->authoritativeGpuVolumetricField) {
            resources_->authoritativeGpuCollisionMode = true;
        }
        const bool samePendingField = resources_->pendingSignedDistanceField == field &&
                                      resources_->pendingSignedDistanceField->fieldRevision == field->fieldRevision;
        if (field->isReady()) {
            resources_->lastValidSignedDistanceField = field;
            const bool alreadyResident = resources_->signedDistanceState.active && !resources_->invalidated &&
                                         resources_->signedDistanceState.activeField == field &&
                                         resources_->signedDistanceState.cachedFieldRevision == field->fieldRevision;
            const bool alreadyCompiledReady = resources_->readyCompiledShape.has_value() &&
                                              resources_->readyCompiledShape->field == field &&
                                              resources_->readyCompiledShape->fieldRevision == field->fieldRevision;
            if (!samePendingField && !alreadyResident && !alreadyCompiledReady) {
                resources_->asyncMeshShapeBuilder.enqueueField(field);
            }
        }
        if (!samePendingField) {
            resources_->pendingSignedDistanceField = std::move(field);
        }
    } else {
        resources_->pendingSignedDistanceField.reset();
        if (!resources_->authoritativeGpuCollisionMode) {
            resources_->lastValidSignedDistanceField.reset();
        }
    }
}

std::shared_ptr<const LocalSignedDistanceCollisionField> SurfacePlayerCollision::localSignedDistanceField()
    const noexcept {
    return resources_->pendingSignedDistanceField;
}

void SurfacePlayerCollision::pollCompletedAsyncMeshShapes() noexcept {
    if (auto completed = resources_->asyncMeshShapeBuilder.takeLatestReadyResult(); completed.has_value()) {
        resources_->readyCompiledShape = std::move(*completed);
    }
}

AsyncCollisionMeshTelemetry SurfacePlayerCollision::asyncCollisionMeshTelemetry() const noexcept {
    AsyncCollisionMeshTelemetry snapshot = resources_->asyncMeshShapeBuilder.telemetry();
    snapshot.swappedAsyncMeshShapeBodies = resources_->swappedAsyncMeshShapeBodies;
    snapshot.synchronousColdStartWaitCount = resources_->synchronousColdStartWaitCount;
    snapshot.deferredSwapWhileBuildingCount = resources_->deferredSwapWhileBuildingCount;
    return snapshot;
}

void SurfacePlayerCollision::deactivateVolumetricTerrainCollision() noexcept {
    deactivateLocalSignedDistanceCollisionBody(resources_->signedDistanceState, resources_->world, resources_->bodyPool,
                                               resources_->terrainBodyHandle, resources_->invalidated);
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
    pollCompletedAsyncMeshShapes();

    const bool liveGpuVolumetricMode = resources.authoritativeGpuCollisionMode ||
                                       (resources.pendingSignedDistanceField &&
                                        resources.pendingSignedDistanceField->authoritativeGpuVolumetricField) ||
                                       (resources.lastValidSignedDistanceField &&
                                        resources.lastValidSignedDistanceField->authoritativeGpuVolumetricField);

    std::shared_ptr<const LocalSignedDistanceCollisionField> selectedField;
    LocalSignedDistanceFieldChartTransform selectedTransform{};
    if (canUseLocalSignedDistanceCollisionField(explorer, relief, resources.pendingSignedDistanceField, radiusMeters,
                                                feetMeters)) {
        selectedField = resources.pendingSignedDistanceField;
        selectedTransform = makeIdentityLocalSignedDistanceChartTransform(*selectedField);
    } else if (liveGpuVolumetricMode) {
        if (tryResolveRetainedLocalSignedDistanceField(explorer, relief, resources.pendingSignedDistanceField,
                                                       radiusMeters, feetMeters, selectedTransform)) {
            selectedField = resources.pendingSignedDistanceField;
        } else if (tryResolveRetainedLocalSignedDistanceField(explorer, relief, resources.lastValidSignedDistanceField,
                                                              radiusMeters, feetMeters, selectedTransform)) {
            selectedField = resources.lastValidSignedDistanceField;
        }
    }

    bool usingSignedDistanceCollision = false;
    if (selectedField != nullptr) {
        bool rebuiltSignedDistanceBody = false;
        const bool alreadyResident = resources.signedDistanceState.active && !resources.invalidated &&
                                     resources.signedDistanceState.activeField == selectedField &&
                                     resources.signedDistanceState.cachedFieldRevision == selectedField->fieldRevision;
        if (alreadyResident) {
            usingSignedDistanceCollision = refreshLocalSignedDistanceCollisionBody(
                resources.signedDistanceState, resources.world, resources.bodyPool, resources.terrainBodyHandle,
                resources.invalidated, selectedField, selectedTransform, liveGpuVolumetricMode,
                rebuiltSignedDistanceBody);
        } else if (resources.readyCompiledShape.has_value() && resources.readyCompiledShape->field == selectedField &&
                   resources.readyCompiledShape->fieldRevision == selectedField->fieldRevision) {
            // Fast O(1) swap of an already-built off-thread JPH::MeshShape into JoltBodyPool (zero main-thread build).
            usingSignedDistanceCollision = refreshLocalSignedDistanceCollisionBody(
                resources.signedDistanceState, resources.world, resources.bodyPool, resources.terrainBodyHandle,
                resources.invalidated, selectedField, selectedTransform, liveGpuVolumetricMode,
                rebuiltSignedDistanceBody, &resources.readyCompiledShape->extractedShape);
            if (usingSignedDistanceCollision) {
                ++resources.swappedAsyncMeshShapeBodies;
            }
            resources.readyCompiledShape.reset();
        } else {
            // While the newer field builds off-thread, stay on the already-resident collider if it still covers feet.
            const auto& residentField = resources.signedDistanceState.activeField;
            LocalSignedDistanceFieldChartTransform residentTransform{};
            bool residentStillCoversPlayer = false;
            if (resources.signedDistanceState.active && !resources.invalidated && residentField != nullptr &&
                residentField != selectedField) {
                if (canUseLocalSignedDistanceCollisionField(explorer, relief, residentField, radiusMeters,
                                                            feetMeters)) {
                    residentTransform = makeIdentityLocalSignedDistanceChartTransform(*residentField);
                    residentStillCoversPlayer = true;
                } else if (tryResolveRetainedLocalSignedDistanceField(explorer, relief, residentField, radiusMeters,
                                                                      feetMeters, residentTransform)) {
                    residentStillCoversPlayer = true;
                }
            }
            if (residentStillCoversPlayer) {
                resources.asyncMeshShapeBuilder.enqueueField(selectedField);
                usingSignedDistanceCollision = refreshLocalSignedDistanceCollisionBody(
                    resources.signedDistanceState, resources.world, resources.bodyPool, resources.terrainBodyHandle,
                    resources.invalidated, residentField, residentTransform, liveGpuVolumetricMode,
                    rebuiltSignedDistanceBody);
                ++resources.deferredSwapWhileBuildingCount;
            } else {
                ++resources.synchronousColdStartWaitCount;
                const std::optional<BuiltCollisionMeshShapeResult> awaited =
                    resources.asyncMeshShapeBuilder.waitForFieldBuild(selectedField);
                const ExtractedCollisionShapeSummary* prebuilt =
                    awaited.has_value() ? &awaited->extractedShape : nullptr;
                usingSignedDistanceCollision = refreshLocalSignedDistanceCollisionBody(
                    resources.signedDistanceState, resources.world, resources.bodyPool, resources.terrainBodyHandle,
                    resources.invalidated, selectedField, selectedTransform, liveGpuVolumetricMode,
                    rebuiltSignedDistanceBody, prebuilt);
                if (usingSignedDistanceCollision && prebuilt != nullptr) {
                    ++resources.swappedAsyncMeshShapeBodies;
                }
            }
        }

        if (usingSignedDistanceCollision) {
            resources.patchState.valid = false;
            if (rebuiltSignedDistanceBody) {
                ++resources.completedTerrainRebuildCount;
                resources.world.OptimizeBroadPhase();
            }
        }
    }

    if (!usingSignedDistanceCollision) {
        // In live GPU gameplay over planetary 3D SDF terrain, never silently drop to mismatched 2.5D SurfaceRelief
        // during transient FLY -> WALK or re-anchor frames; hold safely for 1 frame until async GPU readback lands.
        if (liveGpuVolumetricMode && !explorer.flying && isPlanetarySurfaceTerrainEligible(relief)) {
            deactivateLocalSignedDistanceCollisionBody(resources.signedDistanceState, resources.world,
                                                       resources.bodyPool, resources.terrainBodyHandle,
                                                       resources.invalidated);
            resources.signedDistanceState.active = true;
            resources.signedDistanceState.hasSurfaceMesh = false;
            resources.patchState.valid = false;
            return SurfacePlayerCollisionResult{
                .feetMeters = feetMeters,
                .verticalMetersPerSecond = explorer.grounded ? 0.0 : verticalMetersPerSecond,
                .onGround = explorer.grounded,
                .startedOnGround = explorer.grounded,
                .impactSpeedMetersPerSecond = 0.0,
                .hitCeiling = false,
            };
        }
        deactivateLocalSignedDistanceCollisionBody(resources.signedDistanceState, resources.world, resources.bodyPool,
                                                   resources.terrainBodyHandle, resources.invalidated);
        refreshSurfaceCollisionPatchBody(resources.patchState, resources.world, resources.allocator, resources.bodyPool,
                                         resources.terrainBodyHandle, resources.completedTerrainRebuildCount,
                                         resources.invalidated, explorer, relief, radiusMeters, feetMeters);
    }

    constexpr double maximumGroundedAltitudeMeters = maximumWalkingStepHeightMeters + surfacePlayerSkinMeters;
    const bool wasGrounded = explorer.grounded && (explorer.altitudeMeters <= maximumGroundedAltitudeMeters ||
                                                   (!explorer.flying && explorer.radialVelocityMetersPerSecond <= 0.0));
    SurfacePlayerCollisionResult resolved = stepJoltSurfaceCharacter(
        *resources.character, resources.allocator, explorer.flying, wasGrounded, feetMeters, horizontalMetersPerSecond,
        flightPitchMetersPerSecond, verticalMetersPerSecond, jumping, gravityMetersPerSecondSquared, seconds);
    if (usingSignedDistanceCollision && resources.signedDistanceState.activeField != nullptr) {
        applyLocalSignedDistanceSafetyGuard(*resources.signedDistanceState.activeField,
                                            resources.signedDistanceState.activeTransform, explorer, feetMeters,
                                            explorer.flying, resolved);
        resources.character->SetPosition(
            JPH::RVec3{resolved.feetMeters.x, resolved.feetMeters.y, resolved.feetMeters.z});
    }
    return resolved;
}

} // namespace derivean::engine::surfaceExplorer
