#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include "jolt/service/JoltLibrary.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/EvaluateLocalFlowCollisionInvalidation.hpp"
#include "surface-player-collision/fn/RefreshRockFormationCollisionBody.hpp"
#include "surface-player-collision/fn/RefreshSurfaceClutterCollisionBody.hpp"
#include "surface-player-collision/fn/StepJoltSurfaceCharacter.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Character/CharacterVirtual.h>
#include <Jolt/Physics/PhysicsSystem.h>
#include <glm/common.hpp>

#include <cstdint>
#include <stdexcept>
#include <utility>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double tileWidthMeters = smallestSurfaceChunkMeters;

} // namespace

struct SurfacePlayerCollision::Resources {
    std::shared_ptr<jolt::JoltLibrary> joltLibrary;
    TerrainLayers layers;
    JPH::TempAllocatorImplWithMallocFallback allocator{1024 * 1024};
    JPH::PhysicsSystem world;
    JPH::Ref<JPH::CharacterVirtual> character;
    JPH::BodyID terrainBody;
    RockFormationCollisionState rockFormationState;
    SurfaceClutterCollisionState surfaceClutterState;
    SurfaceCollisionPatch patch;
    glm::ivec2 firstTile{};
    const SurfaceRelief* currentRelief = nullptr;
    std::uint64_t currentBaseRevision = 0U;
    std::uint64_t currentRevision = 0U;
    std::uint64_t currentLocalFlowRevision = 0U;
    bool currentLocalFlowAffectsSolidCollision = false;
    std::uint64_t currentLiveBolideLedgerRevision = 0U;
    std::uint64_t completedTerrainRebuildCount = 0U;
    glm::dvec3 chartUp{};
    glm::dvec3 chartEast{};
    double chartRadiusMeters = 0.0;
    bool invalidated = true;

    Resources() : joltLibrary(jolt::acquireSharedJoltLibrary()) {
        world.Init(64, 0, 64, 64, layers, layers, layers);
        character = createJoltSurfaceCharacter(world);
    }

    ~Resources() {
        surfaceClutterState.destroyBody(world);
        destroyRockFormationCollisionBody(world, rockFormationState);
        removeTerrain();
    }

    void recordObservedRevisions(const SurfaceRelief* relief, std::uint64_t revision, std::uint64_t localFlowRevision,
                                 bool localFlowAffectsSolidCollision, std::uint64_t bolideLedgerRevision) noexcept {
        currentRelief = relief;
        currentRevision = revision;
        currentLocalFlowRevision = localFlowRevision;
        currentLocalFlowAffectsSolidCollision = localFlowAffectsSolidCollision;
        currentLiveBolideLedgerRevision = bolideLedgerRevision;
    }

    void removeTerrain() {
        if (!terrainBody.IsInvalid()) {
            auto& bodies = world.GetBodyInterface();
            bodies.RemoveBody(terrainBody);
            bodies.DestroyBody(terrainBody);
            terrainBody = JPH::BodyID{};
        }
    }

    void refreshTerrain(const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters,
                        glm::dvec3 feetMeters) {
        const glm::dvec2 center{feetMeters.x, feetMeters.z};
        const LocalSurfaceFlowSnapshot* activeFlow =
            (relief && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow))
                ? relief->localFlow.get()
                : nullptr;
        const surfaceBolides::LiveBolideCraterLedger* activeBolideLedger =
            (relief && relief->liveBolideCraters &&
             surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get()))
                ? relief->liveBolideCraters.get()
                : nullptr;
        const auto baseRevision = relief ? relief->baseRevision : 0U;
        const auto revision = relief ? relief->revision : 0U;
        const auto localFlowRevision = activeFlow ? activeFlow->patchRevision : 0U;
        const auto bolideLedgerRevision = activeBolideLedger ? activeBolideLedger->ledgerRevision : 0U;
        const bool localFlowAffectsSolidCollision =
            doesLocalSurfaceFlowAffectSolidCollision(explorer, relief, activeFlow, radiusMeters, feetMeters);
        const bool sameFrameAndBase = !invalidated && baseRevision == currentBaseRevision && explorer.up == chartUp &&
                                      explorer.east == chartEast && radiusMeters == chartRadiusMeters &&
                                      ((relief == nullptr) == (currentRelief == nullptr));
        const auto minimum = glm::ivec2(glm::floor(center / tileWidthMeters)) - SurfaceCollisionPatch::reach;
        const bool localFlowChanged = (localFlowAffectsSolidCollision || currentLocalFlowAffectsSolidCollision) &&
                                      (localFlowRevision != currentLocalFlowRevision ||
                                       localFlowAffectsSolidCollision != currentLocalFlowAffectsSolidCollision);
        const bool bolideLedgerChanged = bolideLedgerRevision != currentLiveBolideLedgerRevision;
        if (sameFrameAndBase && minimum == firstTile && !localFlowChanged && !bolideLedgerChanged) {
            recordObservedRevisions(relief, revision, localFlowRevision, localFlowAffectsSolidCollision,
                                    bolideLedgerRevision);
            return;
        }
        SurfaceCollisionPatch next;
        constexpr int width = SurfaceCollisionPatch::width;
        bool anyTileRebuilt = !sameFrameAndBase || minimum != firstTile;
        std::array<std::array<bool, width>, width> rebuildMask{};
        bool anyDirtyTile = false;
        for (int south = 0; south < width; ++south) {
            for (int east = 0; east < width; ++east) {
                const auto coordinates = minimum + glm::ivec2{east, south};
                const auto previous = coordinates - firstTile;
                auto& tile = next.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)];
                const bool inPreviousWindow =
                    sameFrameAndBase && previous.x >= 0 && previous.x < width && previous.y >= 0 && previous.y < width;
                const glm::dvec2 tileMinimumMeters = glm::dvec2(coordinates) * tileWidthMeters - 0.25;
                const glm::dvec2 tileMaximumMeters =
                    glm::dvec2(coordinates + glm::ivec2{1, 1}) * tileWidthMeters + 0.25;
                const bool tileTouchedByFlowChange =
                    localFlowChanged && (activeFlow == nullptr || !localFlowAffectsSolidCollision ||
                                         chartBoundsOverlapLocalSurfaceFlow(*activeFlow, explorer, radiusMeters,
                                                                            tileMinimumMeters, tileMaximumMeters));
                const bool tileTouchedByBolideChange =
                    bolideLedgerChanged &&
                    (activeBolideLedger == nullptr ||
                     surfaceBolides::chartBoundsOverlapLiveBolideCraters(*activeBolideLedger, explorer, radiusMeters,
                                                                         tileMinimumMeters, tileMaximumMeters));
                if (inPreviousWindow && !tileTouchedByFlowChange && !tileTouchedByBolideChange) {
                    tile = patch.tiles[static_cast<std::size_t>(previous.y)][static_cast<std::size_t>(previous.x)];
                } else {
                    rebuildMask[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)] = true;
                    anyDirtyTile = true;
                    anyTileRebuilt = true;
                }
            }
        }
        if (anyDirtyTile) {
            thread_local simulation::crustalImpacts::RegionalImpactCraterSet patchRegionalCraters{};
            patchRegionalCraters.valid = false;
            SingleDelaunayTriangleRegion patchSingleTriangle{};
            if (relief != nullptr && relief->planetaryCells &&
                hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
                const glm::dvec2 patchMinimumMeters = glm::dvec2(minimum) * tileWidthMeters - 0.5;
                const glm::dvec2 patchMaximumMeters =
                    glm::dvec2(minimum + glm::ivec2{width, width}) * tileWidthMeters + 0.5;
                prepareChartRegionImpactCraters(*relief->planetaryCells, explorer, radiusMeters, patchMinimumMeters,
                                                patchMaximumMeters, patchRegionalCraters, nullptr,
                                                &patchSingleTriangle);
            }
            SurfaceRelief strippedWaterFlowRelief{};
            const SurfaceRelief* collisionRelief = relief;
            if (relief != nullptr && activeFlow != nullptr && activeFlow->fluidKind == SurfaceFlowFluidKind::Water &&
                !localFlowAffectsSolidCollision) {
                strippedWaterFlowRelief = *relief;
                strippedWaterFlowRelief.localFlow.reset();
                collisionRelief = &strippedWaterFlowRelief;
            }
            rebuildSurfaceCollisionPatchTiles(explorer, collisionRelief, radiusMeters, minimum, rebuildMask, next,
                                              patchRegionalCraters.valid ? &patchRegionalCraters : nullptr,
                                              patchSingleTriangle.valid ? &patchSingleTriangle : nullptr);
        }
        if (!anyTileRebuilt) {
            recordObservedRevisions(relief, revision, localFlowRevision, localFlowAffectsSolidCollision,
                                    bolideLedgerRevision);
            return;
        }
        const auto shape = buildSurfaceCollisionPatch(next, allocator);
        const JPH::BodyCreationSettings settings(shape, {minimum.x * tileWidthMeters, 0.0, minimum.y * tileWidthMeters},
                                                 JPH::Quat::sIdentity(), JPH::EMotionType::Static, 0);
        const auto body = world.GetBodyInterface().CreateAndAddBody(settings, JPH::EActivation::DontActivate);
        if (body.IsInvalid()) {
            throw std::runtime_error("Jolt surface collision body capacity exhausted");
        }
        removeTerrain();
        terrainBody = body;
        patch = std::move(next);
        firstTile = minimum;
        currentRelief = relief;
        currentBaseRevision = baseRevision;
        currentRevision = revision;
        currentLocalFlowRevision = localFlowRevision;
        currentLocalFlowAffectsSolidCollision = localFlowAffectsSolidCollision;
        currentLiveBolideLedgerRevision = bolideLedgerRevision;
        chartUp = explorer.up;
        chartEast = explorer.east;
        chartRadiusMeters = radiusMeters;
        invalidated = false;
        ++completedTerrainRebuildCount;
        world.OptimizeBroadPhase();
    }
};

SurfacePlayerCollision::SurfacePlayerCollision() : resources_(std::make_unique<Resources>()) {
}

SurfacePlayerCollision::~SurfacePlayerCollision() = default;

void SurfacePlayerCollision::invalidateTerrain() noexcept {
    resources_->invalidated = true;
}

std::uint64_t SurfacePlayerCollision::terrainRebuildCount() const noexcept {
    return resources_->completedTerrainRebuildCount;
}

bool SurfacePlayerCollision::hasActiveRockFormationCollision() const noexcept {
    return !resources_->rockFormationState.body.IsInvalid();
}

bool SurfacePlayerCollision::hasActiveSurfaceClutterCollision() const noexcept {
    return !resources_->surfaceClutterState.body.IsInvalid();
}

SurfacePlayerCollisionResult SurfacePlayerCollision::move(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                          double radiusMeters, glm::dvec3 feetMeters,
                                                          glm::dvec3 horizontalMetersPerSecond,
                                                          double flightPitchMetersPerSecond,
                                                          double verticalMetersPerSecond, bool jumping,
                                                          double gravityMetersPerSecondSquared, double seconds) {
    auto& resources = *resources_;
    const bool wasInvalidated = resources.invalidated;
    resources.refreshTerrain(explorer, relief, radiusMeters, feetMeters);
    refreshRockFormationCollisionBody(resources.world, resources.allocator, resources.rockFormationState, explorer,
                                      relief, radiusMeters, feetMeters, wasInvalidated);
    refreshSurfaceClutterCollisionBody(resources.world, resources.allocator, resources.surfaceClutterState, explorer,
                                       relief, radiusMeters, feetMeters, wasInvalidated);
    constexpr double maximumGroundedAltitudeMeters = maximumWalkingStepHeightMeters + surfacePlayerSkinMeters;
    const bool wasGrounded = explorer.grounded && (explorer.altitudeMeters <= maximumGroundedAltitudeMeters ||
                                                   (!explorer.flying && explorer.radialVelocityMetersPerSecond <= 0.0));
    return stepJoltSurfaceCharacter(*resources.character, resources.allocator, explorer.flying, wasGrounded, feetMeters,
                                    horizontalMetersPerSecond, flightPitchMetersPerSecond, verticalMetersPerSecond,
                                    jumping, gravityMetersPerSecondSquared, seconds);
}
} // namespace derivean::engine::surfaceExplorer
