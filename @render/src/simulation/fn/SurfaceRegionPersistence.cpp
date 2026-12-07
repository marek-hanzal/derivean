// Cohesive LRU cache, orbital macro-epoch invalidation, and eviction-recovery origin history for planetary landing transitions (572 lines).
#include "simulation/fn/SurfaceRegionPersistence.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::render::simulation {

namespace {

constexpr std::size_t kMaximumCachedSurfaceRegions = 4U;

double computeGreatCircleDistanceMeters(
    const derivean::simulation::math::Vector3Double& firstDirection,
    const derivean::simulation::math::Vector3Double& secondDirection,
    double planetRadiusMeters
) noexcept {
    const double cosineAngle = std::clamp(
        derivean::simulation::math::computeDotProduct(firstDirection, secondDirection),
        -1.0,
        1.0
    );
    return std::acos(cosineAngle) * planetRadiusMeters;
}

void upsertVisitedRegionHistory(
    SurfaceRegionPersistenceState& persistence,
    const VisitedSurfaceRegionHistory& history,
    double planetRadiusMeters
) {
    for (VisitedSurfaceRegionHistory& existing : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existing.currentAnchor.anchorDirection,
                history.currentAnchor.anchorDirection,
                planetRadiusMeters
            ) < 1.0) {
            existing = history;
            return;
        }
    }
    persistence.visitedRegionHistories.push_back(history);
}

const VisitedSurfaceRegionHistory* findVisitedRegionHistory(
    const SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& anchor,
    double planetRadiusMeters
) noexcept {
    for (const VisitedSurfaceRegionHistory& existing : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existing.currentAnchor.anchorDirection,
                anchor.anchorDirection,
                planetRadiusMeters
            ) < 1.0) {
            return &existing;
        }
    }
    return nullptr;
}

void saveDepartingRegionToCache(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::world::SurfaceLandingTransition& transition,
    std::uint64_t executedStepCount
) {
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    persistence.activeRegionHistory.currentAnchor = transition.previousAnchor;
    upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

    std::vector<engine::gpu::GpuSurfaceCellState> departingSnapshot;
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> departingLedger{};
    if (!downloadActiveSurfaceStates(resources, departingSnapshot) ||
        !downloadSurfaceBoundaryLedger(resources, departingLedger)) {
        return;
    }

    auto existingDeparting = std::find_if(
        persistence.surfaceRegionCache.begin(),
        persistence.surfaceRegionCache.end(),
        [&](const CachedSurfaceRegion& entry) {
            return computeGreatCircleDistanceMeters(
                       entry.surfaceAnchor.anchorDirection,
                       transition.previousAnchor.anchorDirection,
                       planetRadius
                   ) < 1.0;
        }
    );
    if (existingDeparting != persistence.surfaceRegionCache.end()) {
        existingDeparting->surfaceAnchor = transition.previousAnchor;
        existingDeparting->savedCompletedStepCount = executedStepCount;
        existingDeparting->savedElapsedTimeSeconds = worldState.elapsedSimulationSeconds;
        existingDeparting->lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
        existingDeparting->domainShiftRemainderEastMeters = resources.domainShiftRemainderEastMeters;
        existingDeparting->domainShiftRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
        existingDeparting->boundaryLedger = departingLedger;
        existingDeparting->interiorColumn = persistence.activeSurfaceInteriorColumn;
        existingDeparting->surfaceCellStates = std::move(departingSnapshot);
        return;
    }

    if (persistence.surfaceRegionCache.size() >= kMaximumCachedSurfaceRegions) {
        auto oldestEvictable = persistence.surfaceRegionCache.end();
        for (auto iterator = persistence.surfaceRegionCache.begin();
             iterator != persistence.surfaceRegionCache.end();
             ++iterator) {
            const bool isProtectedTarget = computeGreatCircleDistanceMeters(
                                               iterator->surfaceAnchor.anchorDirection,
                                               transition.targetAnchor.anchorDirection,
                                               planetRadius
                                           ) < 1.0;
            if (isProtectedTarget) {
                continue;
            }
            if (oldestEvictable == persistence.surfaceRegionCache.end() ||
                iterator->lastUsedSequenceNumber < oldestEvictable->lastUsedSequenceNumber) {
                oldestEvictable = iterator;
            }
        }
        if (oldestEvictable != persistence.surfaceRegionCache.end()) {
            persistence.surfaceRegionCache.erase(oldestEvictable);
        }
    }

    persistence.surfaceRegionCache.push_back(CachedSurfaceRegion{
        transition.previousAnchor,
        executedStepCount,
        worldState.elapsedSimulationSeconds,
        ++persistence.cacheAccessSequenceCounter,
        resources.domainShiftRemainderEastMeters,
        resources.domainShiftRemainderNorthMeters,
        departingLedger,
        persistence.activeSurfaceInteriorColumn,
        std::move(departingSnapshot),
    });
}

} // namespace

SurfaceAnchorInteriorColumn sampleAuthoritativeHostInteriorColumn(
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& anchor
) noexcept {
    // Sample the same continuous barycentric planetary field used for surface temperature/enthalpy
    // so crossing an SCVT Voronoi boundary never creates a discontinuous geothermal cliff (#93).
    const auto continuousSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        anchor.anchorDirection
    );
    const std::uint32_t cellCount = static_cast<std::uint32_t>(worldState.currentPlanetState.fluidDepthMeters.size());
    const std::uint32_t cellIndex =
        (cellCount > 0U) ? std::min(anchor.hostingPlanetCellIndex, cellCount - 1U) : 0U;
    return SurfaceAnchorInteriorColumn{
        continuousSample.specificEnthalpyEquivalentKelvin,
        std::max(continuousSample.fluidDepthMeters, 1.0e-3),
        continuousSample.mantleTemperatureDeltaKelvin,
        continuousSample.crustThicknessMeters,
        cellIndex,
    };
}

void resetSurfaceRegionPersistence(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    bool clearCommittedTimeline
) {
    if (clearCommittedTimeline) {
        persistence.committedSimulationEvents.clear();
    }
    persistence.cachedOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    persistence.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    persistence.surfaceRegionCache.clear();
    persistence.visitedRegionHistories.clear();
    persistence.replayState = PendingSurfaceReplayState{};

    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch initialSpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor
    );
    const SurfaceAnchorInteriorColumn initialInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
    persistence.activeSurfaceInteriorColumn = initialInteriorColumn;
    persistence.activeRegionHistory = VisitedSurfaceRegionHistory{
        worldState.surfaceAnchor,
        worldState.surfaceAnchor,
        static_cast<std::uint64_t>(persistence.committedSimulationEvents.size()),
        worldState.elapsedSimulationSeconds,
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        worldState.currentPlanetState.primaryFluidMaterial,
        initialInteriorColumn,
        initialSpatialPatch,
        {},
    };
    persistence.visitedRegionHistories.push_back(persistence.activeRegionHistory);
}

void recordActiveRegionShift(
    SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& updatedAnchor,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double planetFallbackSpecificEnthalpyEquivalentKelvin,
    double planetThermalColumnDepthMeters,
    const SurfaceAnchorInteriorColumn& targetInteriorColumn,
    bool updatesInteriorColumn,
    const engine::gpu::SurfacePlanetSpatialPatch& planetSpatialPatch
) {
    persistence.activeRegionHistory.currentAnchor = updatedAnchor;
    persistence.activeRegionHistory.appliedShifts.push_back(RecordedSurfaceShift{
        static_cast<std::uint64_t>(persistence.committedSimulationEvents.size()),
        shiftDeltaEastMeters,
        shiftDeltaNorthMeters,
        planetFallbackState,
        planetFallbackSpecificEnthalpyEquivalentKelvin,
        planetThermalColumnDepthMeters,
        updatedAnchor,
        targetInteriorColumn,
        updatesInteriorColumn,
        planetSpatialPatch,
    });
}

void preparePendingSurfaceTransition(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    if (resources.gpuDevice == nullptr) {
        return;
    }

    // 1. If orbit-only macro time-warp advanced the planetary epoch, immediately invalidate pre-warp
    //    surface RAM caches and origin histories, while keeping activeSurfaceBufferMacroEpoch distinct
    //    until the GPU active surface buffer is actually rebuilt from the evolved planet (#87).
    if (worldState.orbitalMacroEpoch != persistence.cachedOrbitalMacroEpoch) {
        persistence.surfaceRegionCache.clear();
        persistence.visitedRegionHistories.clear();
        persistence.replayState = PendingSurfaceReplayState{};
        persistence.committedSimulationEvents.clear();
        persistence.cachedOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    }

    const bool activeSurfaceStale = (worldState.orbitalMacroEpoch != persistence.activeSurfaceBufferMacroEpoch);
    if (activeSurfaceStale &&
        !worldState.pendingSurfaceTransition.pendingRegionSwitch &&
        worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
        worldState.pendingSurfaceTransition.previousAnchor = worldState.surfaceAnchor;
        worldState.pendingSurfaceTransition.targetAnchor = worldState.surfaceAnchor;
        worldState.pendingSurfaceTransition.isNearbyFootprintShift = false;
        worldState.pendingSurfaceTransition.nearbyDeltaEastMeters = 0.0;
        worldState.pendingSurfaceTransition.nearbyDeltaNorthMeters = 0.0;
        worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
    }

    if (!worldState.pendingSurfaceTransition.pendingRegionSwitch) {
        return;
    }

    const auto transition = worldState.pendingSurfaceTransition;
    worldState.pendingSurfaceTransition.pendingRegionSwitch = false;
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    const std::uint64_t executedStepCount = static_cast<std::uint64_t>(persistence.committedSimulationEvents.size());

    auto findCached = [&](const engine::voxel::SurfaceAnchor& anchor) {
        return std::find_if(
            persistence.surfaceRegionCache.begin(),
            persistence.surfaceRegionCache.end(),
            [&](const CachedSurfaceRegion& entry) {
                return computeGreatCircleDistanceMeters(
                           entry.surfaceAnchor.anchorDirection,
                           anchor.anchorDirection,
                           planetRadius
                       ) < 1.0;
            }
        );
    };

    if (auto protectedTarget = findCached(transition.targetAnchor);
        protectedTarget != persistence.surfaceRegionCache.end()) {
        protectedTarget->lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
    }

    const VisitedSurfaceRegionHistory departingHistory = persistence.activeRegionHistory;
    const bool wasReplayActive = persistence.replayState.isActive;
    if (!wasReplayActive && !activeSurfaceStale) {
        saveDepartingRegionToCache(resources, persistence, worldState, transition, executedStepCount);
    }

    // Path A: Hot RAM cache hit.
    if (auto cachedTarget = findCached(transition.targetAnchor);
        cachedTarget != persistence.surfaceRegionCache.end()) {
        persistence.replayState = PendingSurfaceReplayState{};
        cachedTarget->lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
        worldState.surfaceAnchor = cachedTarget->surfaceAnchor;
        worldState.surfaceAnchorGeneration += 1ULL;
        worldState.pendingCrosshairTeleport = false;
        resources.domainShiftRemainderEastMeters = cachedTarget->domainShiftRemainderEastMeters;
        resources.domainShiftRemainderNorthMeters = cachedTarget->domainShiftRemainderNorthMeters;
        uploadActiveSurfaceStatesBlocking(resources, cachedTarget->surfaceCellStates);
        uploadSurfaceBoundaryLedgerBlocking(resources, cachedTarget->boundaryLedger);

        if (const VisitedSurfaceRegionHistory* targetHistory =
                findVisitedRegionHistory(persistence, transition.targetAnchor, planetRadius)) {
            persistence.activeRegionHistory = *targetHistory;
        } else {
            persistence.activeRegionHistory.currentAnchor = cachedTarget->surfaceAnchor;
        }
        queueOrCompleteSurfaceReplay(
            resources,
            persistence,
            worldState,
            cachedTarget->surfaceAnchor,
            cachedTarget->interiorColumn,
            cachedTarget->savedCompletedStepCount,
            executedStepCount,
            {}
        );
        return;
    }

    // Path B: Evicted visited region deterministic reconstruction from compact origin + shift history.
    if (const VisitedSurfaceRegionHistory* evictedHistory =
            findVisitedRegionHistory(persistence, transition.targetAnchor, planetRadius)) {
        persistence.replayState = PendingSurfaceReplayState{};
        persistence.activeRegionHistory = *evictedHistory;
        worldState.surfaceAnchor = evictedHistory->currentAnchor;
        worldState.surfaceAnchorGeneration += 1ULL;
        worldState.pendingCrosshairTeleport = false;
        resources.domainShiftRemainderEastMeters.fill(0.0);
        resources.domainShiftRemainderNorthMeters.fill(0.0);

        const auto reconstructedInitial = engine::gpu::buildGpuInitialSurfaceDomainsFromAnchorConditions(
            worldState.planetConfiguration,
            evictedHistory->creationAnchorSpecificEnthalpyEquivalentKelvin,
            evictedHistory->creationPrimaryMaterial,
            evictedHistory->creationAnchor,
            evictedHistory->creationElapsedTimeSeconds,
            *worldState.performanceThreadPool,
            evictedHistory->creationThermalColumnDepthMeters,
            evictedHistory->creationSpatialPatch.hasSpatialSamples ? &evictedHistory->creationSpatialPatch : nullptr
        );
        uploadActiveSurfaceStatesBlocking(resources, reconstructedInitial);
        const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroLedger{};
        uploadSurfaceBoundaryLedgerBlocking(resources, zeroLedger);

        queueOrCompleteSurfaceReplay(
            resources,
            persistence,
            worldState,
            evictedHistory->creationAnchor,
            evictedHistory->creationInteriorColumn,
            evictedHistory->creationEventIndex,
            executedStepCount,
            evictedHistory->appliedShifts
        );
        return;
    }

    // Path C: Nearby unvisited landing (< 12 km): coordinate-preserving live GPU shift from departing buffers.
    if (transition.isNearbyFootprintShift && !activeSurfaceStale) {
        if (std::abs(resources.gpuPlanetCommittedElapsedSeconds - worldState.lastSyncedPlanetTimeSeconds) > 1.0e-9 ||
            worldState.currentPlanetState.completedStepCount != resources.gpuPlanetCommittedStepCount) {
            syncCurrentPlanetStateBlocking(resources, worldState);
        }
        const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            transition.targetAnchor.anchorDirection
        );
        const engine::gpu::SurfacePlanetSpatialPatch nearbySpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            transition.targetAnchor
        );
        const glm::vec4 fallbackState{
            0.0f,
            static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
            static_cast<float>(
                derivean::simulation::material::computeGpuMaterialTableIndex(worldState.currentPlanetState.primaryFluidMaterial)
            ),
            static_cast<float>(anchorSample.bedrockElevationMeters),
        };
        const SurfaceAnchorInteriorColumn targetInteriorColumn =
            sampleAuthoritativeHostInteriorColumn(worldState, transition.targetAnchor);
        const RecordedSurfaceShift nearbyShift{
            executedStepCount,
            transition.nearbyDeltaEastMeters,
            transition.nearbyDeltaNorthMeters,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            transition.targetAnchor,
            targetInteriorColumn,
            true,
            nearbySpatialPatch,
        };

        persistence.activeRegionHistory = departingHistory;
        persistence.activeRegionHistory.currentAnchor = transition.targetAnchor;
        persistence.activeRegionHistory.appliedShifts.push_back(nearbyShift);
        upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

        // If the departing site is still catching up via an active replay (#72, #81), keep that replay running
        // with its historical replayAnchor and schedule this nearby shift at the target epoch.
        if (wasReplayActive) {
            persistence.replayState.replayShifts.push_back(nearbyShift);
            worldState.pendingSurfaceTransition.isReplayInProgress = true;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
            return;
        }

        // Continuously track the target anchor's barycentric interior thermal state across shifts (#93).
        persistence.activeSurfaceInteriorColumn = targetInteriorColumn;

        const engine::gpu::GpuCrustReliefParams nearbyCrustRelief =
            engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, transition.targetAnchor);
        SDL_GPUCommandBuffer* shiftCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        dispatchSurfaceShift(
            shiftCommandBuffer,
            resources,
            transition.nearbyDeltaEastMeters,
            transition.nearbyDeltaNorthMeters,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            &nearbySpatialPatch,
            &nearbyCrustRelief
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCommandBuffer);
        if (fence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
            SDL_ReleaseGPUFence(resources.gpuDevice, fence);
        }

        const auto arrivalEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            anchorSample.specificEnthalpyEquivalentKelvin,
            worldState.currentPlanetState.primaryFluidMaterial
        );
        const double arrivalSolidScale =
            1.0 - derivean::simulation::material::computeMobileLiquidFraction(arrivalEq.solidFraction);
        const double arrivalReliefM = (arrivalSolidScale > 0.0)
            ? (arrivalSolidScale * engine::gpu::evaluateSurfaceCrustReliefMeters(
                  nearbyCrustRelief, 0.0, 0.0, worldState.planetConfiguration.planetRadiusMeters
              ))
            : 0.0;
        const float arrivalFootH = static_cast<float>(anchorSample.surfaceElevationOffsetMeters + arrivalReliefM);

        worldState.pendingSurfaceTransition.isReplayInProgress = false;
        worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
        resources.latestProbeResult = engine::gpu::GpuSurfaceProbeResult{};
        resources.latestProbeResult.playerFootSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footEastSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footWestSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footNorthSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footSouthSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footSolidFraction = static_cast<float>(arrivalEq.solidFraction);
        resources.publishedProbeSequence = resources.nextProbeSequence++;
        worldState.latestSurfaceProbeResult = resources.latestProbeResult;
        worldState.cameraState.surfacePositionMeters.y =
            arrivalFootH + worldState.cameraState.eyeHeightAboveSurfaceMeters;
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = true;
        worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
        return;
    }

    // Path D: Brand-new distant unvisited region initialized from live synced planet state.
    persistence.replayState = PendingSurfaceReplayState{};
    resources.domainShiftRemainderEastMeters.fill(0.0);
    resources.domainShiftRemainderNorthMeters.fill(0.0);
    if (std::abs(resources.gpuPlanetCommittedElapsedSeconds - worldState.lastSyncedPlanetTimeSeconds) > 1.0e-9 ||
        worldState.currentPlanetState.completedStepCount != resources.gpuPlanetCommittedStepCount) {
        syncCurrentPlanetStateBlocking(resources, worldState);
    }
    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        transition.targetAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch newSpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        transition.targetAnchor
    );
    const auto initializedSurface = engine::gpu::buildGpuInitialSurfaceDomainsFromAnchorConditions(
        worldState.planetConfiguration,
        anchorSample.specificEnthalpyEquivalentKelvin,
        worldState.currentPlanetState.primaryFluidMaterial,
        transition.targetAnchor,
        worldState.elapsedSimulationSeconds,
        *worldState.performanceThreadPool,
        anchorSample.fluidDepthMeters,
        &newSpatialPatch
    );
    uploadActiveSurfaceStatesBlocking(resources, initializedSurface);
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroLedger{};
    uploadSurfaceBoundaryLedgerBlocking(resources, zeroLedger);

    const SurfaceAnchorInteriorColumn newInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, transition.targetAnchor);
    persistence.activeSurfaceInteriorColumn = newInteriorColumn;
    persistence.activeRegionHistory = VisitedSurfaceRegionHistory{
        transition.targetAnchor,
        transition.targetAnchor,
        executedStepCount,
        worldState.elapsedSimulationSeconds,
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        worldState.currentPlanetState.primaryFluidMaterial,
        newInteriorColumn,
        newSpatialPatch,
        {},
    };
    upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

    persistence.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.pendingSurfaceTransition.isReplayInProgress = false;
    worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
    const std::size_t d0CenterIndex = 256U * engine::gpu::gpuSurfaceDomainDimension + 256U;
    const auto& d0CenterCell = initializedSurface[d0CenterIndex];
    const float planetRefDepthF = static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);
    const float d0CenterPlanetOffset =
        (d0CenterCell.thermalColumnDepthMeters > 0.0f && planetRefDepthF > 0.0f)
            ? (d0CenterCell.thermalColumnDepthMeters - planetRefDepthF)
            : 0.0f;
    const float actualCenterSurfaceHeight =
        d0CenterCell.bedrockElevationMeters + d0CenterPlanetOffset +
        (d0CenterCell.fluidDepthMeters - engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0]);
    resources.latestProbeResult = engine::gpu::GpuSurfaceProbeResult{};
    resources.latestProbeResult.playerFootSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footEastSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footWestSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footNorthSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footSouthSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footSolidFraction = d0CenterCell.solidFraction;
    resources.publishedProbeSequence = resources.nextProbeSequence++;
    worldState.latestSurfaceProbeResult = resources.latestProbeResult;
    worldState.cameraState.surfacePositionMeters.y =
        actualCenterSurfaceHeight + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;
    worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
}

} // namespace derivean::render::simulation
