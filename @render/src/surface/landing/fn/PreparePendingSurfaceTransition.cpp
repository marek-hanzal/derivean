// Cohesive landing coordinator preserving departure capture and the priority of the four destination paths (269 lines).
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"

#include "surface/fn/ComputeGreatCircleDistance.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "surface/cache/fn/BeginDepartingSurfaceRegionCapture.hpp"
#include "replay/fn/VisitedSurfaceRegions.hpp"
#include "surface/landing/fn/RestoreCachedSurfaceRegion.hpp"
#include "surface/landing/fn/ReconstructVisitedSurfaceRegion.hpp"
#include "surface/landing/fn/ShiftToNearbySurfaceRegion.hpp"
#include "surface/landing/fn/InitializeRemoteSurfaceRegion.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "player/fn/ComputePlayerMapPose.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::render::simulation {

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
        discardPendingAsyncSurfaceCacheCapture(resources, persistence);
        archiveCommittedEventsAndOrbitalWarpForPersistentSites(persistence);
        persistence.surfaceRegionCache.clear();
        persistence.visitedRegionHistories.clear();
        persistence.visitedRegionHistories.shrink_to_fit();
        if (persistence.replayState.isActive) {
            // The public transition retains the latest requested anchor, including any queued redirect.
            worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
            worldState.pendingSurfaceTransition.isReplayInProgress = false;
            worldState.pendingSurfaceTransition.replayProgressFraction = 0.0;
        }
        persistence.replayState = PendingSurfaceReplayState{};
        clearCommittedSimulationEventLedger(persistence.committedSimulationEvents, true);
        persistence.recordedPlanetCellSnapshots = {};
        persistence.activePlanetSnapshotEpoch = 0ULL;
        persistence.lastCapturedPlanetCompletedStepCount = 0ULL;
        persistence.hasCapturedPlanetSynchronizedClock = false;
        persistence.lastCapturedPlanetSynchronizedClock = derivean::simulation::time::SimulationClock{};
        persistence.lastCapturedPlanetSyncedTimeSeconds = -1.0;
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

    if ((worldState.pendingSurfaceTransition.pendingRegionSwitch || persistence.replayState.awaitingArrivalProbe) &&
        std::all_of(resources.probeFences.begin(), resources.probeFences.end(),
            [](const SDL_GPUFence* fence) { return fence != nullptr; })) {
        // An arrival stops recording frame probes, so a saturated ring needs a polling path even during replay.
        harvestCompletedProbeSlots(resources, worldState, false);
    }

    if (!worldState.pendingSurfaceTransition.pendingRegionSwitch) {
        // Harvest one 8 MiB slice of any background departing-region capture per frame (~0.2-0.8 ms)
        // before finalizing any pending arrival probe (#111).
        advancePendingAsyncSurfaceCacheCapture(resources, persistence, false);
        completePendingArrivalProbeIfReady(resources, persistence, worldState);
        return;
    }

    // A replay can move the simulation anchor before the authoritative arrival probe permits surface play.
    if (!worldState.pendingSurfaceTransition.departingPlayerMapPose) {
        worldState.pendingSurfaceTransition.departingPlayerMapPose = engine::player::computePlayerMapPose(worldState);
    }
    const auto transition = worldState.pendingSurfaceTransition;
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    const bool wasReplayActive = persistence.replayState.isActive;
    const bool hasUnsyncedLiveSurfaceShift =
        std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
        std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6;
    if (!activeSurfaceStale && !wasReplayActive &&
        computeGreatCircleDistanceMeters(
            worldState.surfaceAnchor.anchorDirection, transition.targetAnchor.anchorDirection, planetRadius
        ) < 1.0) {
        // The next frame can finish a pending shift or reset. Keep the landing queued until its
        // origin probe succeeds against the committed surface, which needs no cache or replay.
        if (hasUnsyncedLiveSurfaceShift || worldState.requiresGpuSurfaceReset ||
            !publishAuthoritativeGpuOriginFootProbe(resources, worldState, true)) {
            return;
        }
        worldState.pendingCrosshairTeleport = false;
        worldState.pendingSurfaceTransition = engine::world::SurfaceLandingTransition{};
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
        return;
    }

    worldState.pendingSurfaceTransition.pendingRegionSwitch = false;
    const std::uint64_t executedStepCount =
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents);

    // Only stall to finish an earlier background departure capture if this transition will reuse
    // surfaceDownloadBuffer (!wasReplayActive && !activeSurfaceStale) or targets the exact region
    // currently being harvested. Mid-replay redirects to other targets keep harvesting 8 MiB/frame (#111 Pass 2).
    const bool targetsPendingCapturedRegion =
        persistence.pendingAsyncCacheCapture.isActive &&
        computeGreatCircleDistanceMeters(
            persistence.pendingAsyncCacheCapture.departingAnchor.anchorDirection,
            transition.targetAnchor.anchorDirection,
            planetRadius
        ) < 1.0;
    const bool willStartNewDepartureCapture = !wasReplayActive && !activeSurfaceStale;
    advancePendingAsyncSurfaceCacheCapture(
        resources,
        persistence,
        willStartNewDepartureCapture || targetsPendingCapturedRegion
    );

    auto findCached = [&](const engine::voxel::SurfaceAnchor& anchor) {
        return std::find_if(
            persistence.surfaceRegionCache.begin(),
            persistence.surfaceRegionCache.end(),
            [&](const CachedSurfaceRegion& entry) {
                return entry.hasValidSnapshot &&
                       !entry.isAsyncCaptureInProgress &&
                       computeGreatCircleDistanceMeters(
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

    const bool savedHasDepartureBoundaryLedger = persistence.activeRegionHistory.hasDepartureBoundaryLedger;
    const std::uint64_t savedDepartureLedgerEventIndex = persistence.activeRegionHistory.departureLedgerEventIndex;
    const std::size_t savedDepartureLedgerShiftCount = persistence.activeRegionHistory.departureLedgerShiftCount;
    const auto savedDepartureBoundaryLedger = persistence.activeRegionHistory.departureBoundaryLedger;
    auto restoreDepartingDepartureLedgerState = [&]() noexcept {
        if (willStartNewDepartureCapture) {
            abortPendingAsyncSurfaceCacheCapture(resources, persistence);
        }
        persistence.activeRegionHistory.hasDepartureBoundaryLedger = savedHasDepartureBoundaryLedger;
        persistence.activeRegionHistory.departureLedgerEventIndex = savedDepartureLedgerEventIndex;
        persistence.activeRegionHistory.departureLedgerShiftCount = savedDepartureLedgerShiftCount;
        persistence.activeRegionHistory.departureBoundaryLedger = savedDepartureBoundaryLedger;
    };

    const engine::voxel::SurfaceAnchor& committedDepartingAnchor =
        !wasReplayActive && !activeSurfaceStale && hasUnsyncedLiveSurfaceShift
            ? persistence.activeRegionHistory.currentAnchor
            : transition.previousAnchor;
    const bool isSelfAnchorTransition =
        computeGreatCircleDistanceMeters(
            committedDepartingAnchor.anchorDirection,
            transition.targetAnchor.anchorDirection,
            planetRadius
        ) < 1.0;
    if (willStartNewDepartureCapture) {
        if (beginAsyncDepartingRegionCacheCapture(
                resources,
                persistence,
                worldState,
                committedDepartingAnchor,
                transition.targetAnchor,
                executedStepCount
            ) && isSelfAnchorTransition) {
            advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
        }
    }

    // Path A: Hot RAM cache hit. Commit GPU upload before mutating surface anchor, remainders, or replay (#111).
    if (auto cachedTarget = findCached(transition.targetAnchor);
        cachedTarget != persistence.surfaceRegionCache.end()) {
        if (!restoreCachedSurfaceRegion(
                resources, persistence, worldState, *cachedTarget, transition.targetAnchor, planetRadius, executedStepCount
            )) {
            restoreDepartingDepartureLedgerState();
            worldState.pendingSurfaceTransition = transition;
        }
        return;
    }

    // Path B: Evicted visited region deterministic reconstruction on GPU from compact origin + shift history (#112, #111).
    if (const VisitedSurfaceRegionHistory* evictedHistory =
            findVisitedRegionHistory(persistence, transition.targetAnchor, planetRadius)) {
        if (!reconstructVisitedSurfaceRegion(resources, persistence, worldState, *evictedHistory, executedStepCount)) {
            restoreDepartingDepartureLedgerState();
            worldState.pendingSurfaceTransition = transition;
        }
        return;
    }

    // Path C: Nearby unvisited landing (< 12 km): coordinate-preserving live GPU shift from departing buffers.
    double nearbyShiftDeltaEastMeters = transition.nearbyDeltaEastMeters;
    double nearbyShiftDeltaNorthMeters = transition.nearbyDeltaNorthMeters;
    bool canExecuteNearbyShiftPathC = transition.isNearbyFootprintShift && !activeSurfaceStale;
    if (canExecuteNearbyShiftPathC && hasUnsyncedLiveSurfaceShift) {
        const double departingCosineAngle = std::clamp(
            derivean::simulation::math::computeDotProduct(
                committedDepartingAnchor.anchorDirection,
                transition.targetAnchor.anchorDirection
            ),
            -1.0,
            1.0
        );
        const double departingGreatCircleMeters = std::acos(departingCosineAngle) * planetRadius;
        const auto tangentDisplacement = derivean::simulation::math::subtractVectors(
            transition.targetAnchor.anchorDirection,
            derivean::simulation::math::scaleVector(committedDepartingAnchor.anchorDirection, departingCosineAngle)
        );
        const double tangentLength = derivean::simulation::math::computeVectorLength(tangentDisplacement);
        nearbyShiftDeltaEastMeters = 0.0;
        nearbyShiftDeltaNorthMeters = 0.0;
        if (tangentLength > 1.0e-12) {
            const auto unitGeodesicTangent =
                derivean::simulation::math::scaleVector(tangentDisplacement, 1.0 / tangentLength);
            nearbyShiftDeltaEastMeters =
                derivean::simulation::math::computeDotProduct(unitGeodesicTangent, committedDepartingAnchor.eastAxis) *
                departingGreatCircleMeters;
            nearbyShiftDeltaNorthMeters =
                derivean::simulation::math::computeDotProduct(unitGeodesicTangent, committedDepartingAnchor.northAxis) *
                departingGreatCircleMeters;
        }
        constexpr double liveShiftRadiusMeters = 12000.0;
        canExecuteNearbyShiftPathC =
            departingGreatCircleMeters < liveShiftRadiusMeters &&
            std::abs(nearbyShiftDeltaEastMeters) < liveShiftRadiusMeters &&
            std::abs(nearbyShiftDeltaNorthMeters) < liveShiftRadiusMeters;
    }
    if (canExecuteNearbyShiftPathC) {
        if (!shiftToNearbySurfaceRegion(
                resources, persistence, worldState, transition.targetAnchor, committedDepartingAnchor,
                nearbyShiftDeltaEastMeters, nearbyShiftDeltaNorthMeters, executedStepCount, wasReplayActive
            )) {
            restoreDepartingDepartureLedgerState();
            worldState.pendingSurfaceTransition = transition;
        }
        return;
    }

    if (!initializeRemoteSurfaceRegion(resources, persistence, worldState, transition.targetAnchor, executedStepCount)) {
        restoreDepartingDepartureLedgerState();
        worldState.pendingSurfaceTransition = transition;
    }
}

} // namespace derivean::render::simulation
