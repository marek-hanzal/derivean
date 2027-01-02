#include "frame-profiler/service/ScopedFrameProfilerZone.hpp"
#include "live-surface-time/fn/DayNightTimeScaleOperations.hpp"
#include "planet/fn/BuildSurfacePlayerMarker.hpp"
#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>
#include <optional>
#include <utility>

namespace derivean::application {
namespace {

using namespace engine::surfaceExplorer;
using namespace engine::surfaceFlowPatch;

} // namespace

bool PlanetControl::surfaceFlowCatchUpPending() const noexcept {
    return surfaceFlow_.catchUpWorker != nullptr && surfaceFlow_.catchUpWorker->hasPendingWork();
}

void PlanetControl::cancelAsynchronousSurfaceFlowCatchUp() noexcept {
    if (surfaceFlow_.catchUpWorker) {
        surfaceFlow_.catchUpWorker->cancel();
    }
}

bool PlanetControl::pollAsynchronousSurfaceFlowCatchUp() {
    auto completed = surfaceFlow_.catchUpWorker ? surfaceFlow_.catchUpWorker->takeCompletedCatchUp() : std::nullopt;
    auto& surface = surfaceSession_.surface;
    if (!completed || !surface.active || !surface.relief || !surfaceFlow_.store ||
        surfaceFlow_.store->sourceRunIdentity != completed->tileKey.sourceRunIdentity ||
        surfaceFlow_.store->sourceMatterRevision != completed->tileKey.sourceMatterRevision) {
        return false;
    }
    if (preparedSurfaceFlowDomainExceedsSyncTopUpBudget(completed->domain, completed->tileKey,
                                                        surfaceFlow_.store->sessionElapsedSeconds)) {
        if (surfaceFlow_.catchUpWorker) {
            surfaceFlow_.catchUpWorker->requestPreparedDomainTopUp(completed->tileKey, completed->domainIdentityKey,
                                                                   std::move(completed->domain),
                                                                   surfaceFlow_.store->sessionElapsedSeconds);
        }
        return false;
    }
    const auto status = read();
    auto committed = commitPreparedPersistentSurfaceFlowDomain(*surfaceFlow_.store, std::move(completed->domain),
                                                               ensureInteractiveWorkQueue(), status.snapshot.get());
    if (!committed) {
        return false;
    }
    const double radiusMeters = status.snapshot ? status.snapshot->reference.meanSurfaceRadiusMeters : 0.0;
    attachActiveFlowState(surface, *surfaceFlow_.store, *committed, radiusMeters);
    if (status.snapshot) {
        applySurfaceExplorerGroundReadingsForSnapshot(surface, *status.snapshot, status.configuration.seed);
    }
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    if (status.snapshot && surfaceSession_.hasSynchronizedSurfaceState &&
        surfaceSession_.lastSynchronizedRunIdentity == status.snapshot->runIdentity &&
        surfaceSession_.lastSynchronizedSnapshotRevision == status.snapshot->revision()) {
        markSurfaceSynchronizedWithSnapshot(*status.snapshot);
    }
    invalidatePreparedFrame();
    return true;
}

PlanetControl::Result PlanetControl::stepSurfaceLiveTime(double deltaSeconds) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active || surface.mapOverlayOpen) {
        return std::unexpected("Not in active 3D surface mode.");
    }
    if (!std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return std::unexpected("Live surface step duration must be finite and positive.");
    }
    if (hasPendingSurfaceTimeTransition()) {
        return {};
    }
    return advanceSurfaceLiveTimeInternal(deltaSeconds, deltaSeconds, std::min(deltaSeconds, 0.05));
}

PlanetControl::Result PlanetControl::stepSurfaceWallClockLiveTime(double wallClockDeltaSeconds) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active || surface.mapOverlayOpen) {
        return std::unexpected("Not in active 3D surface mode.");
    }
    if (!std::isfinite(wallClockDeltaSeconds) || !(wallClockDeltaSeconds > 0.0)) {
        return std::unexpected("Live surface wall-clock duration must be finite and positive.");
    }
    if (hasPendingSurfaceTimeTransition()) {
        return {};
    }
    const auto schedule = engine::liveSurfaceTime::computeLiveSurfaceWallClockStepSchedule(
        wallClockDeltaSeconds, surface.dayNightTimeScalePreset);
    if (!schedule.advancesWorldTime) {
        return {};
    }
    return advanceSurfaceLiveTimeInternal(schedule.astronomicalDeltaSeconds, schedule.localSurfacePhysicsDeltaSeconds,
                                          schedule.playerPhysicsDeltaSeconds);
}

PlanetControl::Result PlanetControl::advanceSurfaceLiveTimeInternal(double astronomicalDeltaSeconds,
                                                                    double localSurfacePhysicsDeltaSeconds,
                                                                    double playerPhysicsDeltaSeconds) {
    auto& surface = surfaceSession_.surface;
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    const auto& snapshot = *status.snapshot;
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    if (!isSurfaceSynchronizedWithSnapshot(snapshot)) {
        synchronizeSurfaceWithSnapshot(snapshot);
    }
    const auto startClock = simulation::time::advanceSimulationClock(
        snapshot.sample->time.elapsedSeconds.toSimulationClock(), surface.localElapsedSeconds);
    const double astronomicalClockScale =
        (localSurfacePhysicsDeltaSeconds > 0.0) ? (astronomicalDeltaSeconds / localSurfacePhysicsDeltaSeconds) : 1.0;

    surfaceFlow_.lastStepMilliseconds = 0.0;
    surfaceSession_.lastSurfaceCollisionMilliseconds = 0.0;
    const bool motionSteppedAlready = std::exchange(surfaceSession_.motionSteppedSinceLiveStep, false);
    bool needsStationaryAdvance = false;
    if (!surfaceFlow_.store) {
        surface.localElapsedSeconds += astronomicalDeltaSeconds;
        surface.localSurfacePhysicsElapsedSeconds += localSurfacePhysicsDeltaSeconds;
    } else {
        const auto flowStart = std::chrono::steady_clock::now();
        core::WorkQueue* const interactiveQueue = ensureInteractiveWorkQueue();
        auto stepped = [&] {
            DERIVEAN_PROFILE_SCOPE("SurfaceFlowStep");
            DERIVEAN_PROFILE_WORK_QUEUE_ACTIVITY(interactiveQueue != nullptr ? interactiveQueue->threadCount() : 1U);
            return stepActivePersistentSurfaceFlowTile(*surfaceFlow_.store, startClock, localSurfacePhysicsDeltaSeconds,
                                                       interactiveQueue, astronomicalClockScale, true);
        }();
        surfaceFlow_.lastStepMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - flowStart).count();
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        surface.localElapsedSeconds += astronomicalDeltaSeconds;
        surface.localSurfacePhysicsElapsedSeconds += localSurfacePhysicsDeltaSeconds;
        if (surfaceFlow_.catchUpWorker) {
            surfaceFlow_.catchUpWorker->updateLatestSessionElapsedSeconds(surfaceFlow_.store->sessionElapsedSeconds);
        }
        if (const auto* activePatch = activePersistentSurfaceFlowTile(*surfaceFlow_.store);
            activePatch != nullptr && (activePatch->hasActiveMobileFlow || activePatch->hasActiveNeighborhoodFlow)) {
            const auto previousRelief = surface.relief;
            attachActiveFlowState(surface, *surfaceFlow_.store, activePatch, radiusMeters);
            if (!surface.explorer.flying && previousRelief && surface.relief) {
                reconcileSurfaceSupport(surface.explorer, radiusMeters, *previousRelief, *surface.relief,
                                        ensureInteractiveWorkQueue());
                needsStationaryAdvance = true;
            }
        } else {
            attachActiveFlowState(surface, *surfaceFlow_.store, nullptr, radiusMeters);
        }
    }
    bool bolideCraterExcavated = false;
    if (auto bolideStepped = advanceLiveBolideStateForStep(snapshot, astronomicalDeltaSeconds, bolideCraterExcavated);
        !bolideStepped) {
        return bolideStepped;
    }
    bool seismicTerrainChanged = false;
    if (auto seismicStepped = advanceLiveSeismicStateForStep(snapshot, astronomicalDeltaSeconds,
                                                             playerPhysicsDeltaSeconds, seismicTerrainChanged);
        !seismicStepped) {
        return seismicStepped;
    }
    bool stratifiedTerrainChanged = false;
    advanceLiveStratifiedDaytimeForStep(snapshot, localSurfacePhysicsDeltaSeconds, stratifiedTerrainChanged);
    const bool postMotionHazardMutation =
        !surface.explorer.flying && (bolideCraterExcavated || seismicTerrainChanged || stratifiedTerrainChanged);
    if (bolideCraterExcavated || seismicTerrainChanged || stratifiedTerrainChanged) {
        needsStationaryAdvance = true;
    }
    if (postMotionHazardMutation || (!motionSteppedAlready && ((!surface.explorer.flying && needsStationaryAdvance) ||
                                                               hasActiveSurfaceExplorerTransition(surface.explorer)))) {
        if (!surfaceSession_.surfaceCollision) {
            surfaceSession_.surfaceCollision = std::make_unique<SurfacePlayerCollision>();
        }
        const double collisionStepSeconds = motionSteppedAlready ? 1.0e-4 : std::min(playerPhysicsDeltaSeconds, 0.05);
        const auto collisionStart = std::chrono::steady_clock::now();
        advanceSurfaceExplorer(*surfaceSession_.surfaceCollision, surface.explorer, SurfaceMotion{}, radiusMeters,
                               surface.localGravityMetersPerSecondSquared, maximumSurfaceAltitudeMeters,
                               collisionStepSeconds, surface.relief.get(), ensureInteractiveWorkQueue());
        surfaceSession_.lastSurfaceCollisionMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - collisionStart).count();
        surface.playerMarker = buildSurfacePlayerMarker(surface.explorer, radiusMeters);
    }
    applySurfaceExplorerGroundReadingsForSnapshot(surface, snapshot, status.configuration.seed);
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    markSurfaceSynchronizedWithSnapshot(snapshot);
    invalidatePreparedFrame();
    return {};
}

} // namespace derivean::application
