#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "planet/schema/PlanetSurfaceFlowSession.hpp"
#include "planet/schema/PlanetSurfaceFrame.hpp"
#include "planet/schema/PlanetSurfaceSessionState.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/DetectNearbyMoltenPlanetarySurface.hpp"
#include "surface-session/fn/SampleSurfaceExplorerGroundReadings.hpp"
#include "surface-session/schema/SurfaceSessionCouplingTarget.hpp"
#include "threading/schema/ThreadQualityOfService.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "worker-pool/fn/WorkerPoolBudget.hpp"

#include <memory>
#include <utility>

namespace derivean::application {

[[nodiscard]] inline std::shared_ptr<core::WorkQueue>& ensureInteractiveWorkQueue(
    std::shared_ptr<core::WorkQueue>& workQueue) {
    if (!workQueue) {
        workQueue = std::make_shared<core::WorkQueue>(engine::workerPool::computeInteractiveWorkQueueThreadCount(),
                                                      core::threading::ThreadQualityOfService::PerformanceCore);
    }
    return workQueue;
}

[[nodiscard]] inline bool matchesFlowStoreSnapshot(
    const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot,
    const engine::surfaceFlowPatch::PersistentSurfaceFlowStore& store) noexcept {
    return snapshot && snapshot->runIdentity == store.sourceRunIdentity && snapshot->columns() != nullptr &&
           snapshot->revision() == store.sourceMatterRevision;
}

inline void applySurfaceExplorerGroundReadings(PlanetSurfaceFrame& surface, double planetRadiusMeters) noexcept {
    const auto readings = engine::surfaceSession::sampleSurfaceExplorerGroundReadings(
        surface.relief.get(), surface.explorer, planetRadiusMeters);
    surface.groundElevationMeters = readings.groundElevationMeters;
    surface.surfaceSkinTemperatureKelvin = readings.surfaceSkinTemperatureKelvin;
    surface.surfaceWaterDepthMeters = readings.surfaceWaterDepthMeters;
    surface.surfaceSeaIceFraction = readings.surfaceSeaIceFraction;
}

[[nodiscard]] inline engine::surfaceSession::SurfaceSessionCouplingTarget makeSurfaceCouplingTarget(
    PlanetSurfaceSessionState& surfaceSession, PlanetSurfaceFlowSession& surfaceFlow) noexcept {
    return engine::surfaceSession::SurfaceSessionCouplingTarget{
        .relief = &surfaceSession.surface.relief,
        .explorer = &surfaceSession.surface.explorer,
        .hasActiveSurfaceFlow = &surfaceSession.surface.hasActiveSurfaceFlow,
        .surfaceCollision = surfaceSession.surfaceCollision.get(),
        .surfaceFlowStore = surfaceFlow.store.get(),
        .workQueue = surfaceFlow.workQueue.get(),
    };
}

inline void attachActiveFlowState(PlanetSurfaceFrame& surface,
                                  engine::surfaceFlowPatch::PersistentSurfaceFlowStore& store,
                                  const engine::surfaceFlowPatch::LocalSurfaceFlowPatch* activePatch,
                                  double planetRadiusMeters) {
    const bool hasActiveLiveFlow = activePatch != nullptr &&
                                   (activePatch->hasActiveMobileFlow || activePatch->hasActiveNeighborhoodFlow) &&
                                   activePatch->snapshot != nullptr && !activePatch->snapshot->ambientOnly;
    if (activePatch != nullptr && activePatch->hasActiveMobileFlow && activePatch->quiescentAmbientReference.valid) {
        store.lastAmbientOceanReference = activePatch->quiescentAmbientReference;
    }
    surface.hasActiveSurfaceFlow = hasActiveLiveFlow;
    std::shared_ptr<const engine::surfaceExplorer::LocalSurfaceFlowSnapshot> snapshotToAttach{};
    if (hasActiveLiveFlow) {
        snapshotToAttach = activePatch->snapshot;
    } else if (store.lastAmbientOceanReference.valid &&
               engine::surfaceSession::hasNearbyMoltenPlanetarySurface(
                   surface.relief.get(), surface.explorer, planetRadiusMeters,
                   store.lastAmbientOceanReference.referenceCell.solidusTemperatureKelvin)) {
        snapshotToAttach = engine::surfaceFlowPatch::publishAmbientOnlySurfaceFlowSnapshot(
            store.lastAmbientOceanReference, store.sessionElapsedSeconds, store.completedCanonicalSubsteps);
    }
    surface.relief =
        engine::surfaceExplorer::attachLocalSurfaceFlowSnapshot(surface.relief, std::move(snapshotToAttach));
    if (activePatch != nullptr) {
        surface.localElapsedSeconds = store.sessionElapsedSeconds;
    }
}

} // namespace derivean::application
