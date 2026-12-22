#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "planet/fn/DetectNearbyMoltenPlanetarySurface.hpp"
#include "planet/schema/PlanetSurfaceFrame.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <thread>
#include <utility>

namespace derivean::application {

[[nodiscard]] inline core::WorkQueue* ensureSurfaceFlowWorkQueue(std::unique_ptr<core::WorkQueue>& workQueue) {
    if (!workQueue) {
        workQueue = std::make_unique<core::WorkQueue>(
            std::clamp<std::size_t>(std::thread::hardware_concurrency() / 2U, 1U, 6U));
    }
    return workQueue.get();
}

[[nodiscard]] inline bool matchesFlowStoreSnapshot(
    const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot,
    const engine::surfaceFlowPatch::PersistentSurfaceFlowStore& store) noexcept {
    return snapshot && snapshot->runIdentity == store.sourceRunIdentity && snapshot->columns() != nullptr &&
           snapshot->revision() == store.sourceMatterRevision;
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
               hasNearbyMoltenPlanetarySurface(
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
