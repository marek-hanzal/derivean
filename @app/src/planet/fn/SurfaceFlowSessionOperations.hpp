#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "planet/schema/PlanetSurfaceFlowSession.hpp"
#include "planet/schema/PlanetSurfaceFrame.hpp"
#include "planet/schema/PlanetSurfaceSessionState.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/BuildSurfaceThermalCycleContext.hpp"
#include "surface-session/fn/SampleSurfaceExplorerGroundReadings.hpp"
#include "surface-session/schema/SurfaceSessionCouplingTarget.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleContext.hpp"
#include "threading/schema/ThreadQualityOfService.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "worker-pool/fn/WorkerPoolBudget.hpp"

#include <cstdint>
#include <memory>
#include <optional>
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

[[nodiscard]] inline engine::surfaceThermalCycle::SurfaceThermalCycleContext buildSurfaceThermalCycleContextForSnapshot(
    const engine::planetRun::Snapshot& snapshot, std::uint64_t configurationSeed, const PlanetSurfaceFrame& surface,
    std::optional<double> cloudCoverFractionOverride = std::nullopt,
    std::optional<double> surfaceSolarTransmittanceOverride = std::nullopt) noexcept {
    const std::uint64_t astronomySeed = snapshot.planetSeed != 0U ? snapshot.planetSeed : configurationSeed;
    const auto sampleTime = snapshot.sample ? snapshot.sample->time : simulation::time::SampleTime{};
    return engine::surfaceSession::buildSurfaceThermalCycleContext(
        sampleTime, surface.localElapsedSeconds, surface.explorer, surface.relief.get(),
        snapshot.reference.meanSurfaceRadiusMeters, astronomySeed, cloudCoverFractionOverride,
        surfaceSolarTransmittanceOverride);
}

inline void applySurfaceExplorerGroundReadings(
    PlanetSurfaceFrame& surface, double planetRadiusMeters, const engine::planetRun::Snapshot* snapshot = nullptr,
    const engine::surfaceThermalCycle::SurfaceThermalCycleContext* thermalCycleContext = nullptr) noexcept {
    const auto readings = engine::surfaceSession::sampleSurfaceExplorerGroundReadings(
        surface.relief.get(), surface.explorer, planetRadiusMeters, snapshot, thermalCycleContext);
    surface.groundElevationMeters = readings.groundElevationMeters;
    surface.surfaceSkinTemperatureKelvin = readings.surfaceSkinTemperatureKelvin;
    surface.surfaceIronMassFraction = readings.surfaceIronMassFraction;
    surface.hasSurfaceIronMassFraction = readings.hasSurfaceIronMassFraction;
    surface.surfaceLiquidMassFraction = readings.surfaceLiquidMassFraction;
    surface.surfaceWaterDepthMeters = readings.surfaceWaterDepthMeters;
    surface.surfaceSeaIceFraction = readings.surfaceSeaIceFraction;
    surface.thermalCycleActive = readings.thermalCycleActive;
    surface.thermalCycle = readings.thermalCycle;
}

inline void applySurfaceExplorerGroundReadingsForSnapshot(
    PlanetSurfaceFrame& surface, const engine::planetRun::Snapshot& snapshot, std::uint64_t configurationSeed,
    std::optional<double> cloudCoverFractionOverride = std::nullopt,
    std::optional<double> surfaceSolarTransmittanceOverride = std::nullopt) noexcept {
    const auto thermalCycleContext = buildSurfaceThermalCycleContextForSnapshot(
        snapshot, configurationSeed, surface, cloudCoverFractionOverride, surfaceSolarTransmittanceOverride);
    applySurfaceExplorerGroundReadings(surface, snapshot.reference.meanSurfaceRadiusMeters, &snapshot,
                                       &thermalCycleContext);
}

[[nodiscard]] inline engine::surfaceSession::SurfaceSessionCouplingTarget makeSurfaceCouplingTarget(
    PlanetSurfaceSessionState& surfaceSession, PlanetSurfaceFlowSession& surfaceFlow) noexcept {
    return engine::surfaceSession::SurfaceSessionCouplingTarget{
        .relief = &surfaceSession.surface.relief,
        .explorer = &surfaceSession.surface.explorer,
        .hasActiveSurfaceFlow = &surfaceSession.surface.hasActiveSurfaceFlow,
        .surfaceFlowStore = surfaceFlow.store.get(),
        .workQueue = surfaceFlow.workQueue.get(),
    };
}

inline void attachActiveFlowState(PlanetSurfaceFrame& surface,
                                  engine::surfaceFlowPatch::PersistentSurfaceFlowStore& store,
                                  const engine::surfaceFlowPatch::LocalSurfaceFlowPatch* activePatch,
                                  double /*planetRadiusMeters*/) {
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
    }
    surface.relief =
        engine::surfaceExplorer::attachLocalSurfaceFlowSnapshot(surface.relief, std::move(snapshotToAttach));
}

} // namespace derivean::application
