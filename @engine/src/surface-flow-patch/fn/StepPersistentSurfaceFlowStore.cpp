#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/LocalizedNeighborhoodSurfaceFlowDomains.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepActivePersistentSurfaceFlowTile(
    PersistentSurfaceFlowStore& store, const simulation::time::SimulationClock& startClock, double deltaSeconds,
    core::WorkQueue* workQueue, double astronomicalClockScale, bool synchronizeAstronomicalClock) {
    if (!std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }
    const double safeAstronomicalClockScale =
        (std::isfinite(astronomicalClockScale) && astronomicalClockScale > 0.0) ? astronomicalClockScale : 1.0;
    const bool useSynchronizedAstronomicalClock = synchronizeAstronomicalClock || (safeAstronomicalClockScale != 1.0);
    const simulation::time::SimulationClock endAstronomicalClock =
        simulation::time::advanceSimulationClock(startClock, deltaSeconds * safeAstronomicalClockScale);
    store.sessionElapsedSeconds += deltaSeconds;
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(store.sessionElapsedSeconds);
    const double subSubstepRemainderSeconds = std::max(
        0.0, store.sessionElapsedSeconds - static_cast<double>(targetSubsteps) * defaultLocalFlowMaximumSubstepSeconds);
    const simulation::time::SimulationClock canonicalBoundaryAstronomicalClock =
        simulation::time::advanceSimulationClock(endAstronomicalClock,
                                                 -subSubstepRemainderSeconds * safeAstronomicalClockScale);
    LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
    if (activePatch == nullptr || (!activePatch->hasActiveMobileFlow && !activePatch->hasActiveNeighborhoodFlow)) {
        store.completedCanonicalSubsteps = targetSubsteps;
        if (activePatch != nullptr) {
            activePatch->completedCanonicalSubsteps = targetSubsteps;
            activePatch->localElapsedSeconds = store.sessionElapsedSeconds;
            activePatch->lastSimulationClock = endAstronomicalClock;
            return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                                  activePatch->meanAvailableLiquidDepthMeters};
        }
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }

    bool useLocalizedNeighborhoodMultiDomainStep = !activePatch->hasActiveMobileFlow;
    if (activePatch->hasActiveMobileFlow && activePatch->usesCubeFaceLattice) {
        const FixedSurfaceFlowTileKeyBuffer domainKeys =
            resolveCanonicalDomainTileKeysFixed(activePatch->tileKey, activePatch->planetRadiusMeters);
        std::size_t activeInDomainCount = 0U;
        for (const auto& memberKey : domainKeys.span()) {
            if (const auto iterator = store.tiles.find(memberKey);
                iterator != store.tiles.end() && iterator->second.patch.hasActiveMobileFlow) {
                ++activeInDomainCount;
            }
        }
        useLocalizedNeighborhoodMultiDomainStep =
            isLocalizedFluidPatchRegion(*activePatch, domainKeys.span(), activeInDomainCount);
    }

    if (useLocalizedNeighborhoodMultiDomainStep) {
        const FixedSynchronizedWetDomainGroupList wetDomainGroups =
            collectSynchronizedNeighborhoodWetDomainGroups(store, *activePatch);
        if (wetDomainGroups.empty()) {
            store.completedCanonicalSubsteps = targetSubsteps;
            activePatch->completedCanonicalSubsteps = targetSubsteps;
            activePatch->localElapsedSeconds = store.sessionElapsedSeconds;
            activePatch->lastSimulationClock = endAstronomicalClock;
            return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                                  activePatch->meanAvailableLiquidDepthMeters};
        }
        if (wetDomainGroups.groupCount > 1U || !activePatch->hasActiveMobileFlow) {
            return stepLocalizedNeighborhoodWetSurfaceFlowDomains(
                store, *activePatch, wetDomainGroups, targetSubsteps, workQueue,
                useSynchronizedAstronomicalClock ? &canonicalBoundaryAstronomicalClock : nullptr,
                safeAstronomicalClockScale);
        }
    }

    if (targetSubsteps <= activePatch->completedCanonicalSubsteps) {
        return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                              activePatch->meanAvailableLiquidDepthMeters};
    }
    const std::uint64_t ticksToRun = targetSubsteps - activePatch->completedCanonicalSubsteps;
    const double canonicalDeltaSeconds = static_cast<double>(ticksToRun) * defaultLocalFlowMaximumSubstepSeconds;
    double effectiveClockScale = safeAstronomicalClockScale;
    const simulation::time::SimulationClock canonicalStartClock =
        useSynchronizedAstronomicalClock
            ? resolveSynchronizedSubstepAstronomicalClock(activePatch->lastSimulationClock,
                                                          canonicalBoundaryAstronomicalClock, canonicalDeltaSeconds,
                                                          safeAstronomicalClockScale, effectiveClockScale)
            : activePatch->lastSimulationClock;
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto coupledGroup = frameArena::makeArenaVector<LocalSurfaceFlowPatch*>(scratchArena, 18U);
    collectSynchronizedCoupledTileGroupInArena(store, *activePatch, coupledGroup, workQueue);
    auto ledger = stepCoupledSurfaceFlowTiles(store, coupledGroup, canonicalStartClock, canonicalDeltaSeconds,
                                              workQueue, true, {}, effectiveClockScale);
    if (!ledger) {
        return std::unexpected(std::move(ledger.error()));
    }
    store.completedCanonicalSubsteps = activePatch->completedCanonicalSubsteps;
    const std::uint64_t accessStamp = ++store.nextAccessSequence;
    for (LocalSurfaceFlowPatch* tile : coupledGroup) {
        if (const auto iterator = store.tiles.find(tile->tileKey); iterator != store.tiles.end()) {
            iterator->second.lastAccessSequence = accessStamp;
        }
    }
    static_cast<void>(
        publishPersistentSurfaceFlowNeighborhoodSnapshot(store, *activePatch, ++store.nextPatchRevision, workQueue));
    return ledger;
}

} // namespace derivean::engine::surfaceFlowPatch
