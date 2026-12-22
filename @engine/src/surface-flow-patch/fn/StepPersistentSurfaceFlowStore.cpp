#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/LocalizedNeighborhoodSurfaceFlowDomains.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstddef>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepActivePersistentSurfaceFlowTile(
    PersistentSurfaceFlowStore& store, const simulation::time::SimulationClock& startClock, double deltaSeconds,
    core::WorkQueue* workQueue) {
    if (!std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }
    store.sessionElapsedSeconds += deltaSeconds;
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(store.sessionElapsedSeconds);
    LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
    if (activePatch == nullptr || (!activePatch->hasActiveMobileFlow && !activePatch->hasActiveNeighborhoodFlow)) {
        store.completedCanonicalSubsteps = targetSubsteps;
        if (activePatch != nullptr) {
            activePatch->completedCanonicalSubsteps = targetSubsteps;
            activePatch->localElapsedSeconds = store.sessionElapsedSeconds;
            activePatch->lastSimulationClock = simulation::time::advanceSimulationClock(startClock, deltaSeconds);
            return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                                  activePatch->meanAvailableLiquidDepthMeters};
        }
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }

    bool useLocalizedNeighborhoodMultiDomainStep = !activePatch->hasActiveMobileFlow;
    if (activePatch->hasActiveMobileFlow && activePatch->usesCubeFaceLattice) {
        const auto domainKeys = resolveCanonicalDomainTileKeys(activePatch->tileKey, activePatch->planetRadiusMeters);
        std::size_t activeInDomainCount = 0U;
        for (const auto& memberKey : domainKeys) {
            if (const auto iterator = store.tiles.find(memberKey);
                iterator != store.tiles.end() && iterator->second.patch.hasActiveMobileFlow) {
                ++activeInDomainCount;
            }
        }
        useLocalizedNeighborhoodMultiDomainStep =
            isLocalizedFluidPatchRegion(*activePatch, domainKeys, activeInDomainCount);
    }

    if (useLocalizedNeighborhoodMultiDomainStep) {
        auto wetDomainGroups = collectSynchronizedNeighborhoodWetDomainGroups(store, *activePatch);
        if (wetDomainGroups.empty()) {
            store.completedCanonicalSubsteps = targetSubsteps;
            activePatch->completedCanonicalSubsteps = targetSubsteps;
            activePatch->localElapsedSeconds = store.sessionElapsedSeconds;
            activePatch->lastSimulationClock = simulation::time::advanceSimulationClock(startClock, deltaSeconds);
            return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                                  activePatch->meanAvailableLiquidDepthMeters};
        }
        if (wetDomainGroups.size() > 1U || !activePatch->hasActiveMobileFlow) {
            return stepLocalizedNeighborhoodWetSurfaceFlowDomains(store, *activePatch, wetDomainGroups, targetSubsteps,
                                                                  workQueue);
        }
    }

    if (targetSubsteps <= activePatch->completedCanonicalSubsteps) {
        return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                              activePatch->meanAvailableLiquidDepthMeters};
    }
    const std::uint64_t ticksToRun = targetSubsteps - activePatch->completedCanonicalSubsteps;
    const double canonicalDeltaSeconds = static_cast<double>(ticksToRun) * defaultLocalFlowMaximumSubstepSeconds;
    const simulation::time::SimulationClock canonicalStartClock = activePatch->lastSimulationClock;
    auto coupledGroup = collectSynchronizedCoupledTileGroup(store, *activePatch, workQueue);
    auto ledger =
        stepCoupledSurfaceFlowTiles(store, coupledGroup, canonicalStartClock, canonicalDeltaSeconds, workQueue, true);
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
