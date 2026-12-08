#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"

#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "replay/fn/ResolvePlanetSnapshotEpoch.hpp"
#include "replay/fn/VisitedSurfaceRegions.hpp"
#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <utility>

namespace derivean::render::simulation {

void resetSurfaceRegionPersistence(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    bool clearCommittedTimeline,
    const GpuSimulationResources* resources
) {
    if (resources != nullptr) {
        discardPendingAsyncSurfaceCacheCapture(*resources, persistence);
    } else {
        persistence.pendingAsyncCacheCapture = PendingAsyncSurfaceCacheCapture{};
    }
    if (clearCommittedTimeline) {
        clearCommittedSimulationEventLedger(persistence.committedSimulationEvents, true);
        persistence.persistentModifiedSites.clear();
        persistence.persistentModifiedSites.shrink_to_fit();
        persistence.nextLocalModificationIdentifier = 0ULL;
    }
    persistence.cachedOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    persistence.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    persistence.surfaceRegionCache.clear();
    persistence.visitedRegionHistories.clear();
    persistence.visitedRegionHistories.shrink_to_fit();
    persistence.replayState = PendingSurfaceReplayState{};
    persistence.pendingFrameSubmissionSnapshot = FrameSubmissionRollbackSnapshot{};
    persistence.recordedPlanetCellSnapshots = {};
    persistence.activePlanetSnapshotEpoch = 0ULL;
    persistence.lastCapturedPlanetCompletedStepCount = 0ULL;
    persistence.hasCapturedPlanetSynchronizedClock = false;
    persistence.lastCapturedPlanetSynchronizedClock = derivean::simulation::time::SimulationClock{};
    persistence.lastCapturedPlanetSyncedTimeSeconds = -1.0;

    const std::uint64_t snapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch initialSpatialPatch =
        engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            worldState.surfaceAnchor,
            snapshotEpoch,
            persistence.recordedPlanetCellSnapshots
        );
    const SurfaceAnchorInteriorColumn initialInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
    const auto creationClock = engine::world::readWorldSimulationClock(worldState);
    persistence.activeRegionHistory = VisitedSurfaceRegionHistory{
        worldState.surfaceAnchor,
        worldState.surfaceAnchor,
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents),
        derivean::simulation::time::toTotalSeconds(creationClock),
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        worldState.currentPlanetState.primaryFluidMaterial,
        initialInteriorColumn,
        snapshotEpoch,
        initialSpatialPatch.hasSpatialSamples,
        {},
        {},
        {},
    };
    persistence.activeRegionHistory.creationElapsedClock = creationClock;
    persistence.visitedRegionHistories.push_back(persistence.activeRegionHistory);
}

} // namespace derivean::render::simulation
