#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "planet/service/PlanetControl.hpp"
#include "stratified-daytime-coupling/fn/AdvanceLiveStratifiedDaytimeSession.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include <memory>

namespace derivean::application {

void PlanetControl::advanceLiveStratifiedDaytimeForStep(const engine::planetRun::Snapshot& snapshot,
                                                        double deltaSeconds, bool& stratifiedTerrainChangedOut) {
    stratifiedTerrainChangedOut = false;
    auto& surface = surfaceSession_.surface;
    const bool hasElapsedDaytimeClock = liveHazards_.stratifiedDaytimeSession &&
                                        liveHazards_.stratifiedDaytimeSession->completedCanonicalQuantumCount > 0U;
    if (!surface.active || !surface.relief || !surface.relief->stratifiedContinuumCache || !(deltaSeconds >= 0.0) ||
        (deltaSeconds == 0.0 && !hasElapsedDaytimeClock)) {
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    if (!(radiusMeters > 0.0)) {
        return;
    }
    if (!liveHazards_.stratifiedDaytimeSession) {
        liveHazards_.stratifiedDaytimeSession =
            std::make_unique<engine::stratifiedDaytimeCoupling::StratifiedDaytimeSessionState>();
    }

    auto* activePatch =
        surfaceFlow_.store ? engine::surfaceFlowPatch::activePersistentSurfaceFlowTile(*surfaceFlow_.store) : nullptr;
    const engine::stratifiedDaytimeCoupling::LiveStratifiedDaytimeStepInputs inputs{
        .relief = surface.relief.get(),
        .observerDirectionUnit = engine::surfaceExplorer::surfaceGroundDirection(surface.explorer, radiusMeters),
        .planetRadiusMeters = radiusMeters,
        .surfaceGravityMetersPerSecondSquared = surface.localGravityMetersPerSecondSquared,
        .stepDeltaSeconds = deltaSeconds,
        .activeSurfaceFlowPatch = activePatch,
        .liveBolideCraterLedger =
            liveHazards_.liveBolideSystem ? liveHazards_.liveBolideSystem->craterLedger.get() : nullptr,
        .liveSeismicSystem = liveHazards_.liveSeismicSystem.get(),
        .ensureNearFieldTiles = false,
        .advanceSurfaceFlowHydrodynamics = false,
        .surfaceFlowSubstepCount = 1U,
        .workQueue = ensureInteractiveWorkQueue(),
    };

    const double previousFeetElevationMeters = engine::surfaceExplorer::readSurfaceExplorerFeetElevationMeters(
        surface.explorer, radiusMeters, surface.relief.get());
    const auto outcome = engine::stratifiedDaytimeCoupling::advanceLiveStratifiedDaytimeSession(
        *liveHazards_.stratifiedDaytimeSession, inputs);
    if (outcome.surfaceFlowModified && surfaceFlow_.store && activePatch != nullptr) {
        surfaceFlow_.store->coupledStateBufferResident = false;
        activePatch->snapshot = engine::surfaceFlowPatch::publishPersistentSurfaceFlowNeighborhoodSnapshot(
            *surfaceFlow_.store, *activePatch, ++surfaceFlow_.store->nextPatchRevision, ensureInteractiveWorkQueue());
        attachActiveFlowState(surface, *surfaceFlow_.store, activePatch, radiusMeters);
    }
    if ((outcome.anyTileMutated || outcome.surfaceFlowModified) && surface.relief) {
        engine::surfaceExplorer::reconcileSurfaceSupportAfterInPlaceReliefMutation(
            surface.explorer, radiusMeters, *surface.relief, previousFeetElevationMeters);
    }
    if (outcome.anyTileMutated) {
        stratifiedTerrainChangedOut = true;
    }
}

} // namespace derivean::application
