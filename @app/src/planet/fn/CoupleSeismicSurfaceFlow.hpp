#pragma once

#include "gravity/fn/Gravity.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet/schema/PlanetSurfaceFrame.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>

namespace derivean::application {

[[nodiscard]] inline double resolvePlanetSurfaceGravityMetersPerSecondSquared(
    const engine::planetRun::Snapshot& snapshot) noexcept {
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    if (snapshot.mechanics.field) {
        if (const auto sample = simulation::gravity::gravityAt(snapshot.mechanics.field, {radiusMeters, 0.0, 0.0});
            sample) {
            const double magnitude = core::computeVectorLength(sample->accelerationMetersPerSecondSquared);
            if (std::isfinite(magnitude) && magnitude > 0.05) {
                return magnitude;
            }
        }
    }
    return 9.81;
}

inline void republishActiveSurfaceFlowSnapshot(PlanetSurfaceFrame& surface,
                                               engine::surfaceFlowPatch::PersistentSurfaceFlowStore& store,
                                               core::WorkQueue* workQueue) {
    store.coupledStateBufferResident = false;
    if (auto* activePatch = engine::surfaceFlowPatch::activePersistentSurfaceFlowTile(store);
        activePatch != nullptr && (activePatch->hasActiveMobileFlow || activePatch->hasActiveNeighborhoodFlow)) {
        auto snapshot = engine::surfaceFlowPatch::publishPersistentSurfaceFlowNeighborhoodSnapshot(
            store, *activePatch, ++store.nextPatchRevision, workQueue);
        activePatch->snapshot = snapshot;
        surface.hasActiveSurfaceFlow = true;
        surface.relief = engine::surfaceExplorer::attachLocalSurfaceFlowSnapshot(surface.relief, std::move(snapshot));
    }
}

inline void applySeismicOutcomeToSurfaceAndFlow(
    PlanetSurfaceFrame& surface,
    const std::shared_ptr<const engine::seismicMechanics::LiveSeismicLedger>& updatedLedger,
    const engine::seismicMechanics::LiveSeismicStepOutcome& outcome, double radiusMeters,
    engine::surfaceExplorer::SurfacePlayerCollision* surfaceCollision,
    engine::surfaceFlowPatch::PersistentSurfaceFlowStore* surfaceFlowStore, core::WorkQueue* workQueue,
    bool& seismicTerrainChangedOut) {
    if (outcome.seismicLedgerChanged || outcome.thermalCoolingBucketChanged) {
        const auto previousRelief = surface.relief;
        surface.relief = engine::surfaceExplorer::attachLiveSeismicLedger(surface.relief, updatedLedger);
        if (outcome.seismicLedgerChanged) {
            seismicTerrainChangedOut = true;
            if (surfaceCollision != nullptr) {
                surfaceCollision->invalidateTerrain();
            }
            if (!surface.explorer.flying && previousRelief && surface.relief) {
                engine::surfaceExplorer::reconcileSurfaceSupport(surface.explorer, radiusMeters, *previousRelief,
                                                                 *surface.relief);
            }
        }
    }
    if (surfaceFlowStore == nullptr) {
        return;
    }
    bool flowMutated = false;
    for (const auto& wave : outcome.newlyActivatedWaves) {
        if (wave.coseismicVerticalOffsetMeters > 0.01) {
            for (auto& [tileKey, entry] : surfaceFlowStore->tiles) {
                static_cast<void>(tileKey);
                flowMutated |=
                    engine::surfaceFlowPatch::injectCoseismicTsunamiOffsetIntoSurfaceFlowPatch(entry.patch, wave);
            }
        }
    }
    for (const auto& [fissure, melt] : outcome.newlyOpenedFissures) {
        if (fissure.hasEmergentMelt) {
            for (auto& [tileKey, entry] : surfaceFlowStore->tiles) {
                static_cast<void>(tileKey);
                flowMutated |=
                    engine::surfaceFlowPatch::injectEmergentFissureMeltIntoSurfaceFlowPatch(entry.patch, fissure, melt);
            }
        }
    }
    if (flowMutated) {
        republishActiveSurfaceFlowSnapshot(surface, *surfaceFlowStore, workQueue);
    }
}

} // namespace derivean::application
