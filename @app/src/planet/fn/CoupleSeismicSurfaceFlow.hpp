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
#include <vector>

namespace derivean::application {

[[nodiscard]] inline std::vector<engine::surfaceFlowPatch::LocalSurfaceFlowPatch*> collectResidentSurfaceFlowPatches(
    engine::surfaceFlowPatch::PersistentSurfaceFlowStore& store) {
    std::vector<engine::surfaceFlowPatch::LocalSurfaceFlowPatch*> patches;
    patches.reserve(store.tiles.size());
    for (auto& [tileKey, entry] : store.tiles) {
        static_cast<void>(tileKey);
        patches.push_back(&entry.patch);
    }
    return patches;
}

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

inline void applySeismicOutcomeToSurfaceAndFlow(PlanetSurfaceFrame& surface,
                                                engine::seismicMechanics::LiveSeismicSystem* liveSeismicSystem,
                                                const engine::seismicMechanics::LiveSeismicStepOutcome& outcome,
                                                double radiusMeters,
                                                engine::surfaceExplorer::SurfacePlayerCollision* surfaceCollision,
                                                engine::surfaceFlowPatch::PersistentSurfaceFlowStore* surfaceFlowStore,
                                                core::WorkQueue* workQueue, bool& seismicTerrainChangedOut) {
    bool flowMutated = false;
    bool ledgerMeltTransferredToFlow = false;
    if (surfaceFlowStore != nullptr) {
        auto residentPatches = collectResidentSurfaceFlowPatches(*surfaceFlowStore);
        for (const auto& wave : outcome.newlyActivatedWaves) {
            if (wave.coseismicVerticalOffsetMeters > 0.01) {
                flowMutated |=
                    engine::surfaceFlowPatch::injectCoseismicTsunamiAcrossSurfaceFlowPatches(residentPatches, wave);
            }
        }
        std::shared_ptr<engine::seismicMechanics::LiveSeismicLedger> mutableLedger;
        for (const auto& openedFissure : outcome.newlyOpenedFissures) {
            if (!openedFissure.fissure.hasEmergentMelt || openedFissure.fissure.meltTransferredToSurfaceFlow ||
                !openedFissure.meltTransaction.authorized) {
                continue;
            }
            // Single-owner melt transfer: when a resident active LocalSurfaceFlowPatch covers the fissure footprint,
            // transfer withdrawn melt to the flow patch and clear static cleft fill so it is never double-counted.
            // On dry hot crust with no covering active flow patch, the fissure cleft remains the sole physical owner.
            if (engine::surfaceFlowPatch::injectEmergentFissureMeltAcrossSurfaceFlowPatches(
                    residentPatches, openedFissure.fissure, openedFissure.meltTransaction)) {
                flowMutated = true;
                if (liveSeismicSystem != nullptr && liveSeismicSystem->seismicLedger) {
                    if (!mutableLedger) {
                        mutableLedger = std::make_shared<engine::seismicMechanics::LiveSeismicLedger>(
                            *liveSeismicSystem->seismicLedger);
                    }
                    for (auto& ledgerFissure : mutableLedger->fissures) {
                        if (ledgerFissure.eventIdentifier == openedFissure.fissure.eventIdentifier) {
                            ledgerFissure.meltTransferredToSurfaceFlow = true;
                            ledgerFissure.emergentMeltFillDepthMeters = 0.0;
                            ledgerMeltTransferredToFlow = true;
                            break;
                        }
                    }
                }
            }
        }
        if (ledgerMeltTransferredToFlow && liveSeismicSystem != nullptr && mutableLedger) {
            ++mutableLedger->ledgerRevision;
            liveSeismicSystem->seismicLedger = std::move(mutableLedger);
            ++liveSeismicSystem->visualRevision;
        }
    }

    const auto updatedLedger = liveSeismicSystem != nullptr
                                   ? liveSeismicSystem->seismicLedger
                                   : std::shared_ptr<const engine::seismicMechanics::LiveSeismicLedger>{};
    if (outcome.seismicLedgerChanged || outcome.thermalCoolingBucketChanged || ledgerMeltTransferredToFlow) {
        const auto previousRelief = surface.relief;
        surface.relief = engine::surfaceExplorer::attachLiveSeismicLedger(surface.relief, updatedLedger);
        if (outcome.seismicLedgerChanged || ledgerMeltTransferredToFlow) {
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
    if (flowMutated && surfaceFlowStore != nullptr) {
        republishActiveSurfaceFlowSnapshot(surface, *surfaceFlowStore, workQueue);
    }
}

} // namespace derivean::application
