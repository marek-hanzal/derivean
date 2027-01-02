#include "surface-session/fn/CoupleSurfaceHazards.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/AbsorbLandedBolideEjecta.hpp"
#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>

namespace derivean::engine::surfaceSession {

std::vector<surfaceFlowPatch::LocalSurfaceFlowPatch*> collectResidentSurfaceFlowPatches(
    surfaceFlowPatch::PersistentSurfaceFlowStore& store) {
    std::vector<surfaceFlowPatch::LocalSurfaceFlowPatch*> patches;
    patches.reserve(store.tiles.size());
    for (auto& [tileKey, entry] : store.tiles) {
        static_cast<void>(tileKey);
        patches.push_back(&entry.patch);
    }
    return patches;
}

double resolvePlanetSurfaceGravityMetersPerSecondSquared(const planetRun::Snapshot& snapshot) noexcept {
    const double gravity = snapshot.surfaceGravityMetersPerSecondSquared();
    return (std::isfinite(gravity) && gravity > 0.05) ? gravity : 9.81;
}

double readSnapshotAtmosphericPressureScale(const planetRun::Snapshot& snapshot) noexcept {
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->parameters.enableAtmosphere ||
        !std::isfinite(columns->atmosphere.surfacePressurePascals) ||
        !(columns->atmosphere.surfacePressurePascals > 0.0)) {
        return 0.0;
    }
    return columns->atmosphere.surfacePressurePascals / simulation::columnAtmosphere::standardAtmospherePascals;
}

void republishActiveSurfaceFlowSnapshot(const SurfaceSessionCouplingTarget& target) {
    if (target.surfaceFlowStore == nullptr || target.relief == nullptr) {
        return;
    }
    auto& store = *target.surfaceFlowStore;
    store.coupledStateBufferResident = false;
    if (auto* activePatch = surfaceFlowPatch::activePersistentSurfaceFlowTile(store);
        activePatch != nullptr && (activePatch->hasActiveMobileFlow || activePatch->hasActiveNeighborhoodFlow)) {
        auto snapshot = surfaceFlowPatch::publishPersistentSurfaceFlowNeighborhoodSnapshot(
            store, *activePatch, ++store.nextPatchRevision, target.workQueue);
        activePatch->snapshot = snapshot;
        if (target.hasActiveSurfaceFlow != nullptr) {
            *target.hasActiveSurfaceFlow = true;
        }
        *target.relief = surfaceExplorer::attachLocalSurfaceFlowSnapshot(*target.relief, std::move(snapshot));
    }
}

void applySeismicOutcomeToSurfaceAndFlow(const SurfaceSessionCouplingTarget& target,
                                         const planetRun::Snapshot* planetSnapshot,
                                         seismicMechanics::LiveSeismicSystem* liveSeismicSystem,
                                         const seismicMechanics::LiveSeismicStepOutcome& outcome,
                                         double planetRadiusMeters, bool& seismicTerrainChangedOut,
                                         seismicMechanics::LiveSeismicStepOutcome* fallbackOutcomeOut) {
    bool flowMutated = false;
    bool ledgerMeltTransferredToFlow = false;
    bool fallbackTalusLedgerChanged = false;
    const bool hasSeismicFlowWork = !outcome.newlyActivatedWaves.empty() || !outcome.newlyOpenedFissures.empty() ||
                                    !outcome.landedIntoLiquidRockfallBoulders.empty();
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto residentPatches = frameArena::makeArenaVector<surfaceFlowPatch::LocalSurfaceFlowPatch*>(scratchArena);
    const auto refreshResidentPatches = [&]() {
        residentPatches.clear();
        residentPatches.reserve(target.surfaceFlowStore->tiles.size());
        for (auto& [tileKey, entry] : target.surfaceFlowStore->tiles) {
            static_cast<void>(tileKey);
            residentPatches.push_back(&entry.patch);
        }
    };
    if (target.surfaceFlowStore != nullptr && hasSeismicFlowWork) {
        refreshResidentPatches();
        for (const auto& wave : outcome.newlyActivatedWaves) {
            if (wave.coseismicVerticalOffsetMeters > 0.01) {
                flowMutated |= surfaceFlowPatch::injectCoseismicTsunamiAcrossSurfaceFlowPatches(residentPatches, wave);
            }
        }
        std::shared_ptr<seismicMechanics::LiveSeismicLedger> mutableLedger;
        for (const auto& openedFissure : outcome.newlyOpenedFissures) {
            if (!openedFissure.fissure.hasEmergentMelt || openedFissure.fissure.meltTransferredToSurfaceFlow ||
                !openedFissure.meltTransaction.authorized) {
                continue;
            }
            // Single-owner melt transfer: materialize covering dry-crust tile scaffolds when needed so emergent
            // silicate melt activates mobile flow immediately and clears static cleft fill with zero double-counting.
            if (surfaceFlowPatch::injectEmergentFissureMeltIntoPersistentSurfaceFlowStore(
                    *target.surfaceFlowStore, planetSnapshot, openedFissure.fissure, openedFissure.meltTransaction,
                    target.workQueue)) {
                flowMutated = true;
                refreshResidentPatches();
                if (liveSeismicSystem != nullptr && liveSeismicSystem->seismicLedger) {
                    if (!mutableLedger) {
                        mutableLedger =
                            std::make_shared<seismicMechanics::LiveSeismicLedger>(*liveSeismicSystem->seismicLedger);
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

    if (!outcome.landedIntoLiquidRockfallBoulders.empty()) {
        auto absorbedFlags = frameArena::makeFilledArenaVector<std::uint8_t>(
            scratchArena, outcome.landedIntoLiquidRockfallBoulders.size(), 0U);
        if (!residentPatches.empty()) {
            for (std::size_t packetIndex = 0U; packetIndex < outcome.landedIntoLiquidRockfallBoulders.size();
                 ++packetIndex) {
                const auto& liquidPacket = outcome.landedIntoLiquidRockfallBoulders[packetIndex].liquidAbsorptionPacket;
                for (auto* patch : residentPatches) {
                    if (surfaceFlowPatch::absorbLandedEjectaIntoSurfaceFlowPatch(*patch, liquidPacket)) {
                        absorbedFlags[packetIndex] = 1U;
                        flowMutated = true;
                        break;
                    }
                }
            }
        }
        if (liveSeismicSystem != nullptr) {
            seismicMechanics::resolveLandedLiquidRockfallHandoff(
                *liveSeismicSystem, outcome.landedIntoLiquidRockfallBoulders, absorbedFlags, fallbackTalusLedgerChanged,
                nullptr, fallbackOutcomeOut);
        }
    }

    const auto updatedLedger = liveSeismicSystem != nullptr
                                   ? liveSeismicSystem->seismicLedger
                                   : std::shared_ptr<const seismicMechanics::LiveSeismicLedger>{};
    if (target.relief != nullptr && (outcome.seismicLedgerChanged || outcome.thermalCoolingBucketChanged ||
                                     ledgerMeltTransferredToFlow || fallbackTalusLedgerChanged)) {
        const auto previousRelief = *target.relief;
        *target.relief = surfaceExplorer::attachLiveSeismicLedger(*target.relief, updatedLedger);
        if (outcome.seismicLedgerChanged || ledgerMeltTransferredToFlow || fallbackTalusLedgerChanged) {
            seismicTerrainChangedOut = true;
            // Both 2.5D SurfaceCollisionPatch and 3D VolumetricTerrainCollision track liveSeismicLedgerRevision and
            // selectively rebuild only tiles/bricks whose chart bounds overlap edited seismic footprints.
            if (target.explorer != nullptr && !target.explorer->flying && previousRelief && *target.relief) {
                surfaceExplorer::reconcileSurfaceSupport(*target.explorer, planetRadiusMeters, *previousRelief,
                                                         **target.relief);
            }
        }
    }
    if (flowMutated && target.surfaceFlowStore != nullptr) {
        republishActiveSurfaceFlowSnapshot(target);
    }
}

} // namespace derivean::engine::surfaceSession
