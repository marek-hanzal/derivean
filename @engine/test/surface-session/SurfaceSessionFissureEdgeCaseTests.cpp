#include "surface-session/SurfaceSessionLifecycleTests.hpp"

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/CoupleSurfaceHazards.hpp"

#include <cmath>
#include <cstdio>
#include <memory>
#include <unordered_map>

namespace derivean::engine::test::detail {
namespace {

using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceFlowPatch;
using namespace derivean::engine::surfaceSession;

[[nodiscard]] double computePatchTotalMassKilograms(const LocalSurfaceFlowPatch& patch) noexcept {
    double totalMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
        totalMass += computeSurfaceFlowCellMassKilograms(patch, cellIndex);
    }
    return totalMass;
}

[[nodiscard]] ConservedFissureMeltTransaction buildMeltTransaction(double volumeCubicMeters) noexcept {
    ConservedFissureMeltTransaction transaction{};
    transaction.authorized = true;
    transaction.withdrawnVolumeCubicMeters = volumeCubicMeters;
    transaction.densityKilogramsPerCubicMeter = 2900.0;
    transaction.withdrawnMassKilograms = volumeCubicMeters * transaction.densityKilogramsPerCubicMeter;
    transaction.meltTemperatureKelvin = 1580.0;
    transaction.solidusTemperatureKelvin = 1350.0;
    transaction.liquidusTemperatureKelvin = 1650.0;
    transaction.specificHeatJoulesPerKilogramKelvin = 1100.0;
    transaction.latentHeatOfFusionJoulesPerKilogram = 4.0e5;
    transaction.withdrawnEnthalpyJoules =
        transaction.withdrawnMassKilograms *
        (transaction.specificHeatJoulesPerKilogramKelvin * transaction.meltTemperatureKelvin +
         transaction.latentHeatOfFusionJoulesPerKilogram *
             ((transaction.meltTemperatureKelvin - transaction.solidusTemperatureKelvin) /
              (transaction.liquidusTemperatureKelvin - transaction.solidusTemperatureKelvin)));
    return transaction;
}

[[nodiscard]] PersistentSeismicFissureEdit buildDrySiteFissure(const glm::dvec3& siteDirection, double radiusMeters,
                                                               const ExactBolideTimestamp& timestamp,
                                                               std::uint64_t eventIdentifier) noexcept {
    PersistentSeismicFissureEdit fissure{};
    fissure.eventIdentifier = eventIdentifier;
    fissure.ruptureTimestamp = timestamp;
    fissure.centerDirectionUnit = siteDirection;
    fissure.strikeAxisUnit = {1.0, 0.0, 0.0};
    fissure.crossAxisUnit = {0.0, 1.0, 0.0};
    fissure.planetRadiusMeters = radiusMeters;
    fissure.halfLengthMeters = 18.0;
    fissure.maximumHalfWidthMeters = 3.0;
    fissure.hasEmergentMelt = true;
    fissure.emergentMeltFillDepthMeters = 0.8;
    fissure.emergentMeltInitialTemperatureKelvin = 1580.0;
    return fissure;
}

} // namespace

bool verifyArchivedTileAndSubThresholdFissureMelt() {
    const std::int64_t baseElapsedSeconds = 100'000'000LL * 31'557'600LL;
    const simulation::time::SampleTime baseTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                simulation::time::ExactSeconds{baseElapsedSeconds}};
    const auto snapshot = buildColdDryPlanetSnapshot(1U, 10U, baseTime);
    if (!snapshot) {
        return false;
    }
    const double radiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection{0.0, 0.0, 1.0};
    const auto timestamp = makeBolideTimestampFromExactSeconds(baseTime.elapsedSeconds);

    // 1. Fissure melt opening over an archived tile must restore the archived state, remove it from archivedTiles,
    //    and conserve archived + newly injected melt mass identically.
    PersistentSurfaceFlowStore archivedStore{};
    auto initialTile = selectOrAcquirePersistentSurfaceFlowTile(archivedStore, *snapshot, siteDirection, 0.0);
    if (!initialTile) {
        return false;
    }
    const WorldSurfaceFlowTileKey siteTileKey = (*initialTile)->tileKey;
    const auto firstFissure = buildDrySiteFissure(siteDirection, radiusMeters, timestamp, 6101U);
    const auto firstTransaction = buildMeltTransaction(30.0);
    if (!injectEmergentFissureMeltIntoPersistentSurfaceFlowStore(archivedStore, snapshot.get(), firstFissure,
                                                                 firstTransaction)) {
        std::fprintf(stderr, "[FAIL] FissureEdgeCase: initial dry fissure melt injection failed\n");
        return false;
    }
    const double firstMassKilograms = computePatchTotalMassKilograms(archivedStore.tiles.at(siteTileKey).patch);
    archivedStore.archivedTiles.emplace(
        siteTileKey, archiveLocalSurfaceFlowPatch(archivedStore.tiles.at(siteTileKey).patch, 1U, &archivedStore));
    archivedStore.tiles.erase(siteTileKey);
    archivedStore.activeTileKey.reset();

    const auto secondFissure = buildDrySiteFissure(siteDirection, radiusMeters, timestamp, 6102U);
    const auto secondTransaction = buildMeltTransaction(15.0);
    if (!injectEmergentFissureMeltIntoPersistentSurfaceFlowStore(archivedStore, snapshot.get(), secondFissure,
                                                                 secondTransaction)) {
        std::fprintf(stderr, "[FAIL] FissureEdgeCase: archived-tile fissure melt injection failed\n");
        return false;
    }
    const auto restoredIterator = archivedStore.tiles.find(siteTileKey);
    if (restoredIterator == archivedStore.tiles.end() || archivedStore.archivedTiles.contains(siteTileKey) ||
        !restoredIterator->second.patch.hasActiveMobileFlow) {
        std::fprintf(stderr, "[FAIL] FissureEdgeCase: archived tile was not cleanly restored and dequeued\n");
        return false;
    }
    const double combinedMassKilograms = computePatchTotalMassKilograms(restoredIterator->second.patch);
    const double expectedCombinedMass = firstMassKilograms + secondTransaction.withdrawnMassKilograms;
    if (std::abs(combinedMassKilograms - expectedCombinedMass) > 1.0e-6 * expectedCombinedMass) {
        std::fprintf(stderr,
                     "[FAIL] FissureEdgeCase: archived-tile melt clobbered prior mass (actual=%.2f expected=%.2f)\n",
                     combinedMassKilograms, expectedCombinedMass);
        return false;
    }

    // 2. Near-exhaustion donor volume (1.0e-5 m^3) concentrates to exceed wetting threshold and activates mobile flow.
    PersistentSurfaceFlowStore nearExhaustionStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(nearExhaustionStore, *snapshot, siteDirection, 0.0)) {
        return false;
    }
    const auto nearExhaustionTransaction = buildMeltTransaction(1.0e-5);
    const auto nearExhaustionFissure = buildDrySiteFissure(siteDirection, radiusMeters, timestamp, 6103U);
    if (!injectEmergentFissureMeltIntoPersistentSurfaceFlowStore(nearExhaustionStore, snapshot.get(),
                                                                 nearExhaustionFissure, nearExhaustionTransaction)) {
        std::fprintf(stderr, "[FAIL] FissureEdgeCase: near-exhaustion 1e-5 m^3 melt failed to concentrate\n");
        return false;
    }
    const LocalSurfaceFlowPatch* nearPatch = activePersistentSurfaceFlowTile(nearExhaustionStore);
    if (nearPatch == nullptr || !nearPatch->hasActiveMobileFlow || nearPatch->wetCellCount == 0U ||
        std::abs(computePatchTotalMassKilograms(*nearPatch) - nearExhaustionTransaction.withdrawnMassKilograms) >
            1.0e-6 * nearExhaustionTransaction.withdrawnMassKilograms) {
        std::fprintf(stderr, "[FAIL] FissureEdgeCase: concentrated 1e-5 m^3 melt failed activation or conservation\n");
        return false;
    }

    // 3. Truly sub-threshold volume (1.0e-8 m^3) must reject with zero cell mutation and preserve static fissure fill.
    auto relief = prepareSurfaceRelief(*snapshot, nullptr);
    if (!relief) {
        return false;
    }
    PersistentSurfaceFlowStore subThresholdStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(subThresholdStore, *snapshot, siteDirection, 0.0)) {
        return false;
    }
    LiveSeismicSystem seismicSystem{};
    synchronizeLiveSeismicSystem(seismicSystem, snapshot->runIdentity, snapshot->revision(), 77U, radiusMeters, 9.81,
                                 timestamp, nullptr, simulation::time::TimeMode::DayTime);
    const auto tinyFissure = buildDrySiteFissure(siteDirection, radiusMeters, timestamp, 6104U);
    auto seismicLedger = std::make_shared<LiveSeismicLedger>();
    if (!seismicLedger->fissures.append(tinyFissure)) {
        return false;
    }
    seismicSystem.seismicLedger = seismicLedger;
    const auto tinyTransaction = buildMeltTransaction(1.0e-8);
    LiveSeismicStepOutcome seismicOutcome{};
    seismicOutcome.seismicLedgerChanged = true;
    seismicOutcome.newlyOpenedFissures.push_back(OpenedSeismicFissureRecord{
        .fissure = tinyFissure,
        .meltTransaction = tinyTransaction,
    });
    SurfaceExplorer explorer = placeSurfaceExplorer(siteDirection);
    bool hasActiveSurfaceFlow = false;
    bool seismicTerrainChanged = false;
    const SurfaceSessionCouplingTarget target{
        .relief = &relief,
        .explorer = &explorer,
        .hasActiveSurfaceFlow = &hasActiveSurfaceFlow,
        .surfaceFlowStore = &subThresholdStore,
    };
    applySeismicOutcomeToSurfaceAndFlow(target, snapshot.get(), &seismicSystem, seismicOutcome, radiusMeters,
                                        seismicTerrainChanged);
    const LocalSurfaceFlowPatch* tinyPatch = activePersistentSurfaceFlowTile(subThresholdStore);
    if (tinyPatch == nullptr || tinyPatch->hasActiveMobileFlow || !tinyPatch->state.cells.empty() ||
        hasActiveSurfaceFlow || !seismicSystem.seismicLedger || seismicSystem.seismicLedger->fissures.empty() ||
        seismicSystem.seismicLedger->fissures[0U].meltTransferredToSurfaceFlow ||
        !(seismicSystem.seismicLedger->fissures[0U].emergentMeltFillDepthMeters > 0.0)) {
        std::fprintf(stderr, "[FAIL] FissureEdgeCase: sub-threshold melt mutated tile or stripped static cleft fill\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
