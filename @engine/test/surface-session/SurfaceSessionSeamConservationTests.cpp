#include "surface-session/SurfaceSessionLifecycleTests.hpp"

#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/vec3.hpp>
#include <memory>
#include <utility>

namespace derivean::engine::test::detail {
namespace {

using namespace derivean::engine::planetRun;
using namespace derivean::engine::surfaceFlowPatch;

[[nodiscard]] std::shared_ptr<const Snapshot> buildUniformOceanPlanetSnapshot(std::uint64_t runIdentity,
                                                                              std::uint64_t revision,
                                                                              simulation::time::SampleTime sampleTime) {
    Configuration configuration{};
    configuration.seed = 77U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 100U;
    configuration.targetStep = 0U;
    auto initialized = simulation::planetEvolution::initializePlanetColumns(toPlanetParameters(configuration));
    if (!initialized || !initialized->grid) {
        return nullptr;
    }
    initialized->revision = revision;
    const std::size_t columnCount = initialized->waterMassKilograms.size();
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double areaSquareMeters = initialized->grid->cellAreasSquareMeters[columnIndex];
        initialized->waterMassKilograms[columnIndex] = 200.0 * 1025.0 * areaSquareMeters;
        initialized->surfaceIceMassKilograms[columnIndex] = 0.0;
        initialized->surfaceIceFraction[columnIndex] = 0.0;
        initialized->surfaceLiquidFraction[columnIndex] = 1.0;
        initialized->surfaceTemperatureKelvin[columnIndex] = 290.0;
        initialized->crustTemperatureKelvin[columnIndex] = 290.0;
    }
    const auto balance = simulation::planetColumns::computePlanetColumnBalance(*initialized, nullptr);
    const auto reference = simulation::planetColumns::computeSurfaceReference(*initialized, nullptr);
    auto columns = std::make_shared<const simulation::planetColumns::PlanetColumns>(std::move(*initialized));
    auto sample = std::make_shared<const PlanetSample>(PlanetSample{std::move(columns), sampleTime});
    return std::make_shared<const Snapshot>(Snapshot{runIdentity, std::move(sample), balance, reference, 1U, {}, 77U});
}

struct FlowTotals {
    double massKilograms = 0.0;
    double enthalpyJoules = 0.0;
};

[[nodiscard]] FlowTotals computePatchMassAndEnthalpy(const LocalSurfaceFlowPatch& patch) noexcept {
    FlowTotals totals{};
    for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
        totals.massKilograms += computeSurfaceFlowCellMassKilograms(patch, cellIndex);
        totals.enthalpyJoules += computeSurfaceFlowCellEnthalpyJoules(patch, cellIndex);
    }
    return totals;
}

[[nodiscard]] bool injectOuterEastBorderPulse(PersistentSurfaceFlowStore& store,
                                              const WorldSurfaceFlowTileKey& borderTileKey) {
    const auto iterator = store.tiles.find(borderTileKey);
    if (iterator == store.tiles.end() || !iterator->second.patch.hasActiveMobileFlow) {
        return false;
    }
    auto& patch = iterator->second.patch;
    const std::uint32_t side = patch.gridSideCells;
    for (std::uint32_t row = side / 4U; row < (3U * side) / 4U; ++row) {
        for (std::uint32_t column = side - 4U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            const double area = patch.sharedGraph->cellAreasSquareMeters[cellIndex];
            const double addedVolume = 0.6 * area;
            const double density = patch.state.cells[cellIndex].densityKilogramsPerCubicMeter;
            const double addedMass = addedVolume * density;
            const double addedEnthalpy =
                addedMass * computeCellSpecificInternalEnergyInline(patch.state.cells[cellIndex], 295.0);
            depositConservedFluidMassAndEnthalpyIntoCell(patch, cellIndex, addedVolume, addedMass, addedEnthalpy);
        }
    }
    patch.hasExternalPhysicalInput = true;
    markCommittedTileStateDigest(patch);
    store.coupledStateBufferResident = false;
    return true;
}

[[nodiscard]] bool hasAnyNonzeroSeamFluxHistory(const PersistentSurfaceFlowStore& store) noexcept {
    for (const auto& [seamKey, channel] : store.seamFluxHistories) {
        static_cast<void>(seamKey);
        for (std::size_t index = 0U; index < channel.size(); ++index) {
            const auto view = channel.viewAtLogicalIndex(index);
            if (!view.isExplicitZero) {
                return true;
            }
        }
    }
    return false;
}

} // namespace

bool verifySeamFluxConservationAcrossDayTimeRekey() {
    const std::int64_t baseElapsedSeconds = 100'000'000LL * 31'557'600LL;
    const simulation::time::SampleTime baseTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                simulation::time::ExactSeconds{baseElapsedSeconds}};
    const simulation::time::SampleTime nextDayTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                   simulation::time::ExactSeconds{baseElapsedSeconds + 900LL}};
    const auto baseSnapshot = buildUniformOceanPlanetSnapshot(1U, 10U, baseTime);
    const auto nextDaySnapshot = buildUniformOceanPlanetSnapshot(1U, 11U, nextDayTime);
    if (!baseSnapshot || !nextDaySnapshot) {
        std::fprintf(stderr, "[FAIL] SeamConservation: failed to build uniform ocean snapshots\n");
        return false;
    }

    const double radiusMeters = baseSnapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection{0.0, 0.0, 1.0};

    PersistentSurfaceFlowStore rekeyedStore{};
    rekeyedStore.enableAstronomicalForcing = false;
    rekeyedStore.initializeWithAmbientOceanWaves = false;
    PersistentSurfaceFlowStore controlStore{};
    controlStore.enableAstronomicalForcing = false;
    controlStore.initializeWithAmbientOceanWaves = false;

    auto rekeyedCenter = selectOrAcquirePersistentSurfaceFlowTile(rekeyedStore, *baseSnapshot, siteDirection, 0.0);
    auto controlCenter = selectOrAcquirePersistentSurfaceFlowTile(controlStore, *baseSnapshot, siteDirection, 0.0);
    if (!rekeyedCenter || !controlCenter || !(*rekeyedCenter)->hasActiveMobileFlow) {
        std::fprintf(stderr, "[FAIL] SeamConservation: failed to acquire active wet ocean domain\n");
        return false;
    }

    WorldSurfaceFlowTileKey eastDomainEdgeKey = (*rekeyedCenter)->tileKey;
    eastDomainEdgeKey.tileHorizontalIndex += 1;
    const double tileStrideMeters =
        static_cast<double>((*rekeyedCenter)->gridSideCells) * (*rekeyedCenter)->cellSpacingMeters;
    const WorldSurfaceFlowTileKey neighborDomainTileKey =
        resolveCardinalNeighborTileKey(eastDomainEdgeKey, TileBorderSide::East, radiusMeters, tileStrideMeters);
    const glm::dvec3 neighborDirection =
        computeWorldSurfaceFlowTileCenterDirection(neighborDomainTileKey, radiusMeters);

    if (!injectOuterEastBorderPulse(rekeyedStore, eastDomainEdgeKey) ||
        !injectOuterEastBorderPulse(controlStore, eastDomainEdgeKey)) {
        std::fprintf(stderr, "[FAIL] SeamConservation: failed to inject outer-seam pulse\n");
        return false;
    }

    const auto baseClock = baseTime.elapsedSeconds.toSimulationClock();
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        const auto stepClock =
            simulation::time::advanceSimulationClock(baseClock, static_cast<double>(stepIndex) * 0.25);
        if (!stepActivePersistentSurfaceFlowTile(rekeyedStore, stepClock, 0.25) ||
            !stepActivePersistentSurfaceFlowTile(controlStore, stepClock, 0.25)) {
            std::fprintf(stderr, "[FAIL] SeamConservation: failed stepping initial domain\n");
            return false;
        }
    }
    if (!hasAnyNonzeroSeamFluxHistory(rekeyedStore) || rekeyedStore.deferredOuterSeamKeys.empty()) {
        std::fprintf(stderr, "[FAIL] SeamConservation: expected nonzero deferred outer seam flux history\n");
        return false;
    }

    const std::uint64_t substepsBeforeJump = rekeyedStore.completedCanonicalSubsteps;
    const auto synchronizationOutcome =
        synchronizePersistentSurfaceFlowStoreForSnapshot(rekeyedStore, *nextDaySnapshot, 0.0);
    if (synchronizationOutcome != PersistentSurfaceFlowSessionSynchronizationResult::PreservedAcrossDayTime ||
        rekeyedStore.completedCanonicalSubsteps != substepsBeforeJump || !hasAnyNonzeroSeamFluxHistory(rekeyedStore) ||
        rekeyedStore.deferredOuterSeamKeys.empty()) {
        std::fprintf(stderr, "[FAIL] SeamConservation: Day-Time rekey destroyed seam flux history or substep index\n");
        return false;
    }

    auto rekeyedNeighbor =
        selectOrAcquirePersistentSurfaceFlowTile(rekeyedStore, *nextDaySnapshot, neighborDirection, 0.0);
    auto controlNeighbor = selectOrAcquirePersistentSurfaceFlowTile(controlStore, *baseSnapshot, neighborDirection,
                                                                    controlStore.sessionElapsedSeconds);
    if (!rekeyedNeighbor || !controlNeighbor || !(*rekeyedNeighbor)->hasActiveMobileFlow) {
        std::fprintf(stderr, "[FAIL] SeamConservation: failed catching up neighbor domain after Day-Time rekey\n");
        return false;
    }

    const auto sumStoreTotals = [](const PersistentSurfaceFlowStore& store) noexcept {
        FlowTotals totals{};
        for (const auto& [tileKey, entry] : store.tiles) {
            static_cast<void>(tileKey);
            const FlowTotals patchTotals = computePatchMassAndEnthalpy(entry.patch);
            totals.massKilograms += patchTotals.massKilograms;
            totals.enthalpyJoules += patchTotals.enthalpyJoules;
        }
        return totals;
    };
    const FlowTotals rekeyedNeighborTotals = computePatchMassAndEnthalpy(**rekeyedNeighbor);
    const FlowTotals controlNeighborTotals = computePatchMassAndEnthalpy(**controlNeighbor);
    const FlowTotals rekeyedStoreTotals = sumStoreTotals(rekeyedStore);
    const FlowTotals controlStoreTotals = sumStoreTotals(controlStore);
    const double neighborMassError =
        std::abs(rekeyedNeighborTotals.massKilograms - controlNeighborTotals.massKilograms) /
        std::max(controlNeighborTotals.massKilograms, 1.0);
    const double neighborEnthalpyError =
        std::abs(rekeyedNeighborTotals.enthalpyJoules - controlNeighborTotals.enthalpyJoules) /
        std::max(controlNeighborTotals.enthalpyJoules, 1.0);
    const double combinedMassError = std::abs(rekeyedStoreTotals.massKilograms - controlStoreTotals.massKilograms) /
                                     std::max(controlStoreTotals.massKilograms, 1.0);
    const double combinedEnthalpyError =
        std::abs(rekeyedStoreTotals.enthalpyJoules - controlStoreTotals.enthalpyJoules) /
        std::max(controlStoreTotals.enthalpyJoules, 1.0);
    if (neighborMassError > 1.0e-10 || neighborEnthalpyError > 1.0e-10 || combinedMassError > 1.0e-10 ||
        combinedEnthalpyError > 1.0e-10) {
        std::fprintf(stderr,
                     "[FAIL] SeamConservation: mass/enthalpy mismatch across Day-Time rekey "
                     "(neighborMass=%.3e neighborEnthalpy=%.3e combinedMass=%.3e combinedEnthalpy=%.3e)\n",
                     neighborMassError, neighborEnthalpyError, combinedMassError, combinedEnthalpyError);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
